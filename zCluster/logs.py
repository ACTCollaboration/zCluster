"""

This module sets up logging for zCluster, to the terminal and (optionally) to a file. Under MPI, all processes
write to the same log file, with each line labelled by the MPI rank of the process that wrote it. It also
contains tools for spotting MPI processes that have crashed or become stuck.

The zCluster modules log messages using the ``zCluster`` logger (``logging.getLogger('zCluster')``). If you
use zCluster as a library and want to see these messages, call :func:`setUpLogging` first.

"""

import os
import sys
import time
import socket
import logging
import threading
import traceback
import faulthandler

logger=logging.getLogger('zCluster')

# What this process is currently working on (e.g., a cluster name) - added to the start of each log message
_context=None

#-------------------------------------------------------------------------------------------------------------
def setContext(label):
    """Sets what this process is working on (e.g., the name of an object), which is then added to the start
    of every log message (as ``label: message``) until :func:`clearContext` is called - so that each line of
    the log makes sense on its own, even when several MPI processes are writing to it.

    """
    global _context
    _context=label

#-------------------------------------------------------------------------------------------------------------
def clearContext():
    """Stops adding a label (set with :func:`setContext`) to the start of log messages."""
    global _context
    _context=None

#-------------------------------------------------------------------------------------------------------------
class LineFormatter(logging.Formatter):
    """Formats log messages so that every line - including each line of a multi-line message, such as a
    traceback - starts with the time, the MPI rank (if given), and the context (see :func:`setContext`).

    """

    def __init__(self, rank = None):
        super().__init__(datefmt = "%Y-%m-%d %H:%M:%S")
        self.rankPrefix="" if rank is None else "[rank %d] " % (rank)

    def format(self, record):
        msg=record.getMessage()
        if record.exc_info:
            msg=msg+"\n"+self.formatException(record.exc_info)
        prefix="%s - %s" % (self.formatTime(record, self.datefmt), self.rankPrefix)
        context=getattr(record, 'context', None)
        if context is not None:
            prefix=prefix+"%s: " % (context)
        return "\n".join(prefix+line for line in msg.rstrip("\n").split("\n"))

#-------------------------------------------------------------------------------------------------------------
class ContextFilter(logging.Filter):
    """Attaches the current context (see :func:`setContext`) to each log record."""

    def filter(self, record):
        if not hasattr(record, 'context'):
            record.context=_context
        return True

#-------------------------------------------------------------------------------------------------------------
class AppendFileHandler(logging.Handler):
    """A logging handler that appends each message to a file in a single write, so that several processes
    (e.g., under MPI) can log to the same file without their lines getting mixed up.

    """

    def __init__(self, fileName):
        super().__init__()
        self.fileName=fileName
        self.fd=os.open(fileName, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)

    def emit(self, record):
        try:
            msg=(self.format(record)+"\n").encode()
            os.write(self.fd, msg)
        except Exception:
            self.handleError(record)

    def close(self):
        try:
            if self.fd is not None:
                os.close(self.fd)
                self.fd=None
        finally:
            super().close()

#-------------------------------------------------------------------------------------------------------------
def setUpLogging(logFileName = None, rank = None):
    """Sends log messages from zCluster to the terminal (stdout) and, if `logFileName` is given, appends them
    to that file too. Any previous zCluster logging set-up is replaced.

    Args:
        logFileName (:obj:`str`, optional): The file to append log messages to. If None, messages only go to
            the terminal.
        rank (:obj:`int`, optional): The MPI rank of this process. If given, each line is labelled with it, so
            that all processes can share one log file.

    Each line of the log starts with the time, the MPI rank (if given), and what the process is working on
    (if set with :func:`setContext`), so that it makes sense on its own.

    Returns:
        The ``zCluster`` logger.

    """

    logger.setLevel(logging.INFO)
    logger.propagate=False
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()
    formatter=LineFormatter(rank = rank)
    handlers=[logging.StreamHandler(sys.stdout)]
    if logFileName is not None:
        handlers.append(AppendFileHandler(logFileName))
    for handler in handlers:
        handler.setFormatter(formatter)
        handler.addFilter(ContextFilter())
        logger.addHandler(handler)
    # Python tracebacks on hard crashes (e.g., segmentation faults in compiled code) go to stderr
    faulthandler.enable()

    return logger

#-------------------------------------------------------------------------------------------------------------
def logProcessInfo(rank = None):
    """Logs the host name and process ID - so that a stuck process mentioned in the log can be found with
    ``ps`` or ``top`` (and inspected with e.g. ``py-spy dump --pid PID``).

    """

    if rank is None:
        logger.info("running on %s (PID %d)" % (socket.gethostname(), os.getpid()))
    else:
        logger.info("MPI process %d running on %s (PID %d)" % (rank, socket.gethostname(), os.getpid()))

#-------------------------------------------------------------------------------------------------------------
def installExceptionHook(comm = None):
    """Logs uncaught exceptions (with the traceback). If an MPI communicator is given, all MPI processes are
    then aborted - otherwise, if one process crashes, the others can wait for it forever.

    Args:
        comm (:obj:`mpi4py.MPI.Comm`, optional): The MPI communicator to abort, if running under MPI.

    """

    def logException(excType, excValue, excTraceback):
        if issubclass(excType, KeyboardInterrupt):
            sys.__excepthook__(excType, excValue, excTraceback)
        elif len(logger.handlers) == 0:
            sys.__excepthook__(excType, excValue, excTraceback)
        else:
            msg="".join(traceback.format_exception(excType, excValue, excTraceback)).rstrip()
            if comm is not None:
                logger.critical("CRASHED - aborting all MPI processes\n%s" % (msg))
            else:
                logger.critical("CRASHED\n%s" % (msg))
        if comm is not None:
            sys.stdout.flush()
            sys.stderr.flush()
            comm.Abort(1)

    sys.excepthook=logException

#-------------------------------------------------------------------------------------------------------------
class Watchdog:
    """Logs a warning, including where in the code this process currently is, if a task takes longer than
    expected - and again each time that amount of time passes - so that stuck processes can be spotted in the
    log.

    Usage::

        watchdog=Watchdog(warnAfterMin = 30)
        for obj in catalog:
            watchdog.start(obj['name'])
            ...
        watchdog.stop()

    Args:
        warnAfterMin (:obj:`float`): Time (in minutes) after which to warn that a task is taking too long.
            Set to None or <= 0 to disable.

    """

    def __init__(self, warnAfterMin = 30):
        self.warnAfterSec=warnAfterMin*60 if warnAfterMin is not None and warnAfterMin > 0 else None
        self.mainThreadId=threading.main_thread().ident
        self.lock=threading.Lock()
        self.timer=None
        self.label=None
        self.t0=None

    def start(self, label):
        """Starts timing the task `label` (stopping the timer for any previous task)."""
        self.stop()
        if self.warnAfterSec is None:
            return
        with self.lock:
            self.label=label
            self.t0=time.time()
            self._schedule()

    def stop(self):
        """Stops timing the current task."""
        with self.lock:
            if self.timer is not None:
                self.timer.cancel()
            self.timer=None
            self.label=None

    def _schedule(self):
        self.timer=threading.Timer(self.warnAfterSec, self._warn)
        self.timer.daemon=True
        self.timer.start()

    def _warn(self):
        with self.lock:
            if self.label is None:
                return
            label, t0=self.label, self.t0
            frame=sys._current_frames().get(self.mainThreadId)
            stack="".join(traceback.format_stack(frame)).rstrip() if frame is not None else "(unknown)"
            what="" if label == _context else " on %s" % (label)
            logger.warning("WARNING: still working%s after %.0f min - this process may be stuck."
                           " It is currently at:\n%s" % (what, (time.time()-t0)/60, stack))
            self._schedule()
