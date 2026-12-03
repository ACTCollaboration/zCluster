"""

Random positions tests: draw random positions within a survey footprint, and measure how often zCluster finds
a (chance) optical overdensity at them - i.e., the optSNR thresholds that give a chosen false detection rate.
These are used by ``zCluster --random-positions-test``.

Footprints can be given as FITS images with a WCS (non-zero pixels are inside the footprint) or as MOC FITS
files (needs the ``mocpy`` package). If several files are given, the footprint is their union.

"""

import os
import numpy as np
import astropy.io.fits as pyfits
import astropy.table as atpy
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u

# Fractions of random positions passing an optSNR threshold, used by analyseRandomPositions
DEFAULT_RATES=[0.001, 0.005, 0.01, 0.02, 0.05, 0.10]
FULL_SKY_DEG2=4*np.pi*(180/np.pi)**2

#------------------------------------------------------------------------------------------------------------
class ImageMask:
    """A footprint given as a FITS image with a WCS: pixels with non-zero values are inside the footprint.

    The image is read in chunks of rows, and stored as packed bits, so that big masks (e.g., 0.5 arcmin
    resolution, full sky) only take ~1/8 of the memory of an 8-bit image. Compressed images are supported.

    """

    def __init__(self, fileName, numRowsPerChunk = 1000):
        self.fileName=fileName
        with pyfits.open(fileName) as img:
            hdu=None
            for h in img:
                if h.is_image and h.header.get('NAXIS', 0) >= 2:
                    hdu=h
                    break
            if hdu is None:
                raise Exception("No image found in %s" % (fileName))
            self.wcs=WCS(hdu.header).celestial
            shape=hdu.shape
            if len(shape) != 2:
                raise Exception("Mask image in %s should be 2d (shape: %s)" % (fileName, str(shape)))
            self.shape=shape
            self.bits=np.zeros((shape[0], (shape[1]+7)//8), dtype = np.uint8)
            for start in range(0, shape[0], numRowsPerChunk):
                end=min(start+numRowsPerChunk, shape[0])
                chunk=hdu.section[start:end]
                self.bits[start:end]=np.packbits(np.not_equal(chunk, 0), axis = 1)
                del chunk

    def inside(self, RADeg, decDeg):
        """Returns a boolean array, True for positions inside the footprint."""
        with np.errstate(invalid = 'ignore'):
            x, y=self.wcs.world_to_pixel(SkyCoord(RADeg, decDeg, unit = 'deg', frame = 'icrs'))
        x=np.asarray(x)
        y=np.asarray(y)
        ok=np.isfinite(x) & np.isfinite(y)
        xi=np.full(len(x), -1, dtype = np.int64)
        yi=np.full(len(y), -1, dtype = np.int64)
        xi[ok]=np.round(x[ok]).astype(np.int64)
        yi[ok]=np.round(y[ok]).astype(np.int64)
        ok=ok & (xi >= 0) & (xi < self.shape[1]) & (yi >= 0) & (yi < self.shape[0])
        result=np.zeros(len(x), dtype = bool)
        result[ok]=(self.bits[yi[ok], xi[ok] >> 3] >> (7-(xi[ok] & 7))) & 1 == 1
        return result

#------------------------------------------------------------------------------------------------------------
class MOCMask:
    """A footprint given as a MOC (Multi-Order Coverage map) FITS file. Needs the ``mocpy`` package."""

    def __init__(self, fileName):
        try:
            from mocpy import MOC
        except ImportError:
            raise Exception("Reading MOC footprint files needs the mocpy package (pip install mocpy)")
        self.fileName=fileName
        self.moc=MOC.from_fits(fileName)

    def inside(self, RADeg, decDeg):
        """Returns a boolean array, True for positions inside the footprint."""
        return np.asarray(self.moc.contains_lonlat(np.asarray(RADeg)*u.deg, np.asarray(decDeg)*u.deg), dtype = bool)

#------------------------------------------------------------------------------------------------------------
def isMOCFile(fileName):
    """Returns True if fileName looks like a MOC FITS file (a binary table HDU with NUNIQ ordering)."""
    with pyfits.open(fileName) as img:
        for hdu in img[1:]:
            if isinstance(hdu, pyfits.BinTableHDU):
                if hdu.header.get('ORDERING', '').upper() == 'NUNIQ' or 'MOCORDER' in hdu.header or 'MOCORD_S' in hdu.header:
                    return True
    return False

#------------------------------------------------------------------------------------------------------------
class Footprint:
    """The union of one or more footprint files (FITS images with a WCS, where non-zero pixels are inside the
    footprint, and/or MOC FITS files).

    Args:
        fileNames (:obj:`list`): Paths to the footprint files.

    """

    def __init__(self, fileNames):
        if isinstance(fileNames, str):
            fileNames=[fileNames]
        self.fileNames=list(fileNames)
        self.masks=[]
        for fileName in self.fileNames:
            if os.path.exists(fileName) == False:
                raise Exception("Footprint file not found: %s" % (fileName))
            if isMOCFile(fileName):
                self.masks.append(MOCMask(fileName))
            else:
                self.masks.append(ImageMask(fileName))

    def inside(self, RADeg, decDeg):
        """Returns a boolean array, True for positions inside any of the footprint files."""
        result=np.zeros(len(RADeg), dtype = bool)
        for mask in self.masks:
            todo=np.logical_not(result)
            if todo.any():
                result[todo]=mask.inside(RADeg[todo], decDeg[todo])
        return result

#------------------------------------------------------------------------------------------------------------
def randomPositionsOnSphere(num, rng):
    """Returns num positions (RADeg, decDeg) distributed uniformly on the sphere."""
    RADeg=rng.uniform(0, 360, num)
    decDeg=np.degrees(np.arcsin(rng.uniform(-1, 1, num)))
    return RADeg, decDeg

#------------------------------------------------------------------------------------------------------------
def makeRandomPositions(footprint, numPositions, excludeRADeg = None, excludeDecDeg = None,
                        excludeRadiusArcmin = 5.0, minAbsGalLatDeg = 20.0, seed = 1, batchSize = 1000000,
                        minDrawsForArea = 5000000, maxDraws = 500000000):
    """Draws random positions distributed uniformly on the sky within a footprint, avoiding given positions
    (e.g., the clusters in the catalog being tested).

    Args:
        footprint (:obj:`Footprint`): The footprint.
        numPositions (:obj:`int`): Number of random positions wanted.
        excludeRADeg, excludeDecDeg (:obj:`np.ndarray`, optional): Positions to avoid.
        excludeRadiusArcmin (:obj:`float`): Reject random positions within this distance of any position in
            excludeRADeg, excludeDecDeg.
        minAbsGalLatDeg (:obj:`float`): Reject random positions with Galactic latitude below this (absolute value;
            default 20 degrees, as areas closer to the Galactic plane are not usable for finding clusters). Set
            to 0 for no cut.
        seed (:obj:`int`): Random number generator seed (the same inputs and seed give the same positions).
        batchSize (:obj:`int`): Number of positions drawn on the sphere at a time.
        minDrawsForArea (:obj:`int`): Draw at least this many positions on the sphere, for the footprint area
            estimate (5 million gives an area good to ~0.5% for a 3000 deg2 footprint). Positions after the first
            numPositions are not used.
        maxDraws (:obj:`int`): Give up after drawing this many positions on the sphere (e.g., if the footprint
            is empty).

    Returns:
        An astropy Table (columns: name, RADeg, decDeg, glat, nearestExcludeArcmin) and a dictionary with the
        area of the footprint, and the area left after the Galactic latitude and exclusion cuts (in deg2).

    """

    rng=np.random.default_rng(seed)
    if excludeRADeg is not None and len(excludeRADeg) > 0:
        excludeCoords=SkyCoord(excludeRADeg, excludeDecDeg, unit = 'deg')
    else:
        excludeCoords=None
    RAList, decList, glatList, sepList=[], [], [], []
    numDrawn, numInFootprint, numKept=0, 0, 0
    while numKept < numPositions or numDrawn < minDrawsForArea:
        if numDrawn >= maxDraws:
            raise Exception("Only found %d random positions in the footprint (and passing the cuts) after %d draws"
                            " - is the footprint empty?" % (numKept, numDrawn))
        RADeg, decDeg=randomPositionsOnSphere(batchSize, rng)
        numDrawn=numDrawn+batchSize
        inFootprint=footprint.inside(RADeg, decDeg)
        numInFootprint=numInFootprint+inFootprint.sum()
        RADeg, decDeg=RADeg[inFootprint], decDeg[inFootprint]
        if len(RADeg) == 0:
            continue
        coords=SkyCoord(RADeg, decDeg, unit = 'deg')
        glat=coords.galactic.b.deg
        keep=np.abs(glat) >= minAbsGalLatDeg
        if excludeCoords is not None:
            idx, sep, _=coords.match_to_catalog_sky(excludeCoords)
            sepArcmin=sep.arcmin
            keep=keep & (sepArcmin >= excludeRadiusArcmin)
        else:
            sepArcmin=np.full(len(RADeg), np.nan)
        numKept=numKept+keep.sum()
        RAList.append(RADeg[keep])
        decList.append(decDeg[keep])
        glatList.append(glat[keep])
        sepList.append(sepArcmin[keep])

    tab=atpy.Table()
    tab['name']=["RANDOM-%06d" % (i+1) for i in range(numPositions)]
    tab['RADeg']=np.concatenate(RAList)[:numPositions]
    tab['decDeg']=np.concatenate(decList)[:numPositions]
    tab['glat']=np.concatenate(glatList)[:numPositions]
    tab['nearestExcludeArcmin']=np.concatenate(sepList)[:numPositions]
    footprintAreaDeg2=FULL_SKY_DEG2*numInFootprint/numDrawn
    areas={'footprintAreaDeg2': footprintAreaDeg2,
           'usedAreaDeg2': footprintAreaDeg2*numKept/max(numInFootprint, 1)}

    return tab, areas

#------------------------------------------------------------------------------------------------------------
def optSNRThreshold(randomOptSNR, numRandoms, rate):
    """Returns the optSNR threshold exceeded by a fraction rate of numRandoms random positions, and the number
    of random positions above it. Random positions with no result (randomOptSNR not given for them) count as
    below any threshold. If rate*numRandoms < 1, the threshold can't be measured, and (None, 0) is returned.

    """

    values=np.sort(np.asarray(randomOptSNR, dtype = float)[np.isfinite(randomOptSNR)])[::-1]
    numAbove=int(np.round(rate*numRandoms))
    if numAbove < 1:
        return None, 0
    if numAbove >= len(values):
        return -np.inf, len(values)
    # Threshold half way between the numAbove-th highest value and the next one down
    threshold=(values[numAbove-1]+values[numAbove])/2

    return threshold, int((values > threshold).sum())

#------------------------------------------------------------------------------------------------------------
def analyseRandomPositions(randomResults, numRandoms, catalogResults = None, numCatalog = None,
                           rates = DEFAULT_RATES, zBinEdges = [0.0, 0.3, 0.5, 0.7, 0.9, 1.1, 1.5, 3.0]):
    """Finds the optSNR thresholds above which given fractions of random positions are found, i.e., the
    thresholds that give a chosen chance (false) detection rate, and how many objects in the real catalog pass
    each of them.

    Args:
        randomResults (:obj:`list`): zCluster results (dictionaries with keys 'z', 'optSNR') at the random
            positions. Objects with z < 0 (no result) count as below any threshold.
        numRandoms (:obj:`int`): Total number of random positions (including any with no result).
        catalogResults (:obj:`list`, optional): zCluster results for the real catalog.
        numCatalog (:obj:`int`, optional): Total number of objects in the real catalog (default: the length of
            catalogResults).
        rates (:obj:`list`): Fractions of random positions above the threshold.
        zBinEdges (:obj:`list`): Redshift bins for the breakdown of random positions above each threshold by
            their reported z.

    Returns:
        An astropy Table (one row per rate) and a text summary.

    """

    randomZ=np.array([obj['z'] for obj in randomResults], dtype = float)
    randomOptSNR=np.array([obj['optSNR'] if obj['z'] > 0 else np.nan for obj in randomResults], dtype = float)
    numNoResult=numRandoms-np.isfinite(randomOptSNR).sum()
    if catalogResults is not None:
        if numCatalog is None:
            numCatalog=len(catalogResults)
        catalogOptSNR=np.array([obj['optSNR'] if obj['z'] > 0 else np.nan for obj in catalogResults], dtype = float)

    tab=atpy.Table()
    tab['rate']=rates
    thresholds, numAbove, numCatalogAbove=[], [], []
    for rate in rates:
        threshold, n=optSNRThreshold(randomOptSNR, numRandoms, rate)
        thresholds.append(np.nan if threshold is None else threshold)
        numAbove.append(n)
        if catalogResults is not None and threshold is not None:
            numCatalogAbove.append(int((catalogOptSNR > threshold).sum()))
        else:
            numCatalogAbove.append(-1)
    tab['optSNRThreshold']=thresholds
    tab['numRandomsAbove']=numAbove
    if catalogResults is not None:
        tab['numCatalogAbove']=numCatalogAbove
        tab['fracCatalogAbove']=np.array(numCatalogAbove, dtype = float)/numCatalog
    tab.meta['NRANDOMS']=numRandoms
    tab.meta['NNORES']=numNoResult
    if catalogResults is not None:
        tab.meta['NCATALOG']=numCatalog

    lines=["Random positions test: %d random positions (%d with no result, which count as below every threshold)"
           % (numRandoms, numNoResult)]
    if numNoResult > 0.05*numRandoms:
        lines.append("WARNING: %.0f%% of random positions have no result - check that the footprint matches the"
                     " survey coverage" % (100*numNoResult/numRandoms))
    lines.append("")
    lines.append("Thresholds giving the chosen fraction of random positions with optSNR > threshold:")
    header="%8s %16s %14s" % ("rate", "optSNR threshold", "random above")
    if catalogResults is not None:
        header=header+"  %s" % ("catalog objects above (of %d)" % (numCatalog))
    lines.append(header)
    for row in tab:
        if np.isnan(row['optSNRThreshold']):
            lines.append("%7.1f%% %16s %14s  (need >= %d random positions)" % (100*row['rate'], "-", "-",
                         int(np.ceil(1/row['rate']))))
            continue
        line="%7.1f%% %16.2f %14d" % (100*row['rate'], row['optSNRThreshold'], row['numRandomsAbove'])
        if catalogResults is not None:
            line=line+"  %d (%.1f%%)" % (row['numCatalogAbove'], 100*row['fracCatalogAbove'])
        lines.append(line)
    lines.append("")
    lines.append("Thresholds set by fewer than ~10 random positions are noisy - use more random positions for"
                 " the lowest rates.")

    # Where (in z) are the random positions above each threshold?
    lines.append("")
    lines.append("Random positions above each threshold, by reported z:")
    measured=[row for row in tab if not np.isnan(row['optSNRThreshold'])]
    lines.append("%11s %8s" % ("z", "with z") + "".join(["%9s" % ("%.1f%%" % (100*row['rate'])) for row in measured]))
    for zMin, zMax in zip(zBinEdges[:-1], zBinEdges[1:]):
        inBin=(randomZ >= zMin) & (randomZ < zMax)
        line="%5.2f-%5.2f %8d" % (zMin, zMax, inBin.sum())
        for row in measured:
            line=line+"%9d" % ((inBin & (randomOptSNR > row['optSNRThreshold'])).sum())
        lines.append(line)

    return tab, "\n".join(lines)
