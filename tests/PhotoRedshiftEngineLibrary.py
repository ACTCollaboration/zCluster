"""Robot Framework keyword library for PhotoRedshiftEngine tests.

These run offline: galaxies are made from one of the engine's own SED templates at known redshifts (chosen to
fall between redshift grid points), so no catalog queries are needed. zCluster is imported from the given
source tree (not whatever version happens to be installed).

"""

import os
import sys
import copy
import numpy as np
from robot.api import logger
from robot.api.deco import keyword, library

@library(scope = 'SUITE')
class PhotoRedshiftEngineLibrary:

    def __init__(self, zcluster_root = None):
        if zcluster_root is None:
            zcluster_root=os.path.abspath(os.path.join(os.path.dirname(__file__), os.pardir))
        self.root=os.path.abspath(zcluster_root)
        sys.path.insert(0, self.root)
        from zCluster import PhotoRedshiftEngine
        if not os.path.abspath(PhotoRedshiftEngine.__file__).startswith(self.root+os.path.sep):
            raise Exception("Imported PhotoRedshiftEngine from %s, not from source tree %s"
                            % (PhotoRedshiftEngine.__file__, self.root))
        self.module=PhotoRedshiftEngine
        self.engine=None

    @keyword
    def make_engine(self, passband_set = 'LSST', template_set = 'DECaLSDR10_learned_N20', z_step = 0.01):
        """Sets up the PhotoRedshiftEngine used by the other keywords.

        """
        self.engine=self.module.PhotoRedshiftEngine(-24., passbandSet = passband_set, templateSet = template_set,
                                                    zStep = float(z_step))
        logger.info("Engine: %d z grid points, %d models, from %s" % (len(self.engine.zRange),
                                                                    self.engine.modelFlux.shape[0],
                                                                    self.module.__file__))

    @keyword
    def make_synthetic_catalog(self, num_galaxies = 200, z_min = 0.1, z_max = 1.0, r_mag = 21.0,
                               mag_err = 0.02, seed = 1):
        """Returns a catalog of noise-free galaxies made from the first SED template, at random redshifts that
        are placed half-way between redshift grid points, plus or minus up to 0.4 grid steps (so the nearest
        grid point is always wrong by at least 0.1 grid steps). Each galaxy has its true redshift in 'z_true'.

        """
        from astLib import astSED
        e=self.engine
        rng=np.random.default_rng(int(seed))
        zStep=e.zRange[1]-e.zRange[0]
        gridIndices=rng.integers(np.searchsorted(e.zRange, float(z_min)), np.searchsorted(e.zRange, float(z_max)),
                                 int(num_galaxies))
        zTrue=e.zRange[gridIndices]+(0.5+rng.uniform(-0.4, 0.4, int(num_galaxies)))*zStep
        s=astSED.SED()
        s.loadFromFile(sorted(e.SEDFiles)[0])
        rIndex=e.bands.index('r')
        catalog=[]
        for z in zTrue:
            s.redshift(z)
            flux=s.getSEDDict(e.passbandsList)['flux']
            # Inverse of the mag -> flux conversion in PhotoRedshiftEngine._prepareFluxes
            mags=-2.5*np.log10(flux*e.effLMicron2/(3e-13*1e23))-48.6
            mags=mags-mags[rIndex]+float(r_mag)
            galaxy={'z_true': z}
            for band, mag in zip(e.bands, mags):
                galaxy[band]=mag
                galaxy[band+'Err']=float(mag_err)
            catalog.append(galaxy)

        return catalog

    @keyword
    def run_photo_zs(self, catalog, **kwargs):
        """Runs calcPhotoRedshifts (with calcMLRedshiftAndOdds = True) on a copy of the catalog and returns it.
        Keyword arguments (e.g., returnPZ, refineZPhot) are passed on.

        """
        kwargs={k: (str(v).lower() == 'true') for k, v in kwargs.items()}
        catalog=copy.deepcopy(catalog)
        self.engine.calcPhotoRedshifts(catalog, calcMLRedshiftAndOdds = True, **kwargs)
        return catalog

    @keyword
    def median_abs_z_error_in_grid_steps(self, catalog):
        """Returns median |zPhot - z_true| in units of the redshift grid step.

        """
        zStep=self.engine.zRange[1]-self.engine.zRange[0]
        err=np.median(np.abs(np.array([g['zPhot']-g['z_true'] for g in catalog])))/zStep
        logger.info("median |zPhot - z_true| = %.3f grid steps" % (err))
        return float(err)

    @keyword
    def zphot_should_be_on_grid(self, catalog):
        """Every zPhot must be a redshift grid point.

        """
        zPhot=np.array([g['zPhot'] for g in catalog])
        offGrid=np.logical_not(np.isin(zPhot, self.engine.zRange))
        if offGrid.any():
            raise AssertionError("%d zPhot values are not on the redshift grid" % (offGrid.sum()))

    @keyword
    def zphot_should_be_within_half_grid_step(self, catalog, reference):
        """Every zPhot in catalog must be within half a grid step of the zPhot in reference.

        """
        zStep=self.engine.zRange[1]-self.engine.zRange[0]
        diff=np.abs(np.array([g['zPhot'] for g in catalog])-np.array([g['zPhot'] for g in reference]))
        if diff.max() > 0.5*zStep*(1+1e-9):
            raise AssertionError("max |zPhot difference| = %.5f > half a grid step (%.5f)" % (diff.max(), 0.5*zStep))

    @keyword
    def catalogs_should_have_same_values(self, catalog, reference, *keys):
        """Values of the given keys must be identical in both catalogs.

        """
        for key in keys:
            a=np.array([g[key] for g in catalog])
            b=np.array([g[key] for g in reference])
            if not np.array_equal(a, b):
                raise AssertionError("'%s' differs (max |difference| = %g)" % (key, np.abs(a-b).max()))

    @keyword
    def catalog_should_not_have_pz(self, catalog):
        """No galaxy may have 'pz' or 'pz_z' keys.

        """
        if any('pz' in g or 'pz_z' in g for g in catalog):
            raise AssertionError("catalog has p(z) although returnPZ = False")

    @keyword
    def pz_should_be_normalised_float32(self, catalog):
        """p(z) must be float32, and integrate to 1 for fittable galaxies.

        """
        for g in catalog:
            if g['pz'].dtype != np.float32:
                raise AssertionError("p(z) dtype is %s, not float32" % (g['pz'].dtype))
            norm=np.trapezoid(g['pz'], g['pz_z'])
            if not np.isclose(norm, 1.0, rtol = 1e-5):
                raise AssertionError("p(z) integrates to %.6f, not 1" % (norm))

    @keyword
    def peak_offset_should_recover_gaussian_peak(self, offset_in_steps = 0.3):
        """For a Gaussian p(z) peaking off-grid, _peakOffset must recover the true offset (exact for a
        Gaussian, since ln p(z) is then a parabola).

        """
        e=self.engine
        zStep=e.zRange[1]-e.zRange[0]
        peakIndex=len(e.zRange)//3
        zPeak=e.zRange[peakIndex]+float(offset_in_steps)*zStep
        pz=np.exp(-0.5*((e.zRange-zPeak)/(3*zStep))**2)
        z, odds=e.calculateMLRedshiftAndOdds(pz, refine = True)
        if not np.isclose(z, zPeak, rtol = 0, atol = 1e-6*zStep):
            raise AssertionError("refined z = %.8f, true peak = %.8f" % (z, zPeak))
