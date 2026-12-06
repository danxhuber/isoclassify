import mwdust
import numpy as np
import pandas as pd
import astropy.units as units
from astropy.coordinates import SkyCoord
#from dustmaps.bayestar import BayestarWebQuery
import mwdust
from isoclassify import DATADIR

from . import PACKAGEDIR
from .bands import EXT_ANCHOR_WAVELENGTHS, EXT_INTERP_WAVELENGTHS

def query_dustmodel_coords(ra,dec,dust):
    if dust == 'allsky':
        reddenMap = mwdust.Combined19()
        ext = extinction('green19')
    if dust == 'green19':
        reddenMap = mwdust.Green19()
        ext = extinction('green19')
    if dust == 'zero':
        reddenMap = mwdust.Zero()
        ext = extinction('cardelli')
    if dust == 'none':
        reddenMap = 0
        ext = extinction('cardelli')
        print('no dustmap, fitting for reddening if multiple photometric bands are provided.')
        return reddenMap,ext

    sightLines = SkyCoord(ra*units.deg,dec*units.deg,frame='icrs')
    sightLines = sightLines.transform_to('galactic')

    distanceSamples = np.loadtxt(f"{PACKAGEDIR}/data/distance-samples-green19.txt",delimiter=',')*1000.

    reddenContainer = reddenMap(sightLines.l.value,sightLines.b.value,distanceSamples/1000.)

    del reddenMap # To clear reddenMap from memory

    dustModelDF = pd.DataFrame({'ra': [ra], 'dec': [dec]})

    for index in range(len(reddenContainer)):
        dustModelDF['av_'+str(round(distanceSamples[index],6))] = reddenContainer[index]

    return dustModelDF,ext

# R_lambda values to convert E(B-V) given by dustmaps to extinction in
# a given passband.  The two main caveats with this are: - strictly
# speaking only cardelli is consistent with the BC tables used in the
# MIST grid, but using wrong R_lambda's for the newer Green et
# al. dustmaps is (probably) worse.  - some values were interpolated
# to passbands that aren't included in the Schlafly/Green tables.

def extinction(law):

    if (law == 'cardelli'):
        out = {}

        with open(f"{PACKAGEDIR}/data/extinction-vector-cardelli-iso.txt") as f:

            for line in f:
                (key,val) = line.split(',')
                out[key] = float(val)

    if (law == 'schlafly11'):
        out = {}

        with open(f"{PACKAGEDIR}/data/extinction-vector-schlafly11-iso.txt") as f:

            for line in f:
                (key,val) = line.split(',')
                out[key] = float(val)

    if (law == 'schlafly16'):
        # see http://argonaut.skymaps.info/usage under "Gray Component". this is a lower limit.
        grayoffset=0.063
        out = {}

        with open(f"{PACKAGEDIR}/data/extinction-vector-schlafly16-iso.txt") as f:

            for line in f:
                (key,val) = line.split(',')
                out[key] = float(val)+grayoffset

    if (law == 'green19'):
        out = {}

        with open(f"{PACKAGEDIR}/data/extinction-vector-green19-iso.txt") as f:

            for line in f:
                (key,val) = line.split(',')
                out[key] = float(val)
    return add_interpolated_coefficients(out)

def add_interpolated_coefficients(out):
    """Add coefficients for bands missing from an extinction-law file (e.g. Roman), interpolating the law's
    own SDSS and 2MASS coefficients linearly in log(A/E(B-V)) versus log(wavelength); see bands.py."""
    keys = [k for k in sorted(EXT_ANCHOR_WAVELENGTHS, key=EXT_ANCHOR_WAVELENGTHS.get) if k in out]
    loglam = np.log10([EXT_ANCHOR_WAVELENGTHS[k] for k in keys])
    logcoef = np.log10([out[k] for k in keys])
    for key, lam in EXT_INTERP_WAVELENGTHS.items():
        if key in out:
            continue
        if not (loglam[0] <= np.log10(lam) <= loglam[-1]):
            raise ValueError(f'cannot interpolate extinction coefficient {key}: outside anchor wavelengths')
        out[key] = float(10**np.interp(np.log10(lam), loglam, logcoef))
    return out
