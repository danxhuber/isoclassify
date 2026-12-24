import copy
import time,pdb

import ephem
import pandas as pd
import numpy as np
from astropy.io import ascii
from itertools import product

from .pdf import *  # part of isoclassify package (to do make explicit import)
from .priors import * # part of isoclassify package (to do make explicit import)
from .plot import * # part of isoclassify package (to do make explicit import)
from ..bands import BANDS, ROMAN_BANDS, colors_for, ext_key

class obsdata():
    def __init__(self):
        self.plx = -99.0
        self.plxe = -99.0

        self.teff = -99.0
        self.teffe = -99.0
        self.logg = -99.0
        self.logge = -99.0
        self.feh = -99.0
        self.fehe = -99.0

        self.lum = -99.0
        self.lume = -99.0

        self.bmag = -99.0
        self.bmage = -99.0
        self.vmag = -99.0
        self.vmage = -99.0

        self.btmag = -99.0
        self.btmage = -99.0
        self.vtmag = -99.0
        self.vtmage = -99.0

        self.dmag = -99.0
        self.dmage = -99.0

        self.gmag = -99.0
        self.gmage = -99.0
        self.rmag = -99.0
        self.rmage = -99.0
        self.imag = -99.0
        self.image = -99.0
        self.zmag = -99.0
        self.zmage = -99.0
        self.jmag = -99.0
        self.jmage = -99.0
        self.hmag = -99.0
        self.hmage = -99.0
        self.kmag = -99.0
        self.kmage = -99.0

        self.gamag = -99.0
        self.gamage = -99.0
        self.bpmag = -99.0
        self.bpmage = -99.0
        self.rpmag = -99.0
        self.rpmage = -99.0

        for band in ROMAN_BANDS:
            setattr(self, band, -99.0)
            setattr(self, band+'e', -99.0)

        self.numax = -99.0
        self.numaxe = -99.0
        self.dnu = -99.0
        self.dnue = -99.0

        # [alpha/Fe] constraint; if not given, ALPHA_PRIOR is used for grids with an [alpha/Fe] dimension
        self.alpha = -99.0
        self.alphae = -99.0

        # maximum Av and number of Av values for the extinction fit (dust=none); -99: use
        # AVMAX_DEFAULT and AV_STEPS
        self.avmax = -99.0
        self.avsteps = -99

    def addavmax(self,value):
        self.avmax = value

    def addavsteps(self,value):
        self.avsteps = value

    def addalpha(self,value,sigma):
        self.alpha = value
        self.alphae = sigma

    def addspec(self,value,sigma):
        self.teff = value[0]
        self.teffe = sigma[0]
        self.logg = value[1]
        self.logge = sigma[1]
        self.feh = value[2]
        self.fehe = sigma[2]

    def addlum(self,value,sigma):
        self.lum = value[0]
        self.lume = sigma[0]

    def addbv(self,value,sigma):
        self.bmag = value[0]
        self.bmage = sigma[0]
        self.vmag = value[1]
        self.vmage = sigma[1]

    def addbvt(self,value,sigma):
        self.btmag = value[0]
        self.btmage = sigma[0]
        self.vtmag = value[1]
        self.vtmage = sigma[1]

    def addgriz(self,value,sigma):
        self.gmag = value[0]
        self.gmage = sigma[0]
        self.rmag = value[1]
        self.rmage = sigma[1]
        self.imag = value[2]
        self.image = sigma[2]
        self.zmag = value[3]
        self.zmage = sigma[3]

    def addjhk(self,value,sigma):
        self.jmag = value[0]
        self.jmage = sigma[0]
        self.hmag = value[1]
        self.hmage = sigma[1]
        self.kmag = value[2]
        self.kmage = sigma[2]

    def addgaia(self,value,sigma):
        self.gamag = value[0]
        self.gamage = sigma[0]
        self.bpmag = value[1]
        self.bpmage = sigma[1]
        self.rpmag = value[2]
        self.rpmage = sigma[2]

    def addroman(self,value,sigma):
        for i, band in enumerate(ROMAN_BANDS):
            setattr(self, band, value[i])
            setattr(self, band+'e', sigma[i])

    def addplx(self,value,sigma):
        self.plx = value
        self.plxe = sigma

    def adddmag(self,value,sigma):
        self.dmag = value
        self.dmage = sigma

    def addseismo(self,value,sigma):
        self.numax = value[0]
        self.numaxe = sigma[0]
        self.dnu = value[1]
        self.dnue = sigma[1]

    def addcoords(self,value1,value2):
        self.ra = value1
        self.dec = value2

class resdata():
    def __init__(self):
        self.teff = 0.0
        self.teffep = 0.0
        self.teffem = 0.0
        self.teffpx = 0.0
        self.teffpy = 0.0
        self.logg = 0.0
        self.loggep = 0.0
        self.loggem = 0.0
        self.loggpx = 0.0
        self.loggpy = 0.0
        self.feh = 0.0
        self.fehep = 0.0
        self.fehem = 0.0
        self.fehpx = 0.0
        self.fehpy = 0.0
        self.rad = 0.0
        self.radep = 0.0
        self.radem = 0.0
        self.radpx = 0.0
        self.radpy = 0.0
        self.mass = 0.0
        self.massep = 0.0
        self.massem = 0.0
        self.masspx = 0.0
        self.masspy = 0.0
        self.rho = 0.0
        self.rhoep = 0.0
        self.rhoem = 0.0
        self.rhopx = 0.0
        self.rhopy = 0.0
        self.lum = 0.0
        self.lumep = 0.0
        self.lumem = 0.0
        self.lumpx = 0.0
        self.lumpy = 0.0
        self.age = 0.0
        self.ageep = 0.0
        self.ageem = 0.0
        self.agepx = 0.0
        self.agepy = 0.0
        self.avs = 0.0
        self.avsep = 0.0
        self.avsem = 0.0
        self.avspx = 0.0
        self.avspy = 0.0
        self.dis = 0.0
        self.disep = 0.0
        self.disem = 0.0
        self.dispx = 0.0
        self.dispy = 0.0

        self.teffsec = 0.0
        self.teffsecep = 0.0
        self.teffsecem = 0.0
        self.teffsecpx = 0.0
        self.teffsecpy = 0.0
        self.radsec = 0.0
        self.radsecep = 0.0
        self.radsecem = 0.0
        self.radsecpx = 0.0
        self.radsecpy = 0.0
        self.loggsec = 0.0
        self.loggsecep = 0.0
        self.loggsecem = 0.0
        self.loggsecpx = 0.0
        self.loggsecpy = 0.0
        self.rhosec = 0.0
        self.rhosecep = 0.0
        self.rhosecem = 0.0
        self.rhosecpx = 0.0
        self.rhosecpy = 0.0
        self.masssec = 0.0
        self.masssecep = 0.0
        self.masssecem = 0.0
        self.masssecpx = 0.0
        self.masssecpy = 0.0

        # [alpha/Fe] posterior (grids with an [alpha/Fe] dimension): weighted mean and standard deviation
        self.alpha = 0.0
        self.alphaep = 0.0
        self.alphaem = 0.0

# default Gaussian [alpha/Fe] prior (mean, sigma), used for grids with an [alpha/Fe] dimension
# unless the input provides alpha and alpha_err
ALPHA_PRIOR = (0.0, 0.1)

# extinction fit without a dust map: default number of Av values (and the smallest allowed), default
# maximum Av, the ratio of the Av posterior at the largest Av to its peak above which a warning is
# printed, and the ratio of the Av step to the Av posterior width (mean of the two 1-sigma errors)
# above which a warning is printed (coarser steps bias the Av median, ~0.3 sigma at a ratio of ~0.5)
AV_STEPS = 100
AV_STEPS_MIN = 10
AVMAX_DEFAULT = 1.0
AV_EDGE_WARN = 0.1
AV_STEP_WARN = 1./3.

class extinction():
    def __init__(self):
        self.ab = 1.3454449
        self.av = 1.00

        self.abt = 1.3986523
        self.avt = 1.0602271

        self.ag = 1.2348743
        self.ar = 0.88343449
        self.ai = 0.68095687
        self.az = 0.48308430

        self.aj = 0.28814896
        self.ah = 0.18152716
        self.ak = 0.11505195

        self.aga=1.2348743


def classify(input, model, dustmodel=0, plot=1, useav=-99.0, ext=-99.0, band=''):
    """
    Run grid based classifier

    Args:
        input (object): input object
        model (dict): dictionary of arrays
        dustmodel (Optional[DataFrame]): extinction model
        useav (float): fixed V-band extinction (mag) for dust=none (no dust map): the models are
            reddened by this one Av instead of fitting Av on the avmax/avsteps grid. -99: fit Av.
        ext (float):
    """

    ## constants
    gsun = 27420.010
    numaxsun = 3090.0
    dnusun = 135.1
    teffsun = 5772.0

    # bolometric correction error; kinda needs to be motivated better ...
    bcerr = 0.03

    ## extinction coefficients
    extfactors = ext

    ## class containing output results
    result = resdata()

    # check that every band with input photometry exists in the model grid
    for b in BANDS:
        if (getattr(input, b) > -99.0) and (b not in model):
            raise ValueError(f'input photometry in {b}, but the model grid has no {b}')
    if pd.notnull(band) and (band not in model):
        raise ValueError(f'band {band} is not in the model grid')

    # Av without a dust map (fit_av): either fixed at useav, or fitted on a grid of avsteps values
    # from -0.1*avmax to avmax (default AV_STEPS, i.e. a step of ~1% of the range: coarse for highly
    # reddened stars, fine for nearby ones). The run time scales roughly linearly with the number of
    # Av values. avs: the Av values the models are reddened by (one value if Av is fixed).
    fit_av = (isinstance(dustmodel,pd.DataFrame) == False)
    fixed_av = fit_av and (useav > -99.0)
    if (useav > -99.0) and not fit_av:
        raise ValueError('useav (a fixed Av) cannot be combined with a dust map: use dust=none')
    if (input.avmax > -99.0) and (input.avmax <= 0.0):
        raise ValueError(f'avmax must be positive, got {input.avmax}')
    if (input.avsteps > -99) and ((input.avsteps != int(input.avsteps)) or
                                  (input.avsteps < AV_STEPS_MIN)):
        raise ValueError(f'avsteps must be an integer >= {AV_STEPS_MIN}, got {input.avsteps}')
    if fixed_av:
        avs = np.array([float(useav)])
        print('Av fixed at {:.4f} (useav)'.format(avs[0]))
        if (input.avmax > -99.0):
            print('avmax is ignored: Av is fixed (useav)')
        if (input.avsteps > -99):
            print('avsteps is ignored: Av is fixed (useav)')
    elif fit_av:
        avmax = input.avmax if (input.avmax > -99.0) else AVMAX_DEFAULT
        avsteps = int(input.avsteps) if (input.avsteps > -99) else AV_STEPS
        avs = np.linspace(-0.1*avmax, avmax, avsteps)
        print('Av grid: {} values from {:.4f} to {:.4f} (step {:.4f})'.format(
            avsteps, avs[0], avs[-1], avs[1] - avs[0]))
    else:
        if (input.avmax > -99.0):
            print('avmax is ignored: Av is taken from the dust map')
        if (input.avsteps > -99):
            print('avsteps is ignored: Av is taken from the dust map')

    # grids with an [alpha/Fe] dimension get the [alpha/Fe] prior and weights
    has_alpha = ('alpha' in model)
    if (input.alpha > -99.0) and not has_alpha:
        raise ValueError('input [alpha/Fe] given, but the model grid has no [alpha/Fe] dimension')

    # calculate colors + errors: {(band1, band2): (color, error, available)}
    # (adjacent colours among the Roman bands the star has, see bands.colors_for)
    colors = {}
    for b1, b2 in colors_for([b for b in ROMAN_BANDS if getattr(input, b) > -99.0]):
        m1, m2 = getattr(input, b1), getattr(input, b2)
        e1, e2 = getattr(input, b1+'e'), getattr(input, b2+'e')
        colors[(b1, b2)] = [m1 - m2, np.sqrt(e1**2 + e2**2), (m1 > -99.0) & (m2 > -99.0)]

    # Compute extra color error term based on underestimation of stellar teff errors with nominal 2% error floor:
    if ((input.gmag > -99.0) & (input.kmag > -99.0)):
        gkcol, gkcole = colors[('gmag', 'kmag')][:2]
        gkexcole = compute_extra_gk_color_error(gkcol)
        # Determine which gK error term is greater and use that one:
        print("g - K error from photometry: ",gkcole)
        print("g - K error from best-fit polynomial: ",gkexcole)
        gkcole = max(gkcole,gkexcole)
        print("Using g - K error: ",gkcole)
        colors[('gmag', 'kmag')][1] = gkcole

    # apparent mag to use for distance estimation. set by "band" input
    redmap = -99.0 
    #if (getattr(input,band) > -99.):
    if pd.notnull(band):
        redmap = getattr(input,band)
        redmape = getattr(input,band+'e')
        model_mabs = model[band]
        # correct for companion
        if (input.dmag != -99.):
            dx=-0.4*input.dmag
            dxe=-0.4*input.dmage
            cor=2.5*np.log10(1.+10**dx)
            redmap = redmap+cor
            redmape = np.sqrt( redmape**2 + (dxe*2.5*10**dx/(1.+10**dx))**2)

    # absolute magnitude
    if (input.plx > -99.0):
        mabs = -5.0 * np.log10(1.0 / input.plx) + redmap + 5.0
        mabse = np.sqrt(
            (-5.0 / (input.plx * np.log(10)))**2 * input.plxe**2
            + redmape**2 + bcerr**2)

        # Also compute extra error term for M-dwarfs, only when K band is used for the absolute
        # magnitude (mabs is then M_K; the polynomial is calibrated in M_K):
        if (band == 'kmag') and (mabs > 4.0):
            print("M-dwarf with K band magnitude detected!")
            mabseex = compute_extra_MK_error(mabs)
            print("M_K from photometry: ",mabse)
            print("M_K error from best-fit polynomial: ",mabseex)
            mabse = np.sqrt(mabse**2 + mabseex**2)
            print("After adding in quadrature, using M_K error: ",mabse)
    else:
        mabs = -99.0
        mabse = -99.0


    sig = 4.0

    # magnitudes needed after reddening: bands with input photometry and the distance band (the
    # HRD plot uses only these). Only these are reddened and carried along (saves memory).
    need_bands = [b for b in model_bands(model) if (getattr(input, b) > -99.0) or (b == band)]

    # reddening-dependent cuts (band1, band2, lower, upper): lower < band1 - band2 < upper, or
    # lower < band1 < upper if band2 is None. Absolute magnitude (if a parallax is given) and
    # colours (only if no Teff constraint is given).
    phot_cuts = []
    if (mabs > -99.0):
        phot_cuts.append((band, None, mabs - sig*mabse, mabs + sig*mabse))
    if (input.teff == -99.0):
        for (b1, b2), (col, cole, available) in colors.items():
            if available:
                phot_cuts.append((b1, b2, col - sig*cole, col + sig*cole))

    def phot_select(mod, um=None):
        """Indices of the models in mod that pass the cuts in phot_cuts. Only the models with
        (sorted) indices um are considered; um=None means all models. The cuts are combined
        as boolean masks, which is faster than intersecting index arrays and gives the same,
        sorted indices."""
        def get(key):
            return mod[key] if um is None else mod[key][um]

        # number of models: mod is the model grid, a dict of reddened magnitudes (from reddening)
        # or a structured array, and need not contain the distance band (none may be given)
        if um is not None:
            n = len(um)
        elif isinstance(mod, dict):
            n = len(next(iter(mod.values())))
        else:
            n = len(mod)
        ok = np.ones(n, dtype=bool)

        for b1, b2, lo, hi in phot_cuts:
            v = get(b1) if b2 is None else get(b1) - get(b2)
            ok &= (v > lo) & (v < hi)

        return np.flatnonzero(ok) if um is None else um[ok]

    # pre-select model grid; first only using reddening-independent quantities
    um = np.arange(0,len(model['teff']),1)
    ncut = []  # (constraint, number of models left after it), for the plot if too few are left

    if (input.teff > -99.0):
        ut=np.where((model['teff'] > input.teff-sig*input.teffe) & \
        (model['teff'] < input.teff+sig*input.teffe))[0]
        um=np.intersect1d(um,ut)
        print('teff',len(um))
        ncut.append(('Teff', len(um)))

    if (input.lum > -99.0):
        ut=np.where((model['lum'] > input.lum-sig*input.lume) & \
        (model['lum'] < input.lum+sig*input.lume))[0]
        um=np.intersect1d(um,ut)
        print('lum',len(um))
        ncut.append(('L', len(um)))

    if (input.dnu > 0.0):
        model_dnu = dnusun*model['fdnu']*np.sqrt(10**model['rho'])
        ut = np.where(
            (model_dnu > input.dnu - sig*input.dnue)
            & (model_dnu < input.dnu + sig*input.dnue)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)
        print('dnu', len(um))
        ncut.append(('dnu', len(um)))

    if (input.numax > 0.0):
        model_numax = (numaxsun
                       * (10**model['logg']/gsun)
                       * (model['teff']/teffsun)**(-0.5))
        ut = np.where(
            (model_numax > input.numax - sig*input.numaxe)
            & (model_numax < input.numax + sig*input.numaxe)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)
        print('numax', len(um))
        ncut.append(('numax', len(um)))

    if (input.logg > -99.0):
        ut = np.where(
            (model['logg'] > input.logg - sig*input.logge)
            & (model['logg'] < input.logg + sig*input.logge)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)
        print('logg', len(um))
        ncut.append(('logg', len(um)))

    if (input.feh > -99.0):
        ut = np.where(
            (model['feh'] > input.feh - sig*input.fehe)
            & (model['feh'] < input.feh + sig*input.fehe)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)
        print('feh', len(um))
        ncut.append(('[Fe/H]', len(um)))

    print('number of models used within non-phot obsconstraints:', len(um))
    n_nonphot = len(um)

    def plot_nomatch(mod, um, note):
        """HRD plot without a posterior, when fewer than 10 models (indices um of mod) match the
        constraints: the model grid, the observed values and the matching models, if any, so
        that one can see why the data do not match the models."""
        print('too few models; plotting the HRD without a posterior')
        plothrd(model, (lambda key: mod[key][um]) if len(um) > 0 else None, None, input,
                mabs, mabse, band, extfactors, note=note)

    # bail if there are not enough good models
    if (len(um) < 10):
        if plot:
            plot_nomatch(model, um, 'No posterior: {} models pass the cuts ({})'.format(
                len(um), ', '.join('{}: {}'.format(c, n) for c, n in ncut)))
        return result

    # add reddening. Without a dust map, the models are reddened by Av (fitted on the avs grid, or
    # fixed at useav) whenever Av affects the fit: if the star has a colour or a distance band.
    # With a dust map, Av depends on the distance, so the models are reddened only if a distance
    # band is given.
    has_color = any(c[2] for c in colors.values())    # c: (colour, error, available)
    redden_av = fit_av and (has_color or (redmap > -99.0))
    redden_map = (not fit_av) and (redmap > -99.0)
    if fixed_av and not redden_av:
        print('useav is ignored: no colours or distance band, so Av does not affect the fit')

    if redden_av:
        if fixed_av:
            print('reddening the models by Av = {:.4f} (useav)'.format(avs[0]))
        else:
            print('fitting Av: {} values from {:.3f} to {:.3f} (step {:.4f})'.format(
                len(avs), avs[0], avs[-1], avs[1]-avs[0]))
        mod = reddening(model, um, avs, extfactors, need_bands, phot_select, phot_cuts)
    elif redden_map:
        # redden each model according to the provided map
        mod = reddening_map(
            model, model_mabs, redmap, dustmodel, um, input, extfactors, band,
            need_bands
        )
    else:
        mod = model

    if redden_av or redden_map:
        um = np.arange(0,nrows(mod),1)

        # distance of each (reddened) model, from the photometry in the distance band
        if (redmap > -99.0):
            mod_mabs = mod[band]
            mod['dis'] = 10**((redmap - mod_mabs + 5.0)/5.0)
        print('number of models incl reddening (after phot constraints if Av is fitted):',len(um))

    # next, another model down-select based on reddening-dependent quantities
    # only do this if no spec constraints are available
    # (um=None when um covers all models in mod, which avoids copying full-grid arrays).
    # Models reddened by reddening() already passed these cuts for their Av.
    if not isinstance(mod, ReddenedModels):
        um = phot_select(mod, None if len(um) == nrows(mod) else um)

    print('number of models after phot constraints:',len(um))
    print('----')

    # bail if there are not enough good models
    if (len(um) < 10):
        if redden_av and fixed_av:
            print('WARNING: fewer than 10 models match the photometry for the fixed Av = {:.3f} '
                  '(useav)'.format(avs[0]))
        elif redden_av:
            print('WARNING: fewer than 10 models match the photometry for Av between {:.3f} and {:.3f}; '
                  'if the star may be more reddened, consider a larger avmax'.format(avs[0], avs[-1]))
        if plot:
            cuts = ', '.join(name(b1) if b2 is None else '{}-{}'.format(name(b1), name(b2))
                             for b1, b2, *_ in phot_cuts)
            if not redden_av:
                avrange = ''
            elif fixed_av:
                avrange = ' for A$_V$ = {:.2f} (fixed)'.format(avs[0])
            else:
                avrange = ' for A$_V$ = {:.2f} to {:.2f}'.format(avs[0], avs[-1])
            note = 'No posterior: {} models pass the photometric cuts ({}){}, of {} that pass ' \
                   'the other cuts'.format(len(um), cuts, avrange, n_nonphot)
            plot_nomatch(mod, um, note)
        return result

    def gaussian(x, mu, sig):
        return np.exp(-(x-mu)**2./(2.*sig**2.))

    # quantity key for the selected models um. If um covers all models, mod[key] is used directly,
    # which saves a copy (the result may then be an array of the model grid: never modify it).
    full = (len(um) == nrows(mod))
    def sel(key):
        return mod[key] if full else mod[key][um]

    def mul(acc, x):
        """acc*x, computed in place; acc=None stands for an array of ones. Factors that are 1 for
        all models are skipped (multiplying by 1 is exact), so the products are the same as when
        multiplying all factors in the same order, but use less memory. acc must be a new array."""
        if acc is None:
            return x
        acc *= x
        return acc

    # likelihoods (each factor is a new array)
    tlh = None
    for (b1, b2), (col, cole, available) in colors.items():
        if available:
            tlh = mul(tlh, gaussian(col, sel(b1)-sel(b2), cole))

    if (input.teff > -99):
        tlh = mul(tlh, gaussian(input.teff, sel('teff'), input.teffe))

    if (input.logg > -99.0):
        tlh = mul(tlh, gaussian(input.logg, sel('logg'), input.logge))

    if (input.feh > -99.0):
        tlh = mul(tlh, gaussian(input.feh, sel('feh'), input.fehe))

    if (input.plx > -99.0):
        # Compute most likely value of absolute magnitude:
        mabsIndex = np.argmax(np.exp( (-1./(2.*input.plxe**2))*(input.plx-1./sel('dis'))**2))

        # Only use downselected models based on input parameters:
        downSelMagArr = mod_mabs if full else mod_mabs[um]

        # Compute the likelihood of the maximum magnitude given computed errors:
        tlh = mul(tlh, gaussian(downSelMagArr[mabsIndex],downSelMagArr,mabse))

    if (input.dnu > 0.):
        mod_dnu = dnusun*sel('fdnu')*np.sqrt(10**sel('rho'))
        tlh = mul(tlh, np.exp( -(input.dnu-mod_dnu)**2.0 / (2.0*input.dnue**2.0)))
        del mod_dnu

    if (input.numax > 0.):
        mod_numax = (numaxsun
                     * (10**sel('logg')/gsun)
                     * (sel('teff')/teffsun)**(-0.5))

        tlh = mul(tlh, gaussian(input.numax,mod_numax,input.numaxe))
        del mod_numax

    if (input.lum > -99):
        tlh = mul(tlh, gaussian(input.lum, sel('lum'), input.lume))

    # posterior = metallicity prior * distance prior * isochrone prior (weights) * likelihood
    # * [alpha/Fe] prior
    prob = None

    # metallicity prior (only if no FeH input is given)
    if not (input.feh > -99.0):
        prob = mul(prob, fehprior(sel('feh')))

    # distance prior
    #if (input.plx > -99.0):
    #    lscale = 1350.
    #    dis = sel('dis')
    #    prob = mul(prob, (dis**2/(2.0*lscale**3.))*np.exp(-dis/lscale))
    #    del dis

    # isochrone prior (weights); a new array, since sel may return arrays of the model grid
    tprior = sel('dage')*sel('dmass')
    tprior *= sel('dfeh')
    if has_alpha:
        tprior *= sel('dalpha')
    prob = mul(prob, tprior)
    del tprior

    if tlh is not None:
        prob = mul(prob, tlh)
        del tlh

    # [alpha/Fe] prior: Gaussian, from the input if given, otherwise ALPHA_PRIOR
    if has_alpha:
        if (input.alpha > -99.0):
            alpha_mu, alpha_sig = input.alpha, input.alphae
        else:
            alpha_mu, alpha_sig = ALPHA_PRIOR
        print('[alpha/Fe] prior: {} +/- {}'.format(alpha_mu, alpha_sig))
        prob = mul(prob, gaussian(alpha_mu, sel('alpha'), alpha_sig))

    prob /= np.sum(prob)

    # warn if the Av posterior has not dropped off by the largest Av of the grid
    # (mod.iav: index of the Av of each model in avs)
    if redden_av and not fixed_av:
        pav = np.bincount(mod.iav if full else mod.iav[um], weights=prob, minlength=len(avs))
        if (pav[-1] > AV_EDGE_WARN*np.max(pav)):
            print('WARNING: the Av posterior at the largest Av ({:.3f}) is {:.0%} of its peak; '
                  'the star may be more reddened, consider a larger avmax'.format(
                      avs[-1], pav[-1]/np.max(pav)))

    # [alpha/Fe] posterior: the grid has few discrete [alpha/Fe] values, so summarise it by the
    # probability-weighted mean and standard deviation rather than with getpdf
    if has_alpha:
        alpha_mod = sel('alpha')
        alpha_vals = np.unique(alpha_mod)
        alpha_prob = np.array([prob[alpha_mod == a].sum() for a in alpha_vals])
        result.alpha = np.sum(alpha_prob*alpha_vals)
        result.alphaep = np.sqrt(np.sum(alpha_prob*(alpha_vals-result.alpha)**2))
        result.alphaem = result.alphaep
        print('[alpha/Fe] posterior:', ', '.join(
            '{:+.1f}: {:.3f}'.format(a, p) for a, p in zip(alpha_vals, alpha_prob)))
    if (isinstance(dustmodel,pd.DataFrame) == False):
        names = ['teff', 'logg', 'feh', 'rad', 'mass', 'rho', 'lum', 'age']
        steps = [0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01]
        fixes = [0, 1, 1, 0, 0, 1, 1, 0, 1]

        # Av whenever the models are reddened (a fixed Av is reported with zero error); the
        # distance if it is computed (distance band) and not given by a parallax
        if redden_av:
            names = names + ['avs']
            steps = steps + [0.01]
            fixes = fixes[:len(names) - 1] + [1]

        if ((input.plx == -99.0) & (redmap > -99)):
            names = names + ['dis']
            steps = steps + [0.01]
            fixes = fixes[:len(names) - 1] + [0]

        #if ((input.plx == -99.0) & (map > -99) & (useav > -99.0)):
        #    names=['teff','logg','feh','rad','mass','rho','lum','age','dis']
        #    steps=[0.001,0.01,0.01,0.01,0.01,0.01,0.01,0.01,0.01]
        #    fixes=[0,1,1,0,0,1,1,0,0]

    else:
        #names=['teff','logg','feh','rad','mass','rho','lum','age']
        #steps=[0.001,0.01,0.01,0.01,0.01,0.01,0.01,0.01]
        #fixes=[0,1,1,0,0,1,1,0,1]
        #if (input.plx == -99.0):

        avstep=((np.max(sel('avs'))-np.min(sel('avs')))/10.)
        #pdb.set_trace()

        names = [
            'teff', 'logg', 'feh', 'rad', 'mass', 'rho', 'lum', 'age', 'avs',
           'dis'
        ]
        steps=[0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, avstep, 0.01]
        fixes=[0, 1, 1, 0, 0, 1, 1, 0, 1, 0]

    # [alpha/Fe] gets its own panel; its discrete posterior is computed above, not with getpdf
    if has_alpha:
        names = names + ['alpha']

    # Provision figure
    if plot:
        plotinit()

    ix = 1
    iy = 2
    npar = len(names)

    for j in range(0,npar):
        if (names[j] == 'alpha'):
            x, y = alpha_vals, alpha_prob
            res, err1, err2 = result.alpha, result.alphaep, result.alphaem
        elif fnmatch.fnmatch(names[j],'*lum*'):
            lum=np.log10((sel('rad')**2. * (sel('teff')/5772.)**4.))
            x, y, res, err1, err2 = getpdf(
                lum, prob, name=names[j], step=steps[j], fixed=fixes[j],
                dustmodel=dustmodel)
            del lum
        else:
            xj = sel(names[j])
            # more than one distinct value (min < max: same as len(np.unique) > 1 without NaNs,
            # but no sort)
            if (np.min(xj) < np.max(xj)):
                x, y, res, err1, err2 = getpdf(
                    xj, prob, name=names[j], step=steps[j],
                    fixed=fixes[j],dustmodel=dustmodel
                )
            elif (names[j] == 'avs'):
                res = xj[0]
                err1 = 0.0
                err2 = 0.0
                x = res
                y = 1.0
            else:
                res = 0.0
                err1 = 0.0
                err2 = 0.0
            del xj

        print(names[j], res, err1, err2)

        # warn if the Av grid is coarse compared with the width of the Av posterior
        if redden_av and (not fixed_av) and (names[j] == 'avs'):
            dav = avs[1] - avs[0]
            avwidth = 0.5*(err1 + err2)
            if (dav > AV_STEP_WARN*avwidth):
                print('WARNING: the Av step ({:.4f}) is {} the width of the Av posterior ({:.4f}; '
                      'warning above {:.0%}); the posteriors may be biased, consider a larger '
                      'avsteps (or a smaller avmax)'.format(
                          dav, '{:.0%} of'.format(dav/avwidth) if (avwidth > 0) else 'larger than',
                          avwidth, AV_STEP_WARN))

        setattr(result, names[j], res)
        setattr(result, names[j]+'ep', err1)
        setattr(result, names[j]+'em', err2)
        setattr(result, names[j]+'px', x)
        setattr(result, names[j]+'py', y)

        # Plot individual posteriors
        if plot:
            plotposterior(x, y, res, err1, err2, names, j, ix, iy)
            if (names[j] == 'alpha'):
                # mark the discrete grid values and overlay the [alpha/Fe] prior (right panel is current)
                plt.plot(x, y, 'o', color='C0', markersize=3)
                xt = np.arange(np.min(x)-0.05, np.max(x)+0.05, 0.005)
                yt = gaussian(alpha_mu, xt, alpha_sig)
                plt.plot(xt, yt*np.max(y)/np.max(yt), '--g')
            ix += 2
            iy += 2


    # calculate posteriors for a secondary with a given delta_mag, assuming it has the same
    # distance, age, and metallicity. to do this we'll interpolate the physical properties
    # of the secondary given a delta_mag, and assign it the same posterior probabilities
    # same procedure as used in Kraus+ 16
    if (input.dmag > -99.):
        print(' ')
        print('calculating properties for secondary ...')

        delta_k=input.dmag
        delta_k_err=input.dmage
        print('using dmag=',delta_k,'+/-',delta_k_err,' in ',band)

        # interpolate across constant age and metallicity
        feh_um=sel('feh_init')
        age_um=sel('age')
        mag_um=sel(band)
        feh_un=np.unique(feh_um)
        age_un=np.unique(age_um)

        #adding in the contrast error without sampling is tricky, because that uncertainty
        # is not present in the primary posterior; instead, calculate the secondary
        # posteriors 3 times for +/- contrast errors, and then add those in quadrature
        # *explicitly assumes that the contrast errors are gaussian*
        mds=[delta_k+delta_k_err,delta_k,delta_k-delta_k_err]

        # the new model quantities for the secondary
        mod_sec=np.zeros((5,3,len(prob)))

        # Now reduce model to only those that match metallicity, age, and mass (must be less than max primary mass) conditions:
        ufeh = np.in1d(model['feh_init'],feh_un) # Must match all potential primary initial metallicities
        uage = np.in1d(model['age'],age_un) # Must match all potential primary ages
        umass = np.where(model['mass'] < np.max(sel('mass')))[0] # Must be less than max primary mass
        ufa = np.where((ufeh == True) & (uage == True))[0] # Find intersection of age and feh
        ufam = np.intersect1d(umass,ufa) # Find intersection of mass and ufa
        modelMin = dict((k, model[k][ufam]) for k in model.keys()) # Define minimal model grid

        # insanely inefficient triple loop follows
        for s in range(0,len(mds)):
            for r in range(0,len(feh_un)):
                for k in range (0,len(age_un)):
                    # NB the next line uses model instead of mod, since the interpolation needs
                    # the full model grid rather than the pre-selected models returned by the
                    # reddening routine (which excludes secondary solutions). This may screw
                    # things up when trying to constrain reddening (i.e. dust="none")
                    ux=np.where((modelMin['feh_init'] == feh_un[r]) & (modelMin['age'] == age_un[k]))[0]
                    ux2=np.where((feh_um == feh_un[r]) & (age_um == age_un[k]))[0]
                    sr=np.argsort(modelMin[band][ux])
                    if ((len(ux) == 0) | (len(ux2) == 0)):
                        continue
                    mod_sec[0,s,ux2]=np.interp(mag_um[ux2]+mds[s],modelMin[band][ux[sr]],modelMin['teff'][ux[sr]])
                    mod_sec[1,s,ux2]=np.interp(mag_um[ux2]+mds[s],modelMin[band][ux[sr]],modelMin['logg'][ux[sr]])
                    mod_sec[2,s,ux2]=np.interp(mag_um[ux2]+mds[s],modelMin[band][ux[sr]],modelMin['rad'][ux[sr]])
                    mod_sec[3,s,ux2]=np.interp(mag_um[ux2]+mds[s],modelMin[band][ux[sr]],modelMin['mass'][ux[sr]])
                    mod_sec[4,s,ux2]=np.interp(mag_um[ux2]+mds[s],modelMin[band][ux[sr]],modelMin['rho'][ux[sr]])

        # now get PDFs across all delta mags, add errors in quadrature
        names = ['teff', 'logg', 'rad', 'mass', 'rho']
        steps=[0.001, 0.01, 0.01, 0.01, 0.01]
        fixes=[0, 1, 0, 0, 1]

        ix = 1
        iy = 2
        npar = len(names)
        for j in range(0,5):
            x, y, res_1, err1_1, err2_1 = getpdf(mod_sec[j,0,:], prob, name=names[j], step=steps[j], fixed=fixes[j],dustmodel=dustmodel)
            xo, yo, res_2, err1_2, err2_2 = getpdf(mod_sec[j,1,:], prob, name=names[j], step=steps[j], fixed=fixes[j],dustmodel=dustmodel)
            x, y, res_3, err1_3, err2_3 = getpdf(mod_sec[j,2,:], prob, name=names[j], step=steps[j], fixed=fixes[j],dustmodel=dustmodel)

            finerr1=np.sqrt(err1_2**2 + (np.abs(res_2-res_1))**2)
            finerr2=np.sqrt(err2_2**2 + (np.abs(res_2-res_3))**2)

            print(names[j], res_2, finerr1, finerr2)
            setattr(result, names[j]+'sec', res_2)
            setattr(result, names[j]+'sec'+'ep', finerr1)
            setattr(result, names[j]+'sec'+'em', finerr2)
            setattr(result, names[j]+'sec'+'px', x)
            setattr(result, names[j]+'sec'+'py', y)

            # Plot individual posteriors
            if plot:
                plotposterior_sec(xo,yo, res_2, finerr1, finerr2, names, j, ix, iy)
                ix += 2
                iy += 2


    # Plot HR diagrams
    if plot:
        plothrd(model, sel, prob, input, mabs, mabse, band, extfactors)

    return result

# non-photometric model quantities carried along by the reddening routines
REDDENING_KEYS = [
    'dage', 'dmass', 'dfeh', 'teff', 'logg', 'feh', 'rad', 'mass', 'rho', 'age',
    'dis', 'avs', 'fdnu', 'feh_init', 'lum'
]
# of these, the quantities copied unchanged from the model grid (dis and avs are computed)
COPIED_KEYS = [k for k in REDDENING_KEYS if k not in ('dis', 'avs')]

# optional model quantities (e.g. grids with an [alpha/Fe] dimension), carried along if present
OPTIONAL_KEYS = ['alpha', 'dalpha']

def model_optional(model):
    """Optional quantities (OPTIONAL_KEYS) present in the model grid."""
    return [k for k in OPTIONAL_KEYS if k in model]

def model_bands(model):
    """Magnitudes listed in bands.BANDS that are present in the model grid."""
    return [b for b in BANDS if b in model]

def nrows(mod):
    """Number of models in mod (dict of arrays, structured array, or ReddenedModels)."""
    return len(mod['teff']) if isinstance(mod, dict) else len(mod)

class ReddenedModels():
    """Models reddened by a grid of Av values (extinction fit without a dust map), stored as
    indices to save memory: row r is model idx[r] of the model grid, reddened by avs[iav[r]].
    mod[key] returns a new array with one value per row, computed from the model grid:
    copied quantities (keys), reddened magnitudes (bands in shifts), and Av ('avs').
    Arrays assigned with mod[key] = value (one value per row, e.g. dis) are stored."""

    def __init__(self, model, idx, iav, avs, shifts, keys):
        self.model = model
        self.idx = idx
        self.iav = iav
        self.avs = avs
        self.shifts = shifts  # {band: magnitude shift for each Av in avs}
        self.keys = list(keys)
        self.stored = {}

    def __len__(self):
        return len(self.idx)

    def __contains__(self, key):
        return (key in self.stored) or (key in self.shifts) or (key in self.keys) or (key == 'avs')

    def __getitem__(self, key):
        if key in self.stored:
            return self.stored[key]
        if key == 'avs':
            return self.avs[self.iav]
        if key in self.shifts:
            return self.model[key][self.idx] + self.shifts[key][self.iav]
        if key in self.keys:
            return self.model[key][self.idx]
        raise KeyError(key)

    def __setitem__(self, key, value):
        if len(value) != len(self.idx):
            raise ValueError(f'{key}: {len(value)} values for {len(self.idx)} models')
        self.stored[key] = value

# |A_band1 - A_band2|/A_V below which a cut is treated as independent of Av in av_index_ranges
AV_COEFF_TINY = 1e-9

def av_index_ranges(mags, cuts, avs, kfac):
    """For each model, the range of Av indices (into the equally spaced avs) for which the model
    may pass the cuts (see phot_cuts in classify). Each cut is linear in Av (the reddened
    magnitude or colour is the unreddened one plus Av times kfac, the extinction coefficient
    relative to A_V), so the Av that pass form an interval, computed here directly instead of
    testing every Av. The ranges are widened by one Av step on each side, so they include every
    Av that passes when the cuts are evaluated exactly (rounding errors are much smaller than a
    step). Returns the indices of the models with a non-empty range, and the first and last Av
    index of each range."""
    n = len(next(iter(mags.values())))
    a_lo = np.full(n, -np.inf)
    a_hi = np.full(n, np.inf)
    for b1, b2, lo, hi in cuts:
        v0 = mags[b1] if b2 is None else mags[b1] - mags[b2]
        kd = kfac[b1] - (0.0 if b2 is None else kfac[b2])
        if abs(kd) > AV_COEFF_TINY:
            r1, r2 = (lo - v0)/kd, (hi - v0)/kd
            if kd < 0:
                r1, r2 = r2, r1
            np.maximum(a_lo, r1, out=a_lo)
            np.minimum(a_hi, r2, out=a_hi)
        else:
            # (practically) independent of Av: all Av or none, with a margin for rounding
            eps = 1e-9*(abs(lo) + abs(hi) + 1.0)
            a_lo[~((v0 > lo - eps) & (v0 < hi + eps))] = np.inf
        del v0
    nav = len(avs)
    dav = (avs[-1] - avs[0])/(nav - 1)
    ilo = np.clip(np.ceil((a_lo - avs[0])/dav) - 1, 0, nav)
    ihi = np.clip(np.floor((a_hi - avs[0])/dav) + 1, -1, nav - 1)
    del a_lo, a_hi
    ok = (ilo <= ihi)
    return np.flatnonzero(ok), ilo[ok].astype(np.int16), ihi[ok].astype(np.int16)

# add extinction as a model parameter
def reddening(model, um, avs, extfactors, bands, select, cuts):
    """Redden the pre-selected models (indices um) by each Av in avs. The reddening-dependent cuts
    (select, see phot_select in classify) are applied separately for each Av, and only the
    (model, Av) pairs that pass are kept, as indices (see ReddenedModels). To save time, select is
    evaluated at each Av only for the models whose Av range from av_index_ranges (computed from
    cuts, the cuts that select applies) includes that Av; the other models cannot pass. The rows
    are in the same order (Av, then model index) and the reddened magnitudes are the same as when
    reddening all models first and cutting afterwards, so the results are the same. Only the
    magnitudes in bands are reddened."""

    av = extfactors['av']
    full = (len(um) == len(model['teff']))

    # magnitudes of the pre-selected models (no copy if all models are used), and the magnitude
    # shift for each Av
    mags = dict((cmag, model[cmag] if full else model[cmag][um]) for cmag in bands)
    shifts = dict((cmag, avs*extfactors[ext_key(cmag)]/av) for cmag in bands)

    # models that may pass the cuts, and their range of Av indices
    if (len(avs) > 1):
        kfac = dict((cmag, extfactors[ext_key(cmag)]/av) for cmag in bands)
        cand, ilo, ihi = av_index_ranges(mags, cuts, avs, kfac)
    else:
        cand = np.arange(len(um))
        ilo, ihi = np.zeros(len(um), dtype=np.int16), np.zeros(len(um), dtype=np.int16)

    # model-grid indices of the models that pass the cuts at each Av
    itype = np.int32 if (len(model['teff']) < 2**31) else np.int64
    keep = []
    for i in range(0,len(avs)):
        # NB: in reality, the model mags should also be Av-dependent;
        # hopefully a small effect!
        c = cand[(ilo <= i) & (ihi >= i)]
        red = dict((cmag, mags[cmag][c] + shifts[cmag][i]) for cmag in bands)
        sel = c[select(red)]
        keep.append((sel if full else um[sel]).astype(itype))
        del red, c
    del mags, cand, ilo, ihi

    print('number of models incl reddening (before phot constraints):',len(um)*len(avs))

    iav = np.repeat(np.arange(len(avs), dtype=np.int16), [len(k) for k in keep])
    idx = np.concatenate(keep)
    del keep

    return ReddenedModels(model, idx, iav, avs, shifts, COPIED_KEYS + model_optional(model))

# redden model given a reddening map
def reddening_map(model, model_mabs, redmap, dustmodel, um, input, extfactors,
                  band, bands):
    """Redden the pre-selected models (indices um) with the reddening map. Only the magnitudes
    in bands are reddened and carried along."""

    equ = ephem.Equatorial(
        input.ra*np.pi/180.0, input.dec*np.pi/180.0, epoch=ephem.J2000
    )
    gal = ephem.Galactic(equ)
    lon_deg = gal.lon*180./np.pi
    lat_deg = gal.lat*180./np.pi

    # zero-reddening distance
    dis = 10**((redmap-model_mabs[um]+5)/5.)

    # iterate distance and map a few times
    for i in range(0,1):
        xp = np.concatenate(
            ([0.0],np.array(dustmodel.columns[2:].str[3:],dtype='float'))
        )
        fp = np.concatenate(([0.0],np.array(dustmodel.iloc[0][2:])))
        ebvs = np.interp(x=dis, xp=xp, fp = fp)
        ext_band = extfactors[ext_key(band)]*ebvs
        dis=10**((redmap-ext_band-model_mabs[um]+5)/5.)



    # if no models have been pre-selected (i.e. input is
    # photometry+parallax only), redden all models
    if (len(um) == len(model['teff'])):
        # new dict sharing the (unchanged) arrays of model; reddened magnitudes, dis and avs are new
        # arrays, so model itself is not modified
        model3 = dict((k, v) for k, v in model.items() if k not in model_bands(model))

        for cmag in bands:
            ac = ext_key(cmag)
            av = extfactors['av']
            model3[cmag] = model[cmag] + extfactors[ac] * ebvs

        model3['dis'] = dis
        model3['avs'] = extfactors['av']*ebvs
        #pdb.set_trace()

    # if models have been pre-selected, extract and only redden those
    else:
        optional = model_optional(model)
        mags = bands
        model2 = dict((k, model[k][um]) for k in
                      COPIED_KEYS
                      + optional + mags)
        nmodels = len(model2['teff'])
        keys = REDDENING_KEYS + optional + mags

        dtype = [(key, float) for key in keys]
        model3 = np.zeros(nmodels,dtype=dtype)
        for cmag in mags:
            ac = ext_key(cmag)
            av = extfactors['av']
            model3[cmag] = model2[cmag] + extfactors[ac] * ebvs

        model3['dis']=dis
        model3['avs']=extfactors['av']*ebvs
        keys = COPIED_KEYS + optional
        for key in keys:
            model3[key] = model2[key]

    return model3

########################### M-dwarf error computation and gK to 2% teff uncertainty computation:
def compute_extra_MK_error(abskmag):
    massPoly = np.array([-1.218087354981032275e-04,3.202749540513295540e-03,
-2.649332720970200630e-02,5.491458806424324990e-02,6.102330369026183476e-02,
6.122397810371335014e-01])

    massPolyDeriv = np.array([-6.090436774905161376e-04,1.281099816205318216e-02,
-7.947998162910602238e-02,1.098291761284864998e-01,6.102330369026183476e-02])

    kmagExtraErr = abs(0.021*np.polyval(massPoly,abskmag)/np.polyval(massPolyDeriv,abskmag))

    return kmagExtraErr

def compute_extra_gk_color_error(gk):
    teffPoly = np.array([5.838899127633915245e-06,-4.579640759410575821e-04,
1.591988911769273360e-02,-3.229622768514631148e-01,4.234782988549875782e+00,
-3.752421323678526477e+01,2.279521336429464498e+02,-9.419602441779162518e+02,
2.570487048729761227e+03,-4.396474893847861495e+03,4.553858427460818348e+03,
-4.123317864249115701e+03,9.028586421378711748e+03])

    teffPolyDeriv = np.array([7.006678953160697955e-05,-5.037604835351633566e-03,
1.591988911769273429e-01,-2.906660491663167978e+00,3.387826390839900625e+01,
-2.626694926574968463e+02,1.367712801857678642e+03,-4.709801220889581600e+03,
1.028194819491904491e+04,-1.318942468154358357e+04,9.107716854921636696e+03,
-4.123317864249115701e+03])

    gkExtraColorErr = abs(0.02*np.polyval(teffPoly,gk)/np.polyval(teffPolyDeriv,gk))

    return gkExtraColorErr

######################################### misc stuff

# calculate parallax for each model
def redden(redmap, mabs, gl, gb, dust):
    logd = (redmap-mabs+5.)/5.
    newd = logd

    for i in range(0,1):
        cur = 10**newd
        ebv = dust(gl,gb,cur/1000.)
        av = ebv*3.1
        aj = av*1.2348743
        newd = (redmap-mabs-aj+5.)/5.

    s_newd = np.sqrt( (0.2*0.01)**2 + (0.2*0.03)**2 + (0.2*0.02)**2 )
    plx=1./(10**newd)
    s_plx=10**(-newd)*np.log(10)*s_newd
    pdb.set_trace()

    return 1./(10**newd)

def readinput(input):
    input = ascii.read('input.txt')
    ra = input['col1'][0]
    dec = input['col2'][0]
    bmag = input['col1'][1]
    bmage = input['col2'][1]
    vmag = input['col1'][2]
    vmage = input['col2'][2]
    gmag = input['col1'][3]
    gmage = input['col2'][3]
    rmag = input['col1'][4]
    rmage = input['col2'][4]
    imag = input['col1'][5]
    image = input['col2'][5]
    zmag = input['col1'][6]
    zmage = input['col2'][6]
    jmag = input['col1'][7]
    jmage = input['col2'][7]
    hmag = input['col1'][8]
    hmage = input['col2'][8]
    kmag = input['col1'][9]
    kmage = input['col2'][9]
    plx = input['col1'][10]
    plxe = input['col2'][10]
    teff = input['col1'][11]
    teffe = input['col2'][11]
    logg = input['col1'][12]
    logge = input['col2'][12]
    feh = input['col1'][13]
    fehe = input['col2'][13]
    out = (
        ra, dec, bmag, bmage, vmag, vmage, gmag, gmage, rmag, rmage,
        imag, image, zmag, zmage, jmag, jmage, hmag, hmage, kmag, kmage,
        plx, plxe, teff, teffe, logg, logge, feh, fehe
    )

    return out
