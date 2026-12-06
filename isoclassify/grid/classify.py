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
from ..bands import BANDS, ROMAN_BANDS, COLORS, ext_key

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
        useav (float):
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

    # grids with an [alpha/Fe] dimension get the [alpha/Fe] prior and weights
    has_alpha = ('alpha' in model)
    if (input.alpha > -99.0) and not has_alpha:
        raise ValueError('input [alpha/Fe] given, but the model grid has no [alpha/Fe] dimension')

    # calculate colors + errors: {(band1, band2): (color, error, available)}
    colors = {}
    for b1, b2 in COLORS:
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

    # magnitudes needed after reddening: bands with input photometry, the distance band, and the
    # bands shown in the HRD plot. Only these are reddened and carried along (saves memory).
    need_bands = [b for b in model_bands(model)
                  if (getattr(input, b) > -99.0) or (b == band) or (plot and (b in HRD_BANDS))]

    def phot_select(mod, um):
        """Indices in um of the models in mod that pass the reddening-dependent cuts: absolute
        magnitude (if a parallax is given) and colours (only if no Teff constraint is given)."""
        if (mabs > -99.0):
            ut = np.where(
                (mod[band] > mabs - sig*mabse)
                & (mod[band] < mabs + sig*mabse)
            )
            ut = ut[0]
            um = np.intersect1d(um, ut)

        if (input.teff == -99.0):
            for (b1, b2), (col, cole, available) in colors.items():
                if available:
                    ut = np.where(
                        (mod[b1] - mod[b2] > col - sig*cole)
                        & (mod[b1] - mod[b2] < col + sig*cole)
                    )
                    ut = ut[0]
                    um = np.intersect1d(um, ut)
        return um

    # pre-select model grid; first only using reddening-independent quantities
    um = np.arange(0,len(model['teff']),1)

    if (input.teff > -99.0):
        ut=np.where((model['teff'] > input.teff-sig*input.teffe) & \
        (model['teff'] < input.teff+sig*input.teffe))[0]
        um=np.intersect1d(um,ut)
        print('teff',len(um))

    if (input.lum > -99.0):
        ut=np.where((model['lum'] > input.lum-sig*input.lume) & \
        (model['lum'] < input.lum+sig*input.lume))[0]
        um=np.intersect1d(um,ut)
        print('lum',len(um))

    if (input.dnu > 0.0):
        model_dnu = dnusun*model['fdnu']*np.sqrt(10**model['rho'])
        ut = np.where(
            (model_dnu > input.dnu - sig*input.dnue)
            & (model_dnu < input.dnu + sig*input.dnue)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)
        print('dnu', len(um))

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

    if (input.logg > -99.0):
        ut = np.where(
            (model['logg'] > input.logg - sig*input.logge)
            & (model['logg'] < input.logg + sig*input.logge)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)

    if (input.feh > -99.0):
        ut = np.where(
            (model['feh'] > input.feh - sig*input.fehe)
            & (model['feh'] < input.feh + sig*input.fehe)
        )
        ut = ut[0]
        um = np.intersect1d(um, ut)
        print('feh', len(um))

    print('number of models used within non-phot obsconstraints:', len(um))

    # bail if there are not enough good models
    if (len(um) < 10):
        return result

    # add reddening
    if (redmap > -99.0):

        # if no reddening map is provided, add Av as a new variable
        # and fit for it
        if (isinstance(dustmodel,pd.DataFrame) == False):
            avs = np.arange(-0.3,1.0,0.01)

            # user-specified reddening
            #if (useav > -99.0):
            #    avs = np.zeros(1) + useav
            mod = reddening(model, um, avs, extfactors, need_bands, phot_select)

        # otherwise, just redden each model according to the provided map
        else:
            mod = reddening_map(
                model, model_mabs, redmap, dustmodel, um, input, extfactors, band,
                need_bands
            )

        # photometry to use for distance
        mod_mabs = mod[band]

        um = np.arange(0,len(mod['teff']),1)

        mod['dis'] = 10**((redmap - mod_mabs + 5.0)/5.0)
        print('number of models incl reddening (after phot constraints if Av is fitted):',len(um))
    else:
        mod = model

    # next, another model down-select based on reddening-dependent quantities
    # only do this if no spec constraints are available
    um = phot_select(mod, um)

    print('number of models after phot constraints:',len(um))
    print('----')

    # bail if there are not enough good models
    if (len(um) < 10):
        return result

    def gaussian(x, mu, sig):
        return np.exp(-(x-mu)**2./(2.*sig**2.))


    # likelihoods
    lh_col = np.ones(len(um))
    for (b1, b2), (col, cole, available) in colors.items():
        if available:
            lh_col = lh_col * gaussian(col, mod[b1][um]-mod[b2][um], cole)

    if (input.teff > -99):
        lh_teff = gaussian(input.teff, mod['teff'][um], input.teffe)
    else:
        lh_teff = np.ones(len(um))

    if (input.lum > -99):
        lh_lum = gaussian(input.lum, mod['lum'][um], input.lume)
    else:
        lh_lum = np.ones(len(um))

    if (input.logg > -99.0):
        lh_logg = gaussian(input.logg, mod['logg'][um], input.logge)
    else:
        lh_logg = np.ones(len(um))

    if (input.feh > -99.0):
        lh_feh = gaussian(input.feh, mod['feh'][um], input.fehe)

    else:
        lh_feh = np.ones(len(um))

    if (input.plx > -99.0):
        # Compute most likely value of absolute magnitude:
        mabsIndex = np.argmax(np.exp( (-1./(2.*input.plxe**2))*(input.plx-1./mod['dis'][um])**2))

        # Only use downselected models based on input parameters:
        downSelMagArr = mod_mabs[um]

        # Compute the likelihood of the maximum magnitude given computed errors:
        lh_mabs = gaussian(downSelMagArr[mabsIndex],mod_mabs[um],mabse)
    else:
        lh_mabs = np.ones(len(um))

    if (input.dnu > 0.):
        mod_dnu = dnusun*mod['fdnu']*np.sqrt(10**mod['rho'])
        lh_dnu = np.exp( -(input.dnu-mod_dnu[um])**2.0 / (2.0*input.dnue**2.0))
    else:
        lh_dnu = np.ones(len(um))

    if (input.numax > 0.):
        mod_numax = (numaxsun
                     * (10**mod['logg']/gsun)
                     * (mod['teff']/teffsun)**(-0.5))

        lh_numax = gaussian(input.numax,mod_numax[um],input.numaxe)
    else:
        lh_numax = np.ones(len(um))

    tlh = (lh_col*
        lh_teff*lh_logg*lh_feh*lh_mabs*lh_dnu*lh_numax*lh_lum)


    # metallicity prior (only if no FeH input is given)
    if (input.feh > -99.0):
        fprior = np.ones(len(um))
    else:
        fprior = fehprior(mod['feh'][um])

    # distance prior
    if (input.plx > -99.0):
        lscale = 1350.
        dprior = ((mod['dis'][um]**2/(2.0*lscale**3.))
                  *np.exp(-mod['dis'][um]/lscale))
    else:
        dprior = np.ones(len(um))

    # isochrone prior (weights)
    tprior = mod['dage'][um]*mod['dmass'][um]*mod['dfeh'][um]
    if has_alpha:
        tprior = tprior*mod['dalpha'][um]

    # [alpha/Fe] prior: Gaussian, from the input if given, otherwise ALPHA_PRIOR
    if has_alpha:
        if (input.alpha > -99.0):
            alpha_mu, alpha_sig = input.alpha, input.alphae
        else:
            alpha_mu, alpha_sig = ALPHA_PRIOR
        print('[alpha/Fe] prior: {} +/- {}'.format(alpha_mu, alpha_sig))
        aprior = gaussian(alpha_mu, mod['alpha'][um], alpha_sig)
    else:
        aprior = np.ones(len(um))

    # posterior
    prob = fprior*dprior*tprior*tlh*aprior
    prob = prob/np.sum(prob)

    # [alpha/Fe] posterior: the grid has few discrete [alpha/Fe] values, so summarise it by the
    # probability-weighted mean and standard deviation rather than with getpdf
    if has_alpha:
        alpha_mod = mod['alpha'][um]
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

        if (redmap > -99.0):
            names = [
                'teff', 'logg', 'feh', 'rad', 'mass', 'rho', 'lum', 'age',
                'avs'
            ]
            steps = [0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01]
            fixes=[0, 1, 1, 0, 0, 1, 1, 0, 1]

        if ((input.plx == -99.0) & (redmap > -99)):
            names=[
                'teff', 'logg', 'feh', 'rad', 'mass', 'rho', 'lum', 'age',
                'avs', 'dis'
            ]
            steps=[0.001, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01]
            fixes=[0, 1, 1, 0, 0, 1, 1, 0, 1, 0]

        #if ((input.plx == -99.0) & (map > -99) & (useav > -99.0)):
        #    names=['teff','logg','feh','rad','mass','rho','lum','age','dis']
        #    steps=[0.001,0.01,0.01,0.01,0.01,0.01,0.01,0.01,0.01]
        #    fixes=[0,1,1,0,0,1,1,0,0]

    else:
        #names=['teff','logg','feh','rad','mass','rho','lum','age']
        #steps=[0.001,0.01,0.01,0.01,0.01,0.01,0.01,0.01]
        #fixes=[0,1,1,0,0,1,1,0,1]
        #if (input.plx == -99.0):

        avstep=((np.max(mod['avs'][um])-np.min(mod['avs'][um]))/10.)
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
            lum=np.log10((mod['rad'][um]**2. * (mod['teff'][um]/5772.)**4.))
            x, y, res, err1, err2 = getpdf(
                lum, prob, name=names[j], step=steps[j], fixed=fixes[j],
                dustmodel=dustmodel)
        else:
            if (len(np.unique(mod[names[j]][um])) > 1):
                x, y, res, err1, err2 = getpdf(
                    mod[names[j]][um], prob, name=names[j], step=steps[j],
                    fixed=fixes[j],dustmodel=dustmodel
                )
            elif ((len(np.unique(mod[names[j]][um])) == 1) and (names[j] == 'avs')):
                res = mod[names[j]][um[0]]
                err1 = 0.0
                err2 = 0.0
                x = res
                y = 1.0
            else:
                res = 0.0
                err1 = 0.0
                err2 = 0.0

        print(names[j], res, err1, err2)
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
        feh_un=np.unique(mod['feh_init'][um])
        age_un=np.unique(mod['age'][um])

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
        umass = np.where(model['mass'] < np.max(mod['mass'][um]))[0] # Must be less than max primary mass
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
                    ux2=np.where((mod['feh_init'][um] == feh_un[r]) & (mod['age'][um] == age_un[k]))[0]
                    sr=np.argsort(modelMin[band][ux])
                    if ((len(ux) == 0) | (len(ux2) == 0)):
                        continue
                    mod_sec[0,s,ux2]=np.interp(mod[band][um[ux2]]+mds[s],modelMin[band][ux[sr]],modelMin['teff'][ux[sr]])
                    mod_sec[1,s,ux2]=np.interp(mod[band][um[ux2]]+mds[s],modelMin[band][ux[sr]],modelMin['logg'][ux[sr]])
                    mod_sec[2,s,ux2]=np.interp(mod[band][um[ux2]]+mds[s],modelMin[band][ux[sr]],modelMin['rad'][ux[sr]])
                    mod_sec[3,s,ux2]=np.interp(mod[band][um[ux2]]+mds[s],modelMin[band][ux[sr]],modelMin['mass'][ux[sr]])
                    mod_sec[4,s,ux2]=np.interp(mod[band][um[ux2]]+mds[s],modelMin[band][ux[sr]],modelMin['rho'][ux[sr]])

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
        plothrd(model,mod,um,input,mabs,mabse,ix,iy)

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

# add extinction as a model parameter
def reddening(model, um, avs, extfactors, bands, select):
    """Redden the pre-selected models (indices um) by each Av in avs. To save memory, the
    reddening-dependent cuts (select, see phot_select in classify) are applied separately for each
    Av and only the models that pass are kept. The rows are in the same order (Av, then model
    index) as when reddening all models first and cutting afterwards, so the results are the same.
    Only the magnitudes in bands are reddened and carried along."""

    optional = model_optional(model)
    keys = COPIED_KEYS + optional
    model2 = dict((k, model[k][um]) for k in keys + bands)
    av = extfactors['av']

    # models (indices into model2) that pass the cuts at each Av
    keep = []
    for i in range(0,len(avs)):
        # NB: in reality, the model mags should also be Av-dependent;
        # hopefully a small effect!
        red = dict((cmag, model2[cmag] + avs[i]*extfactors[ext_key(cmag)]/av) for cmag in bands)
        keep.append(select(red, np.arange(0,len(um),1)))

    nmodels = sum(len(sel) for sel in keep)
    print('number of models incl reddening (before phot constraints):',len(um)*len(avs))

    dtype = [(key, float) for key in REDDENING_KEYS + optional + bands]
    model3 = np.zeros(nmodels,dtype=dtype)

    start = 0
    for i, sel in enumerate(keep):
        ix = np.arange(start,start+len(sel),1)
        for cmag in bands:
            model3[cmag][ix] = model2[cmag][sel] + avs[i]*extfactors[ext_key(cmag)]/av
        for key in keys:
            model3[key][ix] = model2[key][sel]
        model3['avs'][ix] = avs[i]
        start = start + len(sel)

    return model3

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
