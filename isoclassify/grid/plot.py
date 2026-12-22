import numpy as np
import matplotlib.pyplot as plt

from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgb
from scipy.ndimage import gaussian_filter
from .priors import *
from ..bands import BANDS, BAND_WAVELENGTHS, PHOT_SYSTEMS, ext_key
import fnmatch
import pdb

def plotinit():
    fig1 = plt.figure('posteriors',figsize=(8,12))
    fig2 = plt.figure('hrd',figsize=(12,12))
    plt.figure('posteriors')

def plotposterior(x,y,res,err1,err2,names,j,ix,iy):
    plt.rcParams['font.size']=8
    #fig = plt.figure(figsize=(8,12))
    plt.subplot(len(names),2,ix)
    plt.plot(x,np.cumsum(y))
    plt.plot([res,res],[0,1],'r')
    plt.plot([res+err1,res+err1],[0,1],'--r')
    plt.plot([res-err2,res-err2],[0,1],'--r')
    plt.ylim([0,1])
    plt.title(names[j])
    if fnmatch.fnmatch(names[j],'*rho*'):
        plt.xscale('log')
    if fnmatch.fnmatch(names[j],'*lum*'):
        plt.xscale('log')


    plt.subplot(len(names),2,iy)
    plt.plot(x,y)
    plt.plot([res,res],[0,1],'r')
    plt.plot([res+err1,res+err1],[0,1],'--r')
    plt.plot([res-err2,res-err2],[0,1],'--r')
    plt.ylim([0,np.max(y)+np.max(y)*0.1])
    plt.title(names[j])
    if fnmatch.fnmatch(names[j],'*rho*'):
        plt.xscale('log')
    if fnmatch.fnmatch(names[j],'*lum*'):
        plt.xscale('log')

    if fnmatch.fnmatch(names[j],'*feh*'):
        xt=np.arange(-2.,1.,0.01)
        yt=fehprior(xt)
        plt.plot(xt,yt*np.max(y)/np.max(yt),'--g')

def plotposterior_sec(x,y,res,err1,err2,names,j,ix,iy):
    fig3 = plt.figure('secondary',figsize=(8,12))
    plt.figure('secondary')
    plt.subplot(len(names),2,ix)
    plt.plot(x,np.cumsum(y))
    plt.plot([res,res],[0,1],'r')
    plt.plot([res+err1,res+err1],[0,1],'--r')
    plt.plot([res-err2,res-err2],[0,1],'--r')
    plt.ylim([0,1])
    plt.title(names[j])
    if fnmatch.fnmatch(names[j],'*rho*'):
        plt.xscale('log')
    if fnmatch.fnmatch(names[j],'*lum*'):
        plt.xscale('log')


    plt.subplot(len(names),2,iy)
    plt.plot(x,y)
    plt.plot([res,res],[0,1],'r')
    plt.plot([res+err1,res+err1],[0,1],'--r')
    plt.plot([res-err2,res-err2],[0,1],'--r')
    plt.ylim([0,np.max(y)+np.max(y)*0.1])
    plt.title(names[j])
    if fnmatch.fnmatch(names[j],'*rho*'):
        plt.xscale('log')
    if fnmatch.fnmatch(names[j],'*lum*'):
        plt.xscale('log')

    if fnmatch.fnmatch(names[j],'*feh*'):
        xt=np.arange(-2.,1.,0.01)
        yt=fehprior(xt)
        plt.plot(xt,yt*np.max(y)/np.max(yt),'--g')

# ------------------------------------------------------------------------------------------------
# HRD plot: the models that match the observational constraints, shown as the posterior (filled
# contours enclosing 68% and 95% of the probability) over the model grid (density image of all
# models, unreddened, with dwarfs in blue and giants in red as in the original plot). Panels: HR diagram (Teff-L), Teff-logg (Teff-numax if numax is given),
# a colour-magnitude diagram in the distance band, and colour-colour diagrams built from the
# input photometry only.

MAX_CC_PANELS = 6        # maximum number of colour-colour panels
MIN_WAVE_RATIO = 1.05    # bands closer in wavelength than this are not combined into a colour
GRID_BINS = 150          # bins per axis of the model-grid image
LOGG_GIANT = 3.5         # models with log g below this are shown as giants, the others as dwarfs
DWARF_COLOR = '#2166ac'  # model-grid colours; overlapping dwarfs and giants are mixed
GIANT_COLOR = '#d6604d'
GRID_SHADE = (0.12, 0.6) # opacity of the grid colours for the least and most populated cells
POST_BINS = 60           # bins per axis of the posterior histogram (before smoothing)
POST_SMOOTH = 0.8        # Gaussian smoothing of the posterior histogram (bins)
POST_FRACS = (0.95, 0.68)
ARROW_AVS = (0.1, 0.2, 0.5, 1.0, 2.0, 5.0)   # A_V of the reddening vector, the largest that fits
ARROW_MAX_FRAC = 0.3     # maximum length of the reddening vector (fraction of the panel)
VIEW_ZOOM = 3.0          # panel range: VIEW_ZOOM x the posterior (and data) range, but at least
VIEW_MIN_FRAC = 0.2      # VIEW_MIN_FRAC of the range of the model grid, for context
VIEW_MIN_FRAC_NOPOST = 0.5  # the same, for plots without a posterior (show where the grid is)
POST_COLORS = ('#969696', '#252525')
OBS_COLOR = '#1a9850'

NUMAXSUN, GSUN, TEFFSUN = 3090.0, 27420.010, 5772.0

def weighted_range(x, w, lo, hi, nbin=4096):
    """Range between the weighted quantiles lo and hi of x (weights w), from a fine histogram
    (no sort, so it is fast for many models)."""
    x0, x1 = np.min(x), np.max(x)
    if not (x1 > x0):
        return x0, x1
    h = np.zeros(nbin)
    for i0 in range(0, len(x), HIST_CHUNK):
        ix = np.minimum(((x[i0:i0 + HIST_CHUNK] - x0) * (nbin / (x1 - x0))).astype(np.intp), nbin - 1)
        h += np.bincount(ix, weights=w[i0:i0 + HIST_CHUNK], minlength=nbin)
    cdf = np.cumsum(h)
    cdf /= cdf[-1]
    edges = np.linspace(x0, x1, nbin + 1)
    return edges[np.searchsorted(cdf, lo)], edges[min(np.searchsorted(cdf, hi) + 1, nbin)]

def padded(r, frac):
    """Range r widened by frac of its width on each side (and given a minimum width)."""
    c = 0.5 * (r[0] + r[1])
    w = max(r[1] - r[0], 1e-3 * max(1.0, abs(c)))
    return (c - w * (0.5 + frac), c + w * (0.5 + frac))

def view_range(full, roi, min_frac=VIEW_MIN_FRAC):
    """Panel range around roi (posterior and data), VIEW_ZOOM times its width but at least
    min_frac of the grid range full, kept inside full where possible."""
    wf = full[1] - full[0]
    w = min(max(VIEW_ZOOM * (roi[1] - roi[0]), min_frac * wf), wf)
    c = 0.5 * (roi[0] + roi[1])
    lo, hi = c - 0.5 * w, c + 0.5 * w
    if lo < full[0]:
        lo, hi = full[0], full[0] + w
    if hi > full[1]:
        lo, hi = full[1] - w, full[1]
    return min(lo, roi[0]), max(hi, roi[1])

HIST_CHUNK = 2**22       # models per chunk in hist2d (bounds the temporary arrays)

def hist2d(x, y, xr, yr, nx, ny, w=None):
    """2D histogram of (x, y) in the box xr x yr with nx x ny bins (optional weights w), computed
    in chunks of HIST_CHUNK models to limit memory use."""
    h = np.zeros(nx * ny)
    for i0 in range(0, len(x), HIST_CHUNK):
        xs, ys = x[i0:i0 + HIST_CHUNK], y[i0:i0 + HIST_CHUNK]
        ok = (xs >= xr[0]) & (xs <= xr[1]) & (ys >= yr[0]) & (ys <= yr[1])
        ix = np.minimum(((xs[ok] - xr[0]) * (nx / (xr[1] - xr[0]))).astype(np.intp), nx - 1)
        iy = np.minimum(((ys[ok] - yr[0]) * (ny / (yr[1] - yr[0]))).astype(np.intp), ny - 1)
        h += np.bincount(ix * ny + iy, weights=None if w is None else w[i0:i0 + HIST_CHUNK][ok],
                         minlength=nx * ny)
    return h.reshape(nx, ny)

def credible_levels(h, fracs):
    """Histogram values above which the cells enclose the fractions fracs of the total."""
    s = np.sort(h.ravel())[::-1]
    c = np.cumsum(s)
    c /= c[-1]
    return [s[min(np.searchsorted(c, f), len(s) - 1)] for f in fracs]

def hrd_panels(model, input, mabs, mabse, band, extfactors):
    """Panel definitions: dicts with x and y (functions of get, where get(key) returns an array of
    a model quantity), axis labels, inverted axes, the observed values ('obs': x, xerr, y, yerr,
    None if not observed) and the A_V = 1 reddening vector ('arrow', None if not applicable)."""
    def ared(b):
        """A_b / A_V, or None if the extinction coefficients are not available."""
        try:
            return extfactors[ext_key(b)] / extfactors['av']
        except (KeyError, TypeError, IndexError):
            return None

    def obs(key):
        v, e = getattr(input, key), getattr(input, key + 'e')
        return (v, e) if v > -99 else (None, None)

    def obs_color(b1, b2):
        (m1, e1), (m2, e2) = obs(b1), obs(b2)
        if (m1 is None) or (m2 is None):
            return None, None
        return m1 - m2, np.sqrt(e1**2 + e2**2)

    def vec(*pairs):
        """Reddening vector for A_V = 1: each component is A_b1 - A_b2 (b2 None: A_b1)."""
        out = []
        for b1, b2 in pairs:
            a1, a2 = ared(b1), (0.0 if b2 is None else ared(b2))
            if (a1 is None) or (a2 is None):
                return None
            out.append(a1 - a2)
        return out

    panels = []

    # HR diagram
    teff, teffe = obs('teff')
    lum, lume = obs('lum')
    panels.append(dict(
        x=lambda get: get('teff'), y=lambda get: np.log10(get('lum')),
        xlabel='Teff (K)', ylabel='log L (Lsun)', xinv=True, yinv=False,
        obs=(teff, teffe,
             None if lum is None else np.log10(lum),
             None if lum is None else lume / (lum * np.log(10))),
        arrow=None))

    # Teff-logg, or Teff-numax if numax is given
    if input.numax > 0:
        numax, numaxe = input.numax, input.numaxe
        panels.append(dict(
            x=lambda get: get('teff'),
            y=lambda get: np.log10(NUMAXSUN * (10**get('logg') / GSUN) * (get('teff') / TEFFSUN)**(-0.5)),
            xlabel='Teff (K)', ylabel='log numax (muHz)', xinv=True, yinv=False,
            obs=(teff, teffe, np.log10(numax), numaxe / (numax * np.log(10))), arrow=None))
    else:
        logg, logge = obs('logg')
        panels.append(dict(
            x=lambda get: get('teff'), y=lambda get: get('logg'),
            xlabel='Teff (K)', ylabel='log g (cgs)', xinv=True, yinv=True,
            obs=(teff, teffe, logg, logge), arrow=None))

    # observed bands in wavelength order, without bands too close in wavelength to the previous one
    observed = sorted([b for b in BANDS if (getattr(input, b) > -99) and (b in model)],
                      key=lambda b: BAND_WAVELENGTHS[b])
    bands = []
    for b in observed:
        if (not bands) or (BAND_WAVELENGTHS[b] / BAND_WAVELENGTHS[bands[-1]] >= MIN_WAVE_RATIO):
            bands.append(b)

    # colour-magnitude diagram: widest colour vs absolute magnitude in the distance band
    if isinstance(band, str) and (band in model) and (len(bands) >= 2):
        b1, b2 = bands[0], bands[-1]
        col, cole = obs_color(b1, b2)
        panels.append(dict(
            x=lambda get, b1=b1, b2=b2: get(b1) - get(b2), y=lambda get: get(band),
            xlabel=f'{name(b1)} - {name(b2)}', ylabel=f'M({name(band)})', xinv=False, yinv=True,
            obs=(col, cole, mabs if mabs > -99 else None, mabse if mabs > -99 else None),
            arrow=vec((b1, b2), (band, None))))

    # colour-colour diagrams (b1 - b2 vs b2 - b3) from consecutive observed bands of the same
    # photometric system; if no system has three observed bands, from consecutive observed bands
    # in wavelength order
    for b1, b2, b3 in cc_triples(observed, bands):
        c12, e12 = obs_color(b1, b2)
        c23, e23 = obs_color(b2, b3)
        panels.append(dict(
            x=lambda get, b1=b1, b2=b2: get(b1) - get(b2),
            y=lambda get, b2=b2, b3=b3: get(b2) - get(b3),
            xlabel=f'{name(b1)} - {name(b2)}', ylabel=f'{name(b2)} - {name(b3)}',
            xinv=False, yinv=False, obs=(c12, e12, c23, e23),
            arrow=vec((b1, b2), (b2, b3))))

    return panels

def cc_triples(observed, bands):
    """Band triples (b1, b2, b3) for the colour-colour panels: consecutive observed bands within
    each photometric system, at most MAX_CC_PANELS in total, shared between the systems as evenly
    as possible (evenly spaced within a system). Falls back to consecutive bands of the
    wavelength-ordered list bands if no system has three observed bands."""
    per_system = []
    for system in PHOT_SYSTEMS.values():
        sb = [b for b in system if b in observed]
        if len(sb) >= 3:
            per_system.append([tuple(sb[i:i + 3]) for i in range(len(sb) - 2)])
    if not per_system:
        per_system = [[tuple(bands[i:i + 3]) for i in range(len(bands) - 2)]]
    quota = [0] * len(per_system)
    while sum(quota) < MAX_CC_PANELS:
        grew = False
        for k, t in enumerate(per_system):
            if (quota[k] < len(t)) and (sum(quota) < MAX_CC_PANELS):
                quota[k] += 1
                grew = True
        if not grew:
            break
    triples = []
    for t, q in zip(per_system, quota):
        if q > 0:
            pick = np.unique(np.round(np.linspace(0, len(t) - 1, q)).astype(int))
            triples += [t[i] for i in pick]
    return triples

def name(b):
    """Short band label, e.g. 'kmag' -> 'K', 'f146mag' -> 'F146'."""
    labels = {'bmag': 'B', 'vmag': 'V', 'btmag': 'BT', 'vtmag': 'VT', 'gmag': 'g', 'rmag': 'r',
              'imag': 'i', 'zmag': 'z', 'jmag': 'J', 'hmag': 'H', 'kmag': 'Ks', 'gamag': 'G',
              'bpmag': 'BP', 'rpmag': 'RP'}
    return labels.get(b, b[:-3].upper())

def grid_image(n, ngiant):
    """RGBA image (ny, nx, 4) of the model grid from the number of models n and of giants ngiant
    per cell (nx, ny): the colour goes from DWARF_COLOR to GIANT_COLOR with the fraction of giants,
    its opacity (blended with white) increases with log n; empty cells are transparent."""
    t = np.log10(np.maximum(n, 1.0)) / np.log10(max(n.max(), 2.0))
    shade = GRID_SHADE[0] + (GRID_SHADE[1] - GRID_SHADE[0]) * t
    frac = ngiant / np.maximum(n, 1.0)
    base = ((1.0 - frac)[..., None] * np.array(to_rgb(DWARF_COLOR)) +
            frac[..., None] * np.array(to_rgb(GIANT_COLOR)))
    rgba = np.empty(n.shape + (4,))
    rgba[..., :3] = 1.0 - shade[..., None] * (1.0 - base)
    rgba[..., 3] = (n > 0)
    return np.transpose(rgba, (1, 0, 2))

def plot_panel(ax, p, model, giant, sel, prob):
    """Draw one HRD panel: model grid (giant: boolean array, True for giants), posterior contours,
    observed values, reddening vector. prob=None: no posterior (too few models match the
    constraints); the models given by sel (if not None) are then shown as points."""
    gx, gy = p['x'](model.__getitem__), p['y'](model.__getitem__)
    ox, oxe, oy, oye = p['obs']

    # posterior box (99.9% in each coordinate), or the box of the models shown as points
    if prob is not None:
        px, py = p['x'](sel), p['y'](sel)
        pxr = padded(weighted_range(px, prob, 0.0005, 0.9995), 0.15)
        pyr = padded(weighted_range(py, prob, 0.0005, 0.9995), 0.15)
    elif sel is not None:
        px, py = p['x'](sel), p['y'](sel)
        pxr = padded((np.min(px), np.max(px)), 0.15)
        pyr = padded((np.min(py), np.max(py)), 0.15)
    else:
        px = py = pxr = pyr = None

    # panel range: bulk of the grid, posterior (or matching models), data; the whole bulk of the
    # grid if there is neither
    ranges = []
    for g, pr, o, oe in ((gx, pxr, ox, oxe), (gy, pyr, oy, oye)):
        roi = None if pr is None else list(pr)
        if o is not None:
            roi = [o - 2 * oe, o + 2 * oe] if roi is None else \
                  [min(roi[0], o - 2 * oe), max(roi[1], o + 2 * oe)]
        full = np.percentile(g[::10], [0.5, 99.5])
        min_frac = VIEW_MIN_FRAC if prob is not None else VIEW_MIN_FRAC_NOPOST
        ranges.append(padded(full if roi is None else view_range(full, roi, min_frac), 0.03))
    xr, yr = ranges

    # model grid: number of models and of giants per cell
    hg = hist2d(gx, gy, xr, yr, GRID_BINS, GRID_BINS)
    hgiant = hist2d(gx, gy, xr, yr, GRID_BINS, GRID_BINS, giant)
    del gx, gy
    ax.imshow(grid_image(hg, hgiant), origin='lower', extent=[xr[0], xr[1], yr[0], yr[1]],
              aspect='auto', interpolation='nearest', zorder=0)

    if prob is not None:
        # posterior: smoothed weighted histogram, filled contours at the 95% and 68% levels
        hp = hist2d(px, py, pxr, pyr, POST_BINS, POST_BINS, prob)
        del px, py
        hp = gaussian_filter(hp, POST_SMOOTH)
        levels = credible_levels(hp, POST_FRACS) + [hp.max()]
        xc = pxr[0] + (np.arange(POST_BINS) + 0.5) * (pxr[1] - pxr[0]) / POST_BINS
        yc = pyr[0] + (np.arange(POST_BINS) + 0.5) * (pyr[1] - pyr[0]) / POST_BINS
        if (levels[0] < levels[1] < levels[2]):
            ax.contourf(xc, yc, hp.T, levels=levels, colors=POST_COLORS, zorder=2)
            ax.contour(xc, yc, hp.T, levels=levels[:2], colors=POST_COLORS[1], linewidths=0.8,
                       zorder=2)
        else:
            # posterior too concentrated for contours: mark the most probable cell
            i, j = np.unravel_index(np.argmax(hp), hp.shape)
            ax.plot(xc[i], yc[j], 's', color=POST_COLORS[1], ms=5, zorder=2)
    elif px is not None:
        # no posterior: the few models that pass the constraints
        ax.plot(px, py, 'x', color=POST_COLORS[1], ms=4, mew=1, zorder=2)

    # observed values: point with error bars, or a band if only one coordinate is observed
    if (ox is not None) and (oy is not None):
        ax.errorbar([ox], [oy], xerr=[oxe], yerr=[oye], fmt='o', color=OBS_COLOR, ms=3,
                    elinewidth=1.2, capsize=0, zorder=4)
    elif ox is not None:
        ax.axvspan(ox - oxe, ox + oxe, color=OBS_COLOR, alpha=0.2, lw=0, zorder=1)
    elif oy is not None:
        ax.axhspan(oy - oye, oy + oye, color=OBS_COLOR, alpha=0.2, lw=0, zorder=1)

    ax.set_xlim(xr[::-1] if p['xinv'] else xr)
    ax.set_ylim(yr[::-1] if p['yinv'] else yr)
    ax.set_xlabel(p['xlabel'])
    ax.set_ylabel(p['ylabel'])
    ax.locator_params(axis='x', nbins=6)
    ax.minorticks_on()

    # reddening vector, starting near the corner it points away from; its A_V is chosen from
    # ARROW_AVS so that the arrow is at most ARROW_MAX_FRAC of the panel size
    if p['arrow'] is not None:
        dx, dy = p['arrow']
        # arrow for A_V = 1 in axes fractions
        d = np.array([dx / (xr[1] - xr[0]) * (-1 if p['xinv'] else 1),
                      dy / (yr[1] - yr[0]) * (-1 if p['yinv'] else 1)])
        size = np.hypot(*d)
        if size > 0:
            fits = [a for a in ARROW_AVS if a * size <= ARROW_MAX_FRAC]
            av = fits[-1] if fits else ARROW_AVS[0]
            start_ax = (0.1 if d[0] >= 0 else 0.9, 0.1 if d[1] >= 0 else 0.9)
            start = ax.transData.inverted().transform(ax.transAxes.transform(start_ax))
            ax.annotate('', xy=(start[0] + av * dx, start[1] + av * dy), xytext=start,
                        arrowprops=dict(arrowstyle='->', color='k', lw=1), zorder=5)
            ax.annotate('A$_V$={:g}'.format(av), xy=start, xytext=(0, 4 if d[1] < 0 else -10),
                        textcoords='offset points', ha='center', fontsize=7)

def plothrd(model, sel, prob, input, mabs, mabse, band, extfactors, note=None):
    """HRD plot (figure 'hrd'). model: model grid (dict); sel(key): quantity key of the models
    used for the posterior, with probabilities prob. prob=None: no posterior, because too few
    models match the constraints; the plot then shows the grid and the observed values (and the
    models given by sel as points, unless sel is None), to show where the data fall relative to
    the grid. note: text shown above the panels (e.g. why there is no posterior)."""
    panels = hrd_panels(model, input, mabs, mabse, band, extfactors)
    ncols = min(3, len(panels))
    nrows = int(np.ceil(len(panels) / ncols))
    fig = plt.figure('hrd')
    fig.clf()
    fig.set_size_inches(4.2 * ncols, 3.8 * nrows)
    giant = (model['logg'] < LOGG_GIANT)
    light = lambda c: tuple(1.0 - GRID_SHADE[1] * (1.0 - np.array(to_rgb(c))))
    for k, p in enumerate(panels):
        ax = fig.add_subplot(nrows, ncols, k + 1)
        plot_panel(ax, p, model, giant, sel, prob)
        if k == 0:
            handles = [Patch(color=light(DWARF_COLOR),
                             label='grid dwarfs (log g$\\geq${:g}, A$_V$=0)'.format(LOGG_GIANT)),
                       Patch(color=light(GIANT_COLOR),
                             label='grid giants (log g<{:g}, A$_V$=0)'.format(LOGG_GIANT)),
                       Line2D([], [], color=OBS_COLOR, marker='o', ms=3, label='observed')]
            if prob is not None:
                handles[2:2] = [Patch(color=POST_COLORS[1], label='posterior 68%'),
                                Patch(color=POST_COLORS[0], label='posterior 95%')]
            elif sel is not None:
                handles[2:2] = [Line2D([], [], color=POST_COLORS[1], marker='x', ms=4, mew=1,
                                       ls='none', label='models passing the cuts')]
            ax.legend(handles=handles, fontsize=7, loc='best', framealpha=0.8)
    if note:
        fig.suptitle(note, fontsize=10, color='firebrick')
