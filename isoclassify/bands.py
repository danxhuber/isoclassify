"""Photometric bands known to isoclassify.

Single place that maps each band (input column name = model-grid key) to its extinction-coefficient key (see
extinction.py) and its bolometric-correction key (see the bcgrid*.h5 files). Bands that are missing from a model
grid are simply skipped wherever that grid is used.
"""

# band: (extinction key, bolometric-correction key)
BANDS = {
    'bmag': ('ab', 'bc_b'),      # Johnson/Bessell B
    'vmag': ('av', 'bc_v'),      # Johnson/Bessell V
    'btmag': ('abt', 'bc_bt'),   # Tycho B
    'vtmag': ('avt', 'bc_vt'),   # Tycho V
    'gmag': ('ag', 'bc_gs'),     # SDSS g
    'rmag': ('ar', 'bc_rs'),     # SDSS r
    'imag': ('ai', 'bc_is'),     # SDSS i
    'zmag': ('az', 'bc_zs'),     # SDSS z
    'jmag': ('aj', 'bc_j'),      # 2MASS J
    'hmag': ('ah', 'bc_h'),      # 2MASS H
    'kmag': ('ak', 'bc_k'),      # 2MASS Ks
    'gamag': ('aga', 'bc_ga'),   # Gaia G
    'bpmag': ('abp', 'bc_bp'),   # Gaia BP
    'rpmag': ('arp', 'bc_rp'),   # Gaia RP
}

# Roman WFI filters: f062mag ... f213mag -> extinction key af062 ..., BC key bc_f062 ...
ROMAN_BANDS = ['f062mag', 'f087mag', 'f106mag', 'f129mag', 'f146mag', 'f158mag', 'f184mag', 'f213mag']
for _b in ROMAN_BANDS:
    BANDS[_b] = ('a' + _b[:-3], 'bc_' + _b[:-3])


def ext_key(band):
    """Extinction-coefficient key of a band, e.g. 'kmag' -> 'ak'."""
    return BANDS[band][0]


def bc_key(band):
    """Bolometric-correction key of a band, e.g. 'kmag' -> 'bc_k'."""
    return BANDS[band][1]


# Colours used by the grid method (pre-selection and likelihood), as (band1, band2) for band1 - band2.
# The order of the non-Roman colours matches the original hard-coded likelihood product.
COLORS = [
    ('gmag', 'rmag'), ('rmag', 'imag'), ('imag', 'zmag'), ('gmag', 'imag'), ('rmag', 'zmag'), ('gmag', 'zmag'),
    ('jmag', 'hmag'), ('hmag', 'kmag'), ('jmag', 'kmag'),
    ('bmag', 'vmag'), ('btmag', 'vtmag'),
    ('bpmag', 'gamag'), ('gamag', 'rpmag'), ('bpmag', 'rpmag'),
    ('vmag', 'jmag'), ('vtmag', 'jmag'), ('gmag', 'jmag'), ('rmag', 'jmag'),
    ('vmag', 'kmag'), ('vtmag', 'kmag'), ('gmag', 'kmag'), ('rmag', 'kmag'),
    ('gamag', 'jmag'), ('gamag', 'kmag'),
] + list(zip(ROMAN_BANDS[:-1], ROMAN_BANDS[1:]))   # adjacent Roman colours: F062-F087, ..., F184-F213
NON_ROMAN_COLORS = [c for c in COLORS if c[0] not in ROMAN_BANDS]


def colors_for(available):
    """Colours to use for a star with photometry in the bands `available`.

    The fixed colours in COLORS for the non-Roman bands, plus adjacent colours among the Roman bands the
    star actually has: with F146 missing, F129-F158 is used instead of F129-F146 and F146-F158 (which
    would both be unavailable and leave F129 and F158 unconnected).
    """
    roman = [b for b in ROMAN_BANDS if b in available]
    return NON_ROMAN_COLORS + list(zip(roman[:-1], roman[1:]))

# Approximate effective wavelengths (micron), used only to interpolate extinction coefficients for bands that
# are missing from the extinction-law files (currently the Roman filters). Anchors: SDSS and 2MASS pivot
# wavelengths; Roman: WFI filter centre wavelengths.
EXT_ANCHOR_WAVELENGTHS = {'au': 0.3557, 'ag': 0.4702, 'ar': 0.6176, 'ai': 0.7490, 'az': 0.8947,
                          'aj': 1.235, 'ah': 1.662, 'ak': 2.159}
EXT_INTERP_WAVELENGTHS = {'af062': 0.620, 'af087': 0.869, 'af106': 1.060, 'af129': 1.293,
                          'af146': 1.464, 'af158': 1.577, 'af184': 1.842, 'af213': 2.125}

# Approximate effective wavelengths (micron) of all bands, used to order bands for the colour-colour panels
# of the HRD plot. Johnson/Tycho: Bessell 2005; Gaia: EDR3 pivot wavelengths; SDSS, 2MASS, Roman as above.
BAND_WAVELENGTHS = {
    'bmag': 0.438, 'vmag': 0.545, 'btmag': 0.420, 'vtmag': 0.532,
    'gmag': 0.4702, 'rmag': 0.6176, 'imag': 0.7490, 'zmag': 0.8947,
    'jmag': 1.235, 'hmag': 1.662, 'kmag': 2.159,
    'gamag': 0.622, 'bpmag': 0.511, 'rpmag': 0.777,
}
for _b in ROMAN_BANDS:
    BAND_WAVELENGTHS[_b] = EXT_INTERP_WAVELENGTHS['a' + _b[:-3]]

# Photometric systems, bands in wavelength order; the HRD plot builds colour-colour panels within a system
PHOT_SYSTEMS = {
    'Johnson': ['bmag', 'vmag'], 'Tycho': ['btmag', 'vtmag'], 'SDSS': ['gmag', 'rmag', 'imag', 'zmag'],
    'Gaia': ['bpmag', 'gamag', 'rpmag'], '2MASS': ['jmag', 'hmag', 'kmag'], 'Roman': list(ROMAN_BANDS),
}
