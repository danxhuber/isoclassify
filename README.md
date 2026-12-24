# Isochrone Stellar Classification Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.573372.svg)](https://doi.org/10.5281/zenodo.573372)

Python codes to perform simple stellar classifications given a set of input observables. The code is based on the work described in [Huber et al. 2017](http://adsabs.harvard.edu/abs/2017ApJ...844..102H), [Berger et al. 2020](https://ui.adsabs.harvard.edu/abs/2020arXiv200107737B/abstract) and [Berger et al. 2023](https://ui.adsabs.harvard.edu/abs/2023arXiv230111338B/abstract) - please cite these papers when using the code. Additional references to be cited depending on the use-case:
- MIST v1 grid (mesa): [Choi et al. 2016](https://ui.adsabs.harvard.edu/abs/2016ApJ...823..102C/exportcitation)
- PARSEC grid (parsec): [Bressan et al. 2012](https://ui.adsabs.harvard.edu/abs/2012MNRAS.427..127B/abstract)
- MIST v2.5 grid (mist25): [Dotter et al. 2026](https://scixplorer.org/abs/2026ApJS..283...64D/abstract)
- Extinction map: [Bovy et al. 2016](https://ui.adsabs.harvard.edu/abs/2016ApJ...818..130B/abstract) and [mwdust dependencies](https://github.com/jobovy/mwdust?tab=readme-ov-file#acknowledging-mwdust-and-its-data)

## Installation

1. Download `mwdust` (see https://github.com/jobovy/mwdust).

2. pip install the code:
    ```bash
    pip install isoclassify
    ```
    
3. If the install succeeded,

    ```bash
    isoclassify -h
    ```

    should output

    ```none
    usage: isoclassify [-h] {run,batch,multiproc,scrape-output} ...

    optional arguments:
      -h, --help            show this help message and exit

    subcommands:
      {run,batch,multiproc,scrape-output}
        run                 run isoclassify
    ```

4. **Optional:** Set an environment variable for a path to store the MESA models downloaded in step 5. Otherwise, skip this step and use the default location (`~/.isoclassify`).

    ```bash
    export ISOCLASSIFY=/path/to/data/dir
    ```

5. Download models into the `~/.isoclassify` directory created upon installation or the directory specified in step 4.

   Bolometric correction grid:
   ```bash
   https://drive.google.com/file/d/1vbgKqrghAWJrDJnRBLMlv--J8VSVUOpi/view?usp=sharing
    ```
   MESA models:
    ```bash
   https://drive.google.com/drive/folders/1GC81YxBvMF2wu4TdL0vItvdYv-zsaLI1?usp=sharing
    ```
   Parsec models:
   ```bash
   https://drive.google.com/file/d/1gURKVsL5jPxWZ08ipzALXiUnX7lsjoGe/view?usp=sharing
   ```
   MIST v2.5 models (7.5 GB; needed for the Roman filters and [alpha/Fe]):
   ```bash
   https://drive.google.com/file/d/18n5ZObIN-d9yEXZQ17FgnmZzSKfKgaHB/view?usp=sharing
   ```
   MIST v2.5 bolometric correction grid (230 MB; includes the Roman filters):
   ```bash
   https://drive.google.com/file/d/11jClxC7oR3DjtgBEYgH8tJQ0E1S9Iu3Q/view?usp=sharing
   ```

   Any grid file in this directory can be selected by its name without ".h5", using the `grid` column (grid method) or the `bcgrid` column (direct method) of the input csv file.


## Usage

### Grid Modeling:

Derives posterior distributions for stellar parameters (teff, logg, feh, rad, mass, rho, lum, age, distance, av) through direct intregration of isochrones, given any set of observables (photometry, spectroscopy, parallax, asteroseismology) and priors. Can fit for extinction or use reddening map, depending on input parameters. The Parsec grid has been amended for M dwarfs using empirical relations by [Mann et al. 2019](https://ui.adsabs.harvard.edu/abs/2019ApJ...871...63M/abstract); see [Berger et al. 2023](https://ui.adsabs.harvard.edu/abs/2023arXiv230111338B/abstract) for details. <br />

**MIST v2.5 grid (`grid=mist25`).** Non-rotating MIST v2.5 isochrones with [Fe/H] = -2.0 to +0.5 and [alpha/Fe] = -0.2 to +0.4 (both in steps of 0.1 dex) and 117 ages from 0.1 to 19.9 Gyr (24.5 million models). Photometry: Johnson B, V, Tycho BT, VT, SDSS griz, 2MASS JHKs, Gaia G, BP, RP and the Roman WFI filters F062, F087, F106, F129, F146, F158, F184, F213. [alpha/Fe] is marginalised over with a Gaussian prior (default 0.0 +/- 0.1, or the `alpha`/`alpha_err` input columns); its posterior is reported as `iso_alpha` (probability-weighted mean and standard deviation over the grid values) and shown as an extra panel in posteriors.png. <br />

**Extinction fit (`dust=none`).** Without a dust map, Av is fitted on a grid of `avsteps` values (default: 100) from -0.1*`avmax` to `avmax` (default: 1.0), using the Cardelli et al. (1989) extinction law (see the input parameters below). Earlier versions used a fixed grid from -0.3 to 1.0 in steps of 0.01, so `dust=none` results differ slightly from those versions. Extinction coefficients for the Roman filters are interpolated (linearly in log A/E(B-V) versus log wavelength) between the SDSS and 2MASS coefficients of the extinction law in use. <br />

**Memory.** A single star with the MIST v2.5 grid typically needs ~5-10 GB of RAM; photometry-only stars with `dust=none` and no parallax are the most demanding (~8-10 GB, ~15-30 s with the Roman examples). <br />

**Output plots.** posteriors.png shows the posterior of each parameter (cumulative and differential). hrd.png shows the models that match the input as filled contours enclosing 68% and 95% of the posterior, over the model grid (unreddened; dwarfs with log g >= 3.5 in blue, giants in red), together with the observed values: an HR diagram, a Teff-logg diagram (Teff-numax if numax is given), a colour-magnitude diagram in the distance band, and colour-colour diagrams built only from the input photometry (up to 6, consecutive bands within each photometric system). Arrows in the colour panels show the reddening vector. <br />


### Direct Method:

Uses bolometric corrections and extinction maps to derive stellar parameters using direct physical relations. Masses and densities are only calculated for cool stars within the empirical relations by [Mann et al. 2019](https://ui.adsabs.harvard.edu/abs/2019ApJ...871...63M/abstract) (to derive masses for any star, use grid modeling mode described above). Options are: <br />

1.  RA/DEC + Photometry + (Spectroscopy) + Parallax -> Teff, R, L, distance, Av (+ M & rho for cool stars). Uses Monte-Carlo method to implement exponentially decreasing volume density prior with a length scale of 1.35 kpc (Astraatmadja & Bailer-Jones 2016)

1. RA/DEC + Asteroseismology + Spectroscopy -> logg, rho, rad, mass, lum, distance, Av. 

Bolometric corrections are interpolated in (Teff, logg, FeH, Av) from the MIST grid (http://waps.cfa.harvard.edu/MIST/model_grids.html)


### List of Input Parameters:

#### Parameters without uncertainties: 
ra    ... Right Ascension (degrees) <br />
dec   ... Declination (degrees) <br />
band  ... Photometric band to use for absolute magnitude (see nomenclature below) <br />
dust  ... Extinction map to use (none,allsky,green19) <br />
grid  ... Stellar evolution grid to use: name of a model grid file in DATADIR without ".h5" (e.g. mesa,parsec) <br />
bcgrid ... Optional, direct method only: bolometric-correction grid file in DATADIR without ".h5" (default: bcgrid) <br />
avmax ... Optional, grid method with dust=none only: maximum V-band extinction (mag) for the extinction fit (default: 1.0). Av is fitted on avsteps values (default: 100) from -0.1*avmax to avmax, so by default the Av resolution is ~1% of avmax. A warning is printed if the Av posterior has not dropped below 10% of its peak at avmax, or if no models match the photometry within the Av range. Highly reddened stars need larger values (e.g. Galactic bulge: Av ~1.7 in Baade's window, ~3.5-11 in the Roman bulge fields near l=0-2, b=-1 to -2, according to the allsky dust map) <br />
avsteps ... Optional, grid method with dust=none only: number of Av values in the extinction fit (integer >= 10; default: 100). The run time scales roughly linearly with avsteps, so smaller values speed up slow fits (e.g. photometry-only stars without parallax), but steps that are coarse compared with the Av uncertainty bias the posteriors: a warning is printed if the Av step exceeds 1/3 of the width of the Av posterior. Larger values are useful for large avmax <br />
useav ... Optional, grid method with dust=none only: fixed V-band extinction (mag). The models are reddened by this one Av instead of fitting Av, and avmax and avsteps are ignored; the output Av is useav with zero uncertainty. Fitting with one Av value is much faster than the Av fit. Cannot be combined with a dust map. With dust=none, the models are reddened (Av fitted, or fixed at useav) whenever the star has a colour or a distance band, so a star with colours but no band also gets Av <br />
dmag  ... Contrast for secondary star (mag). Must be in same bandpass as "band" <br />

#### Parameters with uncertainties (e.g. parallax_err): 
parallax ... Parallax (arcseconds) <br />
teff  ... Effective Temperature (K) <br />
logg  ... Surface Gravity (cgs) <br />
feh   ... Metallicity (dex) <br />
alpha ... [alpha/Fe] (dex); grid method with grids that have an [alpha/Fe] dimension. Used as a Gaussian prior; default 0.0 +/- 0.1 if not given <br />
lum   ... Luminosity (solar) <br />
bmag  ... Johnson B (mag) <br />
vmag  ... Johnson V (mag) <br />
btmag ... Tycho B (mag) <br />
vtmag ... Tycho V (mag) <br />
gmag  ... Sloan g (mag) <br />
rmag  ... Sloan r (mag) <br />
imag  ... Sloan i (mag) <br />
zmag  ... Sloan z (mag) <br />
gamag ... Gaia G (mag) <br />
bpmag ... Gaia Bp (mag) <br />
rpmag ... Gaia Rp (mag) <br />
jmag  ... 2MASS J (mag) <br />
hmag  ... 2MASS H (mag) <br />
kmag  ... 2MASS Ks (mag) <br />
f062mag, f087mag, f106mag, f129mag, f146mag, f158mag, f184mag, f213mag ... Roman WFI filters (mag; only with grids that include them) <br />
numax ... Frequency of maximum power (muHz) <br />
dnu   ... Asteroseismic frequency of maximum power (muHz) <br />


### Command line interface

The preferred mode to run isoclassify is through a command line interface (CLI), which allows single star processing as well as batch processing of many stars.

```bash
isoclassify run <mode> <star name> --csv <csv file> --outdir <output directory> --plot <plotmode> 
```

1. `<mode>` direct or grid
1. `<star name>` tells isoclassify which row of <csv file> to pull the input parameters
1. `<output directory>` will contain the isoclassify output files
1. `<csv file>` contains as columns parameters that are passed to isoclassify
1. `<plotmode>` tells isoclassify whether pop interactive plots `show`, save to a png `save-png`, or to not plot at all `none`.

The file `examples/example.csv` includes a few example stars that cover various use cases, including three synthetic MIST v2.5 stars with Roman photometry only and no parallax (`roman_dwarf`, `roman_subgiant`, and `roman_giant`, a red clump giant at 8 kpc with Av = 2, which uses `avmax` and `avsteps`; these need `mist25.h5`), e.g.:

```bash
mkdir -p output/sol # make sure output directory exists
isoclassify run grid sol --csv examples/example.csv --outdir output/sol --plot show
```

The CLI also makes parallel processing easy. To run all stars in the example.csv file:

```bash
# generate batch scripts
isoclassify batch direct examples/example.csv -o output > isoclassify.tot 

# make executable and run script
chmod +x isoclassify.tot
./isoclassify.tot

# Alternatively, run with GNU parallel to use multiple cores
parallel :::: isoclassify.tot

# Combine outputs into one CSV file
isoclassify scrape-output 'output/*/output.csv' output.csv
```

You can also run python-based multiprocessing through joblib and memory-mapping to reduce RAM overhead.

```bash
isoclassify multiproc <mode> <num processes> <input csv> <output csv> --baseoutdir <base output directory> --plot <plot mode>
```

1. `<mode>` direct or grid
1. `<num processes>` number of processes to run at a time. -1 uses all processors, including hyperthreading for machines that have it (num cores * 2). -1 should be used with caution depending upon the # of processors and RAM in your machine, as a single process can easily consume ~4GB of RAM by itself (more with the MIST v2.5 grid). With the grid method, all stars in the csv file must use the same grid
1. `<input csv>` location and name of csv file containing all stars you want to run
1. `<output csv>` location and name of csv file, scraping all results from folders in <base output directory>
1. `<base output directory>` location of individual stellar output folders (default = ./)
1. `<plot mode>` tells isoclassify whether to save to a png `save-png` (default), save to a pdf `save-pdf`, or to not plot at all `none`. Does not use `show` as above due to issues with multiprocessing functionality.

This will run all stars within the designated csv file and produce an output csv file, so there no need to use the scrape-output function detailed above in combination with this script.

Note: isoclassify is not natively setup to run in ipython notebooks or be imported with other scripts. The example directory includes notebooks constructed by hacking pre-defined functions that allows direct interaction with posteriors. The notebooks are provided for guidance only and are not supported with the latest version of the code.


### Typical Use Case 

In the Gaia era, a typical use-case for isoclassify is the derivation of mass, radius, luminosity, density and age for a single star with existing constraints on Teff, log(g) metallicity from spectroscopy, a parallax from Gaia, and photometry from various surveys (Gaia, 2MASS, etc). The recommended procedure is to first use direct-mode to determine the luminosity directly through the bolometric flux and distance. Using pi Men in the example.csv file, this would look like:

```bash
# make sure output directory exists
mkdir -p output/piMendirect 
isoclassify run direct piMendirect --csv examples/example.csv --outdir output/piMendirect --plot show
```
Here, the bolometric flux is estimated through 2MASS K-band (less sensitive to extinction) and the bolometric correction grid. 

Using the luminosity from the direct method as an input to grid-mode, together with the spectroscopic Teff and metallicity, we can then derive the remaining parameters (log(g) is not needed as input, since spectroscopic constraints are less reliable than the evolutionary state constraint from the Gaia luminosity):
```bash
# make sure output directory exists
mkdir -p output/piMengrid 
isoclassify run grid piMengrid --csv examples/example.csv --outdir output/piMengrid --plot show
```

Note that the uncertainties reported by isoclassify are precisions intrinsic to the grid that is used. When comparing these values to other methods, systematic errors should be considered. These can be estimated by running the same star through both grids (mesa and parsec) or following the guidance described in [Tayar et al. 2022](https://ui.adsabs.harvard.edu/abs/2022ApJ...927...31T/abstract).
