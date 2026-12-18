**CRD_DAP** is a research pipeline for decomposing Counter-Rotating Disk (CRDs) galaxies observed with Keck/KCWI. The project is being developed around paired BL and RH3 observations and is designed to preserve as much of the spectral likelihood information as possible from the high-resolution RH3 kinematic fits before propagating those constraints into two-component stellar-population fits in BL.

Scripts 01–06 implement cube preparation and registration, master BL PowerBins, independent RH3 likelihood cubes, coherent two-disk modeling, exact RH3 refits, and fixed-kinematics BL population fitting. Script 07 propagates uncertainties through the nominal pipeline and exports publication tables and figures.

**Production CRD_DAP runs begin from a validated `CRD_DRP` reduction package, not from arbitrary cube paths.** The upstream reduction pipeline must be completed first, and its `CRD_DRP_reduction_manifest.json` is the formal handoff contract between reduction and science analysis.

## Installation

Clone the github repo to your local device:
```bash
cd /Path/to/place/CRD_DAP
git clone https://github.com/maxwell-z-piper/CRD_DAP.git
```

Then, from the Terminal, make a conda environment using python 3.12:
```bash
conda create -n crd_dap python=3.12
conda activate crd_dap
```

Within this environment, cd into CRD_DAP. Upgrade pip and install all the necessary packages. Then, run the pytest command to ensure everything is installed correctly.

```bash
cd CRD_DAP
python -m pip install --upgrade pip
python -m pip install -e ".[science,dev]"

python -m pytest -q
```

If the tests pass successfully, you are ready to run the pipeline. Remember to duplicate the `target_config_template.py` script and populate it with your target's specific information, and to rename it. See [PIPELINE_CALLS.md](PIPELINE_CALLS.md) for the specific calls for each stage.



## Required upstream reduction: CRD_DRP

`CRD_DAP` is the **science-analysis pipeline**. The production BL and RH3 cubes must first be processed and validated by the separate [**CRD_DRP**](https://github.com/maxwell-z-piper/CRD_DRP) reduction repository.

The intended handoff is:

```text
KCWI raw data
        ↓
CRD_DRP: KSkyWizard + KcwiKit, stacking, atmospheric-mask construction, telluric calibration, 
         sky subtraction, twilight + dome flat calibration, product validation
        ↓
CRD_DAP: Script 1 - 7
```

The `CRD_DRP` manifest records the validated BL and RH3 KcwiKit `i/v/m/e` stacks, the finalized atmospheric masks, file hashes, wavelength-grid provenance, and the reduction-package PASS/FAIL state. The optional CaT mask audit lives upstream in CRD_DRP. It is a reduction-QC tool for checking whether enough of the expected Ca II triplet survives the finalized RED atmospheric mask; it is not a required CRD_DAP stage.

## Repository layout

```text
CRD_DAP/
├── README.md
├── METHODS.md
├── DIAGNOSTICS.md
├── pyproject.toml
├── .gitignore
├── config/
│   ├── __init__.py
│   ├── README.md
│   ├── 8143-1902.py
│   └── target_config_template.py
├── crd_utils/
│   ├── __init__.py
│   ├── binning.py
│   ├── bl_population_io.py
│   ├── bl_population_plotting.py
│   ├── bl_population_products.py
│   ├── config.py
│   ├── cube_utils.py
│   ├── disk_model.py
│   ├── geometry.py
│   ├── global_disk_io.py
│   ├── global_disk_plotting.py
│   ├── global_disk.py
│   ├── io.py
│   ├── likelihood.py
│   ├── logging_utils.py
│   ├── model_selection.py
│   ├── noise.py
│   ├── plotting.py
│   ├── populations.py
│   ├── ppxf_grid.py
│   ├── ppxf_utils.py
│   ├── psf_lsf.py
│   ├── quality.py
│   ├── rh3_refit_io.py
│   ├── rh3_refit_plotting.py
│   ├── rh3_refit.py
│   ├── runtime.py
│   ├── sampling.py
│   ├── scalar_noise.py
│   ├── script07_fits.py
│   ├── script07_products.py
│   ├── script07_resume.py
│   ├── script07_systematics.py
│   ├── spatial_noise.py
│   ├── stellar_psf.py
│   ├── templates.py
│   └── validation.py
├── scripts/
│   ├── README.md
│   ├── 01_prepare_and_register_cubes.py
│   ├── 02_make_master_BL_bins.py
│   ├── 03_build_RH3_likelihood_cubes.py
│   ├── 04_fit_global_two_disk_model.py
│   ├── 05_extract_global_RH3_solution.py
│   ├── 06_fit_BL_two_component_populations.py
│   └── 07_uncertainties_and_final_maps.py
├── tests/
├── data/
└── runs/
```


## Brief overview of each stage

- **Script 01:** implemented with the production `CRD_DRP_reduction_manifest.json` handoff. It verifies the validated reduction package, resolves BLUE/RED science products, applies the finalized CRD_DRP atmospheric masks, and preserves both native and combined mask provenance in the prepared cubes.
- **Script 02:** performs the PowerBinning. BL defines one master PowerBin tessellation and the same physical memberships are transferred to the red/RH3 stream. CRD_DRP wavelength exclusions are inherited automatically through Script-1 `GOODWAVE`/`GOODMASK`.
- **Script 03** fits independent RH3 likelihood cubes and saves the final scalar-calibrated errors, matched XSL templates and fitted-pixel masks.
- **Script 04** fits and compares coherent two-disk models, then saves an explicitly selected model and its continuous bin velocities.
- **Script 05** refits all 99 RH3 fractions at the selected velocities, saves restartable bin profiles and produces the best-state kinematic maps and two-sided velocity profile.
- **Script 06** reviews BL gas-line coverage, evaluates all 99 BL fractions at fixed RH3 kinematics and saves the two disks’ population products and calibrated BL errors.
- **Script 07** performs $N$ random Gaussian noise draws of the best-fit RH3 spectrum for each bin calculated from script05 and runs through scripts03 - 06. The deviations in the returned measurements from scripts05 and 06 determine the error bars on those values. Note this script requires extensive compute power and may take a long time to complete.

## Required external data for a target

A production target requires, at minimum:

- a **validated CRD_DRP reduction manifest** (`CRD_DRP_reduction_manifest.json`), which points to the final BLUE/RED `i/v/m/e` stacks and their atmospheric masks;
- the corresponding KCWI/KCRM master-arc calibration product(s);
- the MaNGA PyMorph VAC or the relevant local extract from it;
- the XSL SSP template library used for pPXF fitting;
- initial target information such as redshift and a stellar kinematic PA estimate.

The science-stack filenames and atmospheric-mask filenames are resolved from the CRD_DRP manifest rather than independently re-entered for a normal production run. The master arcs remain CRD_DAP inputs because the adopted plan measures the instrumental LSF empirically from calibration data rather than relying only on a nominal resolving power.

## Configuration

Copy `config/target_config_template.py` to a target-specific file and edit the calibration, ancillary-data, target, and analysis settings there. The helper `crd_utils.config.load_config()` validates required entries, and each run saves an immutable snapshot of the configuration alongside the outputs.

For production science, the reduced BL/RH3 stack paths are supplied by `--reduction-manifest`; they should not be treated as an independent second source of truth in the target config. The old direct KcwiKit/DRP science-input fields remain only for legacy/testing mode.


`RH3_ATMOSPHERIC_MASK_FILE` is a retired 03d-era production pathway and should remain `None`. Any deliberate *additional* science masks belong in `RH3_MASK_OBSERVED_RANGES_ANGSTROM` / `RH3_MASK_REST_RANGES_ANGSTROM`; the routine sky/telluric mask already comes from CRD_DRP.

## Logging and reproducibility

Each run is intended to create a timestamped directory under `runs/` containing:

- a snapshot of the target configuration;
- `pipeline.log`;
- a step-specific log for every science script;
- numerical products;
- diagnostic figures;
- metadata needed to reproduce the run, including the source `CRD_DRP` manifest and propagated reduction/mask provenance when production inputs are used.

The logging utilities are designed to write to both the terminal and log files, so long pPXF calculations can be left unattended without losing the progress and timing history. During the expensive per-bin likelihood and light-fraction pPXF calculations, an interactive terminal additionally shows one carriage-return heartbeat/progress line (spinner, completed PowerBins, elapsed time, time since the last completed bin, and ETA after the first completion). That dynamic line is deliberately **not** copied into the permanent log. This only serves as a check that the script remains alive and has not yet received a worker exception.

## Documentation

- `PIPELINE_CALLS.md` is the guide on how to call each stage of `CRD_DAP` with a list of all available arguments for each call.
- `METHODS.md` is the scientific and statistical design document.
- `DIAGNOSTICS.md` is the catalogue of every planned diagnostic figure, what it shows, how it is calculated, how to interpret it, and what action to take if it looks wrong.

## Development philosophy

The project deliberately favors scientific completeness, traceability, and explicit diagnostics over minimizing runtime or disk usage. Expensive calculations are thus cached and parallelized.

The numerical settings in the template configuration are **development defaults**, not universal scientific truths. Values such as grid resolution, polynomial degree, Monte Carlo count, and geometry-prior widths are expected to be validated on mocks and real data before publication. We note that we have had good success with these defaults, however these should always be validated by each new user and tailored to your specific science goals in mind.

## Per-target config checklist

Below outlines the specific entries in `config/target_config_template.py` that should be changed for each new target. This checklist assumes the same BL/RH3 analysis protocol across objects. Use the target's own reduction and calibration products and keep shared choices at the reviewed project settings.

| Set or review for each target | What to supply |
|---|---|
| `TARGET_NAME`, `MANGA_ID`, `REDSHIFT` | Set `TARGET_NAME` to the target's plate–IFU identifier when using PyMorph. Record the MaNGA catalog ID for provenance and supply the target redshift in the adopted science frame. |
| `BL_ICUBE`, `BL_VCUBE`, `BL_MCUBE`, `BL_ECUBE`, `RH3_ICUBE`, `RH3_VCUBE`, `RH3_MCUBE`, `RH3_ECUBE` | Point to the target's matched flux, variance, mask and exposure stacks. Script 01 reads its science paths from `--reduction-manifest` when supplied. Scripts 02–03 currently perform strict config path checks, so populate these fields with existing matching files for the full workflow. |
| `BL_NOISE_STACK_MANIFEST`, `RH3_NOISE_STACK_MANIFEST` | Supply the two noise replay manifests for the exact target stacks used by Script 01. |
| `BL_MASTER_ARC`, `RH3_MASTER_ARC` | Select the arcs that match each arm's science setup. |
| `MANGA_PLATEIFU`, `MANGA_DAPTYPE` | Script 06 looks up the gas seeds in the local DAPall catalog. The Plate–IFU defaults to `TARGET_NAME`. Review the analysis type and use the manual gas seed settings when needed. |
| `PA_KIN_INITIAL_DEG`, `PA_KIN_ERR_DEG` | Supply the reviewed stellar kinematic PA, measured east of north, and its uncertainty in degrees. |
| `MANGA_SIGMA_PEAK_POS_KMS`, `MANGA_SIGMA_PEAK_NEG_KMS`, `MANGA_SIGMA_BASE_KMS` | Supply instrumentally corrected peak dispersions and an underlying baseline in km/s. The peak dispersions must exceed the positive baseline. Script 04 uses them for initialization and Script 05 seeds both widths from the baseline, which must lie inside the adopted RH3 dispersion bounds. |
| `R_2SIGMA_POS_INITIAL_ARCSEC`, `R_2SIGMA_NEG_INITIAL_ARCSEC` | Give positive projected distances from the center to the two dispersion peaks along the major axis. POS/NEG identify the sides. |
| `SCRIPT04_PSF_STANDARD_CUBES` | Supply the reduced native standard-star cubes appropriate to the RH3 observations. Review the Gaussian/Moffat comparison and choose the profile at the command line. |
| `BL_PSF_STANDARD_CUBES` | For optional BL PSF QA, supply the reduced native blue standard-star cubes. |
| `SCRIPT04_PYMORPH_HDU` or `SCRIPT04_INCLINATION_BOUNDS_DEG` | Review the catalog band and disk axis ratio for the target. If using explicit bounds instead, optionally supply `SCRIPT04_INCLINATION_INITIAL_DEG`. The default initializer for explicit bounds is their midpoint. |

Set `PYMORPH_VAC`, `XSL_TEMPLATE_LIBRARY` and `MANGA_DAPALL` to valid local paths once per installation or dataset release. Multiple targets can share the same catalog and template archive. `PROJECT_ROOT` and `RUNS_ROOT` normally follow the checkout.

Review these fields when a target or observation calls for an override.

- `VSYS_INITIAL_KMS` defaults to the median saved one-component RH3 velocity. `X0_INITIAL_ARCSEC` and `Y0_INITIAL_ARCSEC` can supply a reviewed center in the prepared sky-offset frame. Their default uses the prepared origin.
- `BL_PSF_FWHM_ARCSEC` and `RH3_PSF_FWHM_ARCSEC` can record measured seeing for Script 01. Leave them unset to use available header provenance. Script 04 derives its kernel from the selected standard-star fit.
- `SCRIPT04_PSF_OBSERVED_RANGE_ANGSTROM` defaults to the redshifted RH3 continuum window. Review that interval against standard-star coverage. `SCRIPT04_DISK_A_ROTATION_SIGN` is an optional reviewed label override.
- `BL_ARC_WAVEMAP`, `BL_ARC_SLICEMAP`, `BL_ARC_POSMAP` and their `RH3_` counterparts can resolve ambiguous calibration-file discovery.
- `BL_EXPECTED_GRATING` and `RH3_EXPECTED_GRATING` follow the actual hardware. The production template specifies BL/RH3. The 8143-1902 development config uses RL for the red arm and different wavelength windows and binning S/N. Check the production windows against usable wavelength coverage before applying a copied development config.
- `RH3_MASK_OBSERVED_RANGES_ANGSTROM` and `RH3_MASK_REST_RANGES_ANGSTROM` provide explicit extra exclusions when justified. The validated atmospheric masks enter through Script 01. The optional `MANGA_SIGMA_MAP` and `MANGA_VELOCITY_MAP` paths are ancillary records because Script 04 takes the measured scalars directly.
- `BL_CUBE` and `RH3_CUBE` are the direct single-cube paths for the legacy `SCIENCE_INPUT_FORMAT="drp"` branch.

For a fixed protocol, retain the reviewed binning S/N and aperture policy, mask thresholds, velocity and fraction grids, dispersion bounds, template and continuum choices, PSF-scale ring spacing, geometric bounds and optimizer budgets. Keep wavelength and velocity-frame inference on `auto` where the headers support it. Keep `TEMPLATE_WAVELENGTH_MEDIUM` consistent with the shared library. Run names, upstream run directories, worker counts and Script 04's PSF, smoothing strength and final model selections are run-level choices in PIPELINE_CALLS.
