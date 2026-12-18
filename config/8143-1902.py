"""Target-specific configuration template for CRD_DAP.

Copy this file to a new target-specific configuration, for example::

    config/9028-1901.py

and edit only that copy.

The science-driver scripts should import configuration values through
``crd_utils.config.load_config`` rather than importing this module directly.
That loader performs validation and writes a configuration snapshot into each
run directory so that every numerical result can be traced to the exact
settings that produced it.

IMPORTANT
---------
The values below are development defaults and placeholders. They are not all
scientifically validated choices. Settings that still require mock-data or
real-data calibration are explicitly marked as such.
"""

from pathlib import Path

# =============================================================================
# 1. TARGET IDENTITY
# =============================================================================

TARGET_NAME = "8143-1902"
MANGA_ID = "1-44047"
REDSHIFT = 0.04138  # dimensionless; required

# =============================================================================
# 2. REQUIRED INPUT PATHS
# =============================================================================
# Production CRD_DAP science cubes are expected to come from KcwiKit post-DRP
# stacking. KcwiKit writes four matched single-HDU cubes per arm:
#
#   *_icubes.fits  science flux
#   *_vcubes.fits  variance (NOT 1-sigma uncertainty)
#   *_mcubes.fits  final binary stack mask; 0=valid contribution, 1=no valid data
#   *_ecubes.fits  effective exposure time in seconds
#
# Keep these products together and never substitute one arm's companion cube
# for another. Script 1 verifies that all four files have identical shape and
# spatial/spectral WCS before using them.
SCIENCE_INPUT_FORMAT = "kcwikit"  # supported: "kcwikit" (production), "drp" (legacy/testing)

BL_ICUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/blue_science/science_stack/stack_icubes.fits")
BL_VCUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/blue_science/science_stack/stack_vcubes.fits")
BL_MCUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/blue_science/science_stack/stack_mcubes.fits")
BL_ECUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/blue_science/science_stack/stack_ecubes.fits")

BL_NOISE_STACK_MANIFEST = Path("/Users/maxpiper/KCWI_Data/noise_calibration/blue_noise/noise_manifest.json")
RH3_NOISE_STACK_MANIFEST = Path("/Users/maxpiper/KCWI_Data/noise_calibration/red_zap_noise/noise_manifest.json")

RH3_ICUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/red_zap_science/science_stack/stack_icubes.fits")
RH3_VCUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/red_zap_science/science_stack/stack_vcubes.fits")
RH3_MCUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/red_zap_science/science_stack/stack_mcubes.fits")
RH3_ECUBE = Path("/Users/maxpiper/KCWI_Data/noise_calibration/red_zap_science/science_stack/stack_ecubes.fits")

# Optional legacy/native-DRP input mode. These are ignored when
# SCIENCE_INPUT_FORMAT="kcwikit". A DRP cube must contain an UNCERT extension.
BL_CUBE = Path("/path/to/stacked_or_single_BL_icubew.fits")
RH3_CUBE = Path("/path/to/stacked_or_single_RH3_icubew.fits")

BL_MASTER_ARC = Path("/Users/maxpiper/KCWI_Data/redux/kb241226_00021_marc.fits")
RH3_MASTER_ARC = Path("/Users/maxpiper/KCWI_Data/redux/kr241226_00025_marc.fits")

PYMORPH_VAC = Path("/Users/maxpiper/Desktop/CRD_Decomposition/CRD_DAP_TestData/manga-pymorph-DR17.fits")
XSL_TEMPLATE_LIBRARY = Path("/Users/maxpiper/Desktop/CRD_Decomposition/CRD_DAP_TestData/spectra_xsl_9.0.npz")

# Optional ancillary products used for initialization or comparison. These are
# not required for the core KCWI analysis.
MANGA_SIGMA_MAP = None
MANGA_VELOCITY_MAP = None

# Local DR17 DAPall catalog for the Script 06 gas starting values.
MANGA_DAPALL = Path("/Users/maxpiper/Desktop/CRD_Thesis/dapall-v3_1_1-3.1.0.fits")

# =============================================================================
# 3. OUTPUT / RUN DIRECTORY
# =============================================================================

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RUNS_ROOT = PROJECT_ROOT / "runs"

# =============================================================================
# 4. WAVELENGTH AND VELOCITY CONVENTIONS
# =============================================================================
# Script 1 must verify these against FITS metadata and template metadata. A
# science/template medium difference is allowed only when it is explicit and
# recorded for conversion during template preparation; two arrays may never be
# passed to pPXF in inconsistent wavelength media because that can mimic a
# velocity zero-point offset.

# "auto" is the recommended production setting: Script 1 infers the science
# convention from the reduced cube metadata and hard-fails if it cannot do so.
# An explicit "air"/"vacuum" value is also allowed and is checked against the
# header rather than blindly trusted.
SCIENCE_WAVELENGTH_MEDIUM = "auto"
TEMPLATE_WAVELENGTH_MEDIUM = "air"    # set to actual XSL convention used

# Likewise, "auto" reads the applied radial-velocity correction from KCWI DRP
# metadata (notably VCORRTYP). Explicit values are allowed and cross-checked.
SCIENCE_VELOCITY_FRAME = "auto"

# =============================================================================
# 5. INITIAL GEOMETRY
# =============================================================================

# Stellar kinematic PA from fit_kinematic_pa or equivalent, in degrees.
PA_KIN_INITIAL_DEG = 58.0
PA_KIN_ERR_DEG = 7.5

# Systemic velocity initializer in km/s. This may come from the preliminary RH3
# single-component fit / fit_kinematic_pa correction. It is NOT treated as an
# exact measurement; V_sys remains a free global parameter.
VSYS_INITIAL_KMS = None

# Optional explicit initial center in prepared-cube coordinates (arcsec). If
# None, Script 1 derives a continuum-peak / centroid initializer.
X0_INITIAL_ARCSEC = None
Y0_INITIAL_ARCSEC = None

# Disk identity convention. The PA axis is assigned a reproducible sign so that
# the analysis can walk from negative to positive signed major-axis coordinate.
# Disk A is the outer-branch component encountered first on the reference side;
# Disk B is its counter-rotating counterpart.
DISK_LABEL_CONVENTION = "signed_pa_outer_branch_first"

# =============================================================================
# 6. PHOTOMETRIC INCLINATION PRIOR
# =============================================================================
# The inclination itself is derived from the PyMorph disk axis ratio rather
# than assumed to be provided directly by the VAC. The intrinsic disk thickness
# q0 treatment must be calibrated/justified before publication.

PYMORPH_USE_DISK_COMPONENT = True
Q0_INTRINSIC_DISK = 0.2       # DEVELOPMENT DEFAULT; validate scientifically
Q0_INTRINSIC_DISK_ERR = 0.05  # DEVELOPMENT DEFAULT
N_INCLINATION_PRIOR_DRAWS = 10000

# =============================================================================
# 7. PSF / LSF SETTINGS
# =============================================================================

# If None, derive empirically. Manual values may be supplied for testing only.
BL_PSF_FWHM_ARCSEC = 1.2
RH3_PSF_FWHM_ARCSEC = 1.2

LSF_MODE = "master_arc"  # baseline production mode
LSF_MODEL_WAVELENGTH_ORDER = 2
LSF_MEASURE_SPATIAL_VARIATION = True

# Expected grating in each pipeline data stream. The stream labels remain BL and
# RH3 because downstream science products are organized around the intended
# BL+RH3 experiment, but Script 1 can validate other setups without disabling
# calibration checks. For normal production observations leave these at BL/RH3.
# For an integration test using, e.g., an RL red cube and matching RL master arc,
# set RH3_EXPECTED_GRATING = "RL" in that target's config only.
BL_EXPECTED_GRATING = "BL"
RH3_EXPECTED_GRATING = "RL"

# KCWI DRP writes *_wavemap.fits, *_slicemap.fits, and *_posmap.fits geometry
# products associated with the master-arc wavelength solution. Leave these as
# None to let Script 1 discover them automatically. Discovery first tries the
# conventional filename root and then falls back to FITS-header provenance
# (OFNAME + instrumental setup), because real RED reductions can give the maps a
# different exposure number from the *_marc.fits filename. Explicit paths always
# remain available when a reduction contains multiple ambiguous candidates.
BL_ARC_WAVEMAP = None
BL_ARC_SLICEMAP = None
BL_ARC_POSMAP = None
RH3_ARC_WAVEMAP = None
RH3_ARC_SLICEMAP = None
RH3_ARC_POSMAP = None

# Master-arc line detection/fitting defaults. These are deliberately exposed
# because unusual lamp spectra or configurations may require tuning after the
# Script-1 LSF diagnostics are inspected.
LSF_SPATIAL_BINS = 3
ARC_PEAK_PROMINENCE_FRACTION = 0.05
ARC_PEAK_HEIGHT_PERCENTILE = 70.0
ARC_MIN_PEAK_DISTANCE_PIX = 4
ARC_LINE_FIT_HALF_WIDTH_PIX = 5
ARC_MIN_GOOD_LINES = 6
ARC_LSF_SIGMA_CLIP = 3.0
LSF_SPATIAL_VARIATION_WARNING_FRACTION = 0.10

# A polynomial LSF is only empirically supported between the bluest and reddest
# accepted arc-line measurements. If an instrument-good edge extends farther
# than this many Angstroms beyond that support, Script 1 raises a QC flag and
# downstream fitting must not silently extrapolate the LSF.
LSF_EDGE_EXTRAPOLATION_WARNING_ANGSTROM = 100.0

# Master arc and science cube must share camera, grating, slicer, binning, and
# central wavelength. This tolerance applies only to the central-wavelength
# header comparison; it is not an LSF tolerance.
ARC_SCIENCE_CWAVE_TOLERANCE_ANGSTROM = 0.5

# An extended galaxy cube cannot provide an unbiased PSF estimate by itself.
# Explicit values above take precedence. If they are None, Script 1 may use a
# recognized seeing/FWHM value from the science-cube header. The header-key
# search is recorded in the output provenance.
PSF_HEADER_KEYS = ("SEEING", "FWHM", "GUIDFWHM")

# =============================================================================
# 8. SCRIPT 1: DATA-QUALITY / NOISE SETTINGS
# =============================================================================

# KcwiKit stacks are stored as float64 by default and can be several GB per
# BL+RH3 dataset. Script 1 uses float32 in memory/prepared products by default to
# keep the full two-arm preparation practical on a workstation. Extracted 1-D
# spectra may later be promoted to float64 for pPXF. Set to "float64" if desired.
STACK_FLOAT_DTYPE = "float32"

MIN_GOOD_WAVELENGTH_FRACTION = 0.80
BAD_CHANNEL_FRACTION_THRESHOLD = 0.50

# This switch applies only to native DRP multi-extension input. KcwiKit already
# used the original PyDRP FLAGS while constructing its stack and the final
# mcubes file is a binary validity/coverage mask rather than the original bitmask.
REJECT_ANY_NONZERO_DRP_FLAG = True

# Continuum-center and registration diagnostics. The BL continuum peak is the
# default common coordinate origin because BL defines the master PowerBins;
# Script 4 later refits the kinematic center within explicit bounds.
CENTER_SMOOTH_SIGMA_PIX = 1.0
CENTER_CENTROID_MIN_PERCENTILE = 60.0
COMMON_CENTER_SOURCE = "BL_peak"  # currently supported: "BL_peak", "RH3_peak"
CENTER_WARNING_ARCSEC = 0.5
REGISTRATION_WARNING_ARCSEC = 0.25

# Registration-image construction and trust criteria. If the two arms share a
# sufficiently wide instrument-good wavelength interval, Script 1 collapses the
# same observed-frame wavelengths in both arms before cross-correlation. This
# suppresses false offsets from wavelength-dependent morphology. If there is no
# useful overlap, full-arm continuum images are used instead. In either case the
# numerical shift is trusted only when both images pass the morphology-contrast
# screen; otherwise Script 1 records REGISTRATION_INCONCLUSIVE and relies on the
# independent WCS/center comparison rather than reporting a spurious shift.
REGISTRATION_USE_COMMON_WAVELENGTH_IF_AVAILABLE = True
REGISTRATION_MIN_COMMON_RANGE_ANGSTROM = 50.0
REGISTRATION_MIN_COMMON_CHANNELS = 20
REGISTRATION_MIN_CONTRAST_SNR = 5.0
REGISTRATION_CONTRAST_SMOOTH_SIGMA_PIX = 1.0

# Script 1 measures only the *residual* shift after the two cubes have already
# been placed on sky WCS. Limit the morphology cross-correlation to this local
# radius so IFU edges or weak continuum structure cannot drive a spurious large
# translation. A correlation peak at this boundary is treated as inconclusive.
REGISTRATION_MAX_RESIDUAL_SHIFT_ARCSEC = 2.0

# The spectral fit assumes diagonal covariance between wavelength samples.
# Script 1's high-pass correlation estimate is QC only: it is not a covariance
# model and does not rescale the science uncertainty. Scripts 2 and 3 estimate
# per-bin spatial and residual uncertainty multipliers, respectively.
# These settings control only the preliminary Script-1 diagnostic.
NOISE_DIAGNOSTIC_MAX_SPAXELS = 200
NOISE_LOW_FLUX_PERCENTILE = 30.0
NOISE_SAVGOL_WINDOW = 31
NOISE_SAVGOL_POLYORDER = 2
NOISE_MAX_SPECTRAL_LAG = 15
NOISE_VARIANCE_SCALE_WARNING_FRACTION = 0.20
NOISE_CORRELATION_WARNING_ABS = 0.10
APPLY_PRELIMINARY_VARIANCE_RESCALING = False

# =============================================================================
# 9. SCRIPT 2: MASTER BL POWERBINS
# =============================================================================

BL_TARGET_SN = 20.0

# Rest-frame continuum windows used to define the BL binning S/N proxy and to
# report achieved S/N in the transferred red/RH3 spectra.  Script 2 converts
# these to observed frame with REDSHIFT and intersects them with Script-1's
# GOODWAVE mask.  These are S/N-measurement windows, not hard science-fit masks.
BL_BINNING_REST_RANGE_ANGSTROM = (4800.0, 5400.0)
RH3_SN_REST_RANGE_ANGSTROM = (7730.0, 7922.0)
BINNING_MIN_VALID_WINDOW_FRACTION = 0.50

# The PowerBin input domain should represent the useful stellar body rather than
# every exposed sky pixel in the KcwiKit canvas.  The automatic mode thresholds
# a spatially smoothed continuum-significance proxy, keeps the connected
# component nearest the Script-1 galaxy center, dilates it slightly, and then
# intersects it with Script-1's hard GOODSPAX mask.  Native low-S/N spaxels
# inside this aperture are retained for PowerBin to combine.
BINNING_APERTURE_MODE = "auto_connected_sn"  # supported: auto_connected_sn, all_good
BINNING_APERTURE_SMOOTH_SIGMA_PIX = 2.0
BINNING_APERTURE_SN_THRESHOLD = 2.0           # DEVELOPMENT DEFAULT; inspect diagnostic
BINNING_APERTURE_DILATE_PIX = 2
BINNING_APERTURE_CENTER_MAX_DISTANCE_PIX = 5.0
BINNING_APERTURE_MIN_PIXELS = 25
BINNING_APERTURE_MAX_RADIUS_ARCSEC = None      # optional explicit outer limit

# PowerBin is mandatory.  A callable capacity is used so a calibrated
# non-additive spatial-covariance law can be inserted later.  The current safe
# baseline does NOT invent such a correction: Script 1 measured spectral
# correlation, not a validated spatial covariance law for coadded spaxels.
POWERBIN_SPATIAL_COVARIANCE_MODE = "none"      # supported: none, log10
POWERBIN_SPATIAL_COVARIANCE_ALPHA = 0.0        # only used for mode="log10"
POWERBIN_REGUL = True
POWERBIN_MAXITER = 50
POWERBIN_VERBOSE = 1

# Transfer the BL-defined membership to the red/RH3 native grid through the two
# celestial WCS solutions.  The current experiment uses matched spatial
# sampling; Script 2 fails rather than silently pretending that strongly
# different pixel scales represent identical physical apertures.
BIN_TRANSFER_MAX_DISTANCE_ARCSEC = 0.25
BIN_TRANSFER_MAX_PIXEL_SCALE_FRACTIONAL_DIFFERENCE = 0.05
BIN_TRANSFER_MIN_ASSIGNED_FRACTION = 0.95

# A wavelength sample in a coadded bin spectrum is retained only when at least
# this fraction of that bin's member spaxels have a Script-1 GOODMASK sample.
BIN_SPECTRUM_MIN_MEMBER_FRACTION = 0.50

# Achieved-S/N QC uses a robust ratio-of-medians estimator rather than the
# older median(flux/uncertainty).  The latter is retained in the output table
# for audit/debugging because it can expose tiny-variance pathologies.  A bin
# with non-positive median continuum has no meaningful positive "achieved S/N",
# so its production-facing S/N is NaN while its signed diagnostic is preserved.
BIN_SN_MIN_GOOD_CHANNELS = 10
BIN_SN_REQUIRE_POSITIVE_CONTINUUM = True
BIN_SN_EXTREME_ABS_WARNING = 1000.0       # QC warning only; never clips data
BIN_SN_ESTIMATOR_DISAGREEMENT_FACTOR = 10.0  # compare robust vs legacy estimator

# Flag bins whose measured BL S/N is substantially below the requested target.
# PowerBin equalizes a continuum proxy, so a modest tolerance is expected.
BINNING_LOW_SN_WARNING_FRACTION = 0.80

# Shared upper color limit for BL/RH3 S/N comparison plots. The scale should be
# derived from the combined distribution from both arms.
SN_PLOT_UPPER_PERCENTILE = 95.0

# =============================================================================
# 10. SCRIPT 3: RH3 LIKELIHOOD CUBES
# =============================================================================

# Science fitting interval, in the REST FRAME and in the template wavelength
# medium.  This is deliberately separate from RH3_SN_REST_RANGE_ANGSTROM:
# Script 2 uses the latter only as a continuum/S/N and spatial-light-weight
# reference window, while Script 3 fits the complete interval below.  For the
# intended RH3 experiment this interval contains the Ca II triplet plus nearby
# metal-line information used in the injection/recovery tests.  THIS 8143-1902
# integration fixture uses an RL cube instead, so the interval below is a broad
# interior RL development window, not the production RH3 science choice.
RH3_FIT_REST_RANGE_ANGSTROM = (7000.0, 8250.0)

# Optional explicit masks. Observed-frame masks are useful for persistent sky /
# telluric residuals; rest-frame masks are useful for target-independent stellar
# or reduction features. IMPORTANT: RH3_MASK_OBSERVED_RANGES_ANGSTROM is interpreted
# in the native SCIENCE wavelength medium of the reduced cube (vacuum for the
# current KCWI products), because Script 3 applies it directly to the observed
# science wavelength array before conversion to the template/rest frame.
#
# For real-data development, use Script 03d to build an externally anchored
# atmospheric mask from empirical pre-ZAP/sky-model spectra and, when available,
# a telluric transmission reference. Use Script 03b recurrence only as QC, then
# test the 03d table with Script 03c before rebuilding the full Script-3 cubes.
#
# Script 3 constructs one fixed good-pixel set per bin and uses that identical set
# for the 1-component control and every 2-component grid state. It never
# state-dependently sigma-clips the spectrum.
RH3_MASK_OBSERVED_RANGES_ANGSTROM = []
RH3_MASK_REST_RANGES_ANGSTROM = []

# Preferred production path for atmospheric masking. Script 03d derives this
# table from empirical pre-ZAP / sky-model spectra and (optionally) an actual
# telluric transmission reference. Script 03b residual recurrence is used only
# as a QC cross-check and does not select the mask wavelengths.
#
# Leave None while diagnosing/testing. After the 03d table passes Script 03c
# selected/full-grid tests, point this at the accepted ECSV table. Relative paths
# are resolved from PROJECT_ROOT. Script 3 validates the table wavelength medium
# and unions these intervals with any explicit RH3_MASK_OBSERVED_RANGES_ANGSTROM.
RH3_ATMOSPHERIC_MASK_FILE = None
# Example after validation:
# RH3_ATMOSPHERIC_MASK_FILE = Path("runs/<script3-run>/validation/03d_atmosphere/products/RH3_03d_atmospheric_mask.ecsv")

# If None, Script 3 adopts the median native log-lambda sampling of the prepared
# RH3 spectrum. An explicit value is allowed for controlled convergence tests.
RH3_VELSCALE_KMS = None
RH3_LOG_REBIN_MIN_VALID_FRACTION = 0.50
RH3_MIN_GOOD_LOG_PIXELS = 50

# Velocity-grid arrays are constructed inclusively from min/max/number of
# points. These are exact profile-likelihood coordinates: pPXF is NOT permitted
# to wander by half a velocity cell. The exact extent/resolution must later pass
# a grid-convergence test.
RH3_VA_MIN_KMS = -300.0
RH3_VA_MAX_KMS = 300.0
RH3_VA_N = 31

RH3_VB_MIN_KMS = -300.0
RH3_VB_MAX_KMS = 300.0
RH3_VB_N = 31

RH3_FA_MIN = 0.10
RH3_FA_MAX = 0.90
RH3_FA_STEP = 0.10

# f_A,RH3 DEFINITION
# -------------------
# Every XSL SSP is independently normalized to unit MEAN stellar flux density
# over RH3_FIT_REST_RANGE_ANGSTROM before the SSP basis is duplicated into
# components A and B. With that common normalization, pPXF's `fraction=f_A`
# constrains the fraction of fitted STELLAR TEMPLATE LIGHT assigned to component
# A over this RH3 passband. It is NOT a stellar-mass fraction, and the additive
# polynomial is a nuisance term that is not included in f_A. The BL analysis
# defines its own passband light fraction, so f_A,RH3 need not equal f_A,BL.
RH3_FRACTION_CONSTRAINT_TOLERANCE = 1.0e-5

# The two component dispersions remain nuisance parameters in every grid state.
# The generous 250 km/s upper bound is intentional: a state that wants an
# implausibly broad component should be exposed and flagged rather than being
# artificially forced against the older 180 km/s simulation bound.
RH3_SIGMA_START_KMS = 60.0
RH3_SIGMA_MIN_KMS = 5.0
RH3_SIGMA_MAX_KMS = 250.0
RH3_SIGMA_BOUNDARY_WARNING_KMS = 2.0

# Single-LOSVD control fit. The control is evaluated on exactly the same log
# pixels, XSL basis, LSF, uncertainty model, and polynomial convention as the
# two-component cube. Its velocity bounds extend slightly beyond the 2-C grid.
RH3_SINGLE_VELOCITY_START_KMS = 0.0
RH3_SINGLE_VELOCITY_MARGIN_KMS = 200.0

# Kinematic continuum treatment adopted from the validated RH3 simulations.
# Additive degree 4 is allowed to absorb modest continuum mismatch; no
# multiplicative polynomial is used in this kinematic stage.
RH3_DEGREE = 4
RH3_MDEGREE = 0

# Use the full XSL SSP grid for RH3 rather than reducing the template library
# purely for speed. Scientific completeness takes priority over runtime.
RH3_USE_FULL_XSL_SSP_GRID = True

# Fits whose chi^2 values enter likelihood calculations must be unregularized.
RH3_REGUL = 0.0

# Templates must extend beyond the science interval far enough for BOTH fitting
# domains: (1) every exact two-component velocity-grid coordinate and (2) the
# genuinely free one-component control velocity bounds. Script 3 computes the
# largest required |V| from those domains, then adds
# RH3_TEMPLATE_PADDING_SIGMA * RH3_SIGMA_MAX_KMS plus a small fixed log-grid
# edge-safety margin. This value therefore controls the LOSVD convolution margin
# only; it is no longer combined with just max(|V_grid|).
RH3_TEMPLATE_PADDING_SIGMA = 4.0

# Script 2 measures spatial coaddition uncertainty from fixed stack replays.
# Script 3 measures a residual multiplier from each bin's exact full-grid best
# fit and applies it once to the saved noise vector and chi-square surface.
# Spectral lag covariance is not modeled; intervals are conditional on the
# diagonal spectral-noise assumption and the scalar calibrations below.

# Restartability: one completed PowerBin is one checkpoint. Interrupted runs keep
# checkpoints for --resume. After ALL final products and the manifest are written
# successfully, delete them to avoid permanently duplicating the likelihood data.
SCRIPT03_DELETE_CHECKPOINTS_ON_SUCCESS = True

# Residual multipliers above and below one are retained without a floor.

# =============================================================================
# 11. SCRIPT 4: GLOBAL XOOKSUUT-STYLE DISK MODEL
# =============================================================================

# Ring spacing defaults to one delivered RH3 PSF FWHM when None.
RING_SPACE_ARCSEC = None
RING_DELTA_FACTOR = 0.5  # delta = 0.5 * ring_space
R_START_FWHM_FACTOR = 1.0

# User-supplied MaNGA measurements for Script 4 initialization. Use consistently
# instrumentally corrected dispersions in km/s. POS/NEG identifies the two sides
# of the signed major axis; both peak dispersions must be positive. The baseline
# approximates the underlying component dispersion, not the blended peak.
# These guide starting curves; they do not constrain the final KCWI amplitudes.
# Fill these before running Script 4; Scripts 1-3 do not use them.
MANGA_SIGMA_PEAK_POS_KMS = 181
MANGA_SIGMA_PEAK_NEG_KMS = 185
MANGA_SIGMA_BASE_KMS = 102

# Positive projected major-axis distances from the adopted galaxy center, in
# arcsec, for the corresponding dispersion peaks. No MaNGA map file is required
# when these reviewed scalar measurements are supplied directly.
R_2SIGMA_POS_INITIAL_ARCSEC = 3.5
R_2SIGMA_NEG_INITIAL_ARCSEC = 3.5

# Always support two radial-extent fits:
#   1. snapped outer 2sigma radius;
#   2. full usable KCWI aperture.
RUN_TWO_SIGMA_EXTENT_MODEL = True
RUN_FULL_APERTURE_MODEL = True

# Script 04 fits nonnegative intrinsic speed magnitudes; A/B senses stay
# opposite. This is a configurable search ceiling, not a physical galaxy limit.
# Increasing it does not expand the saved Script 03 LOS likelihood grid.
SCRIPT04_VROT_MAX_KMS = 400.0
SCRIPT04_DISK_A_ROTATION_SIGN = None  # optional reviewed +1/-1 override

# Measure BOTH candidate PSF profiles, inspect QA, then choose the profile on
# the command line. Use the larger measured axis for the radial-node scale.
SCRIPT04_PSF_STANDARD_CUBES = (
    Path("/Users/maxpiper/KCWI_Data/redux/kr241226_00107_icubed.fits"),
    Path("/Users/maxpiper/KCWI_Data/redux/kr241226_00108_icubed.fits"),
    Path("/Users/maxpiper/KCWI_Data/redux/kr241226_00109_icubed.fits"),
    Path("/Users/maxpiper/KCWI_Data/redux/kr241226_00110_icubed.fits"),
)
SCRIPT04_PSF_OBSERVED_RANGE_ANGSTROM = None  # None: observed RH3 continuum window
SCRIPT04_PSF_CUTOUT_ARCSEC = 5.0
SCRIPT04_PSF_KERNEL_RADIUS_ARCSEC = 8.0
SCRIPT04_PSF_QUADRATURE = 5  # numerical pixel-integration resolution

# Existing PyMorph/q0 information supplies hard inclination bounds. Select
# a catalog HDU after verifying its photometric band; no band is assumed.
# Reviewed explicit bounds/initializer can replace the catalog calculation.
SCRIPT04_PYMORPH_HDU = 2
SCRIPT04_INCLINATION_BOUNDS_DEG = None
SCRIPT04_INCLINATION_INITIAL_DEG = None

# The pilot tests C=lambda*A around 0.002 using speeds in km/s. The final C
# is selected by the user after the 12-fit review; no automatic adoption.
# Vtyp only labels A and lambda; C is kept fixed between radial extents.
SCRIPT04_BASELINE_COEFFICIENT = 0.002
SCRIPT04_VTYP_KMS = 200.0

# Numerical search budgets, NOT extra scientific constraints. Broad population
# exploration is followed by several derivative-free local optimizations.
# Budget/convergence flags are saved; increase these if the fits have not settled.
SCRIPT04_RANDOM_SEED = 20261024
SCRIPT04_POPULATION_FACTOR = 6
SCRIPT04_GLOBAL_ITERATIONS = 80
SCRIPT04_LOCAL_STARTS = 4
SCRIPT04_LOCAL_ITERATIONS = 400
# Continue from the best local state until both velocity ranges settle.
SCRIPT04_POWELL_MAX_RESTARTS = 100
SCRIPT04_POWELL_STABILITY_WINDOW = 4  # consecutive retained best states
SCRIPT04_POWELL_NODE_TOL_KMS = 3.0
SCRIPT04_POWELL_LOS_TOL_KMS = 0.25
# Revisit fits beaten by saved states from the same extent/PSF/node grid.
SCRIPT04_SHARED_REFINEMENT_PASSES = 3  # numerical budget; incomplete checks are flagged
SCRIPT04_OPTIMIZER_TOLERANCE = 1e-5

# Legacy setting retained for old consumers; Script 04 uses the explicit
# reviewed smoothing selection file, and keeps an unpenalized control.
ROTATION_CURVE_SMOOTHNESS_PENALTY = 0.0

# Geometry bounds are expressed as configurable multiples of external/initial
# uncertainties where available. Exact production values should be calibrated.
PA_BOUND_SIGMA = 3.0
CENTER_BOUND_ARCSEC = 1.0       # DEVELOPMENT DEFAULT
VSYS_BOUND_KMS = 100.0          # generous development default
INCLINATION_PRIOR_SIGMA_FACTOR = 2.0

# =============================================================================
# 12. SCRIPT 5: EXACT RH3 SOLUTION / QUALITY CONTROL
# =============================================================================

GRID_EDGE_WARNING_CELLS = 2

# Full Script 05 fraction profile from 0.01 through 0.99.
# MANGA_SIGMA_BASE_KMS supplies both initial dispersions.
RH3_FA_FINE_STEP = 0.01
RH3_FA_FINE_HALF_WIDTH = 0.10  # legacy field from the superseded local scan

# Runtime estimate printing for expensive refinement stages.
PRINT_RUNTIME_ESTIMATES = True

# =============================================================================
# 13. SCRIPT 6: BL TWO-COMPONENT POPULATIONS
# =============================================================================

# Stellar-population likelihood fits remain unregularized. A separate
# regularized SFH visualization may be produced only after the preferred
# kinematic/fraction solution has been established.
BL_REGUL_LIKELIHOOD = 0.0

# Keep polynomial treatment explicit and configurable. Baseline has no additive
# polynomial; multiplicative degree should be validated on mocks.
BL_DEGREE = -1
BL_MDEGREE = 8  # DEVELOPMENT DEFAULT; validate on mocks

FIT_BL_GAS_EMISSION = True

# Script 06 gas seeds use the DAPall row matching this observation and analysis.
# If Plate-IFU is unset, use TARGET_NAME when it is a MaNGA Plate-IFU.
MANGA_PLATEIFU = None
MANGA_DAPTYPE = "HYB10-MILESHC-MASTARSSP"
# Optional manual overrides in km/s. Use the CRD_DAP rest-frame velocity
# convention and an instrument-corrected gas dispersion.
MANGA_GAS_V_SEED_KMS = None
MANGA_GAS_SIGMA_SEED_KMS = None

# Rest-frame filter for the model stellar mass-to-light ratios.
BL_MASS_TO_LIGHT_BAND = "SDSS/g"

# Optional native BL standards for the separate Script 06 PSF QA phase.
BL_PSF_STANDARD_CUBES = (
    Path("/Users/maxpiper/KCWI_Data/redux/kb241226_00082_icubed.fits"),
    Path("/Users/maxpiper/KCWI_Data/redux/kb241226_00083_icubed.fits"),
    Path("/Users/maxpiper/KCWI_Data/redux/kb241226_00084_icubed.fits"),
    Path("/Users/maxpiper/KCWI_Data/redux/kb241226_00085_icubed.fits"),
)
BL_PSF_OBSERVED_RANGE_ANGSTROM = None  # None uses the observed BL reference band.

# Requested fit range and fixed stellar fraction normalization, in the XSL
# rest-frame wavelength medium. Preflight shows the measured usable fit range.
BL_FIT_REST_RANGE_ANGSTROM = (3700.0, 5350.0)
BL_FRACTION_REST_RANGE_ANGSTROM = (4800.0, 5300.0)
BL_LOG_REBIN_MIN_VALID_FRACTION = 0.50
BL_FRACTION_CONSTRAINT_TOLERANCE = 1.0e-5
BL_MASK_OBSERVED_RANGES_ANGSTROM = []
BL_MASK_REST_RANGES_ANGSTROM = []
BL_OPTIONAL_GAS_LINES = []

# MaNGA DR17 pPXF gas search limits relative to the initial gas velocity.
BL_GAS_V_HALF_RANGE_KMS = 2000.0
BL_GAS_SIGMA_MIN_PIXELS = 0.01
BL_GAS_SIGMA_MAX_KMS = 1000.0

RANDOM_SEED = 12345

# =============================================================================
# 14. SCRIPT 7: MONTE CARLO / SYSTEMATIC UNCERTAINTIES
# =============================================================================

# Count accepted draws only. Rejected attempts remain in the draw audit.
SCRIPT07_N_DRAWS = 100
SCRIPT07_MAX_CONSECUTIVE_REJECTIONS = 10
SCRIPT07_RANDOM_SEED = 20261114

# Number of parallel workers. None means choose at runtime / command line.
N_WORKERS = None

# =============================================================================
# 15. DIAGNOSTIC SETTINGS
# =============================================================================

BASIN_DIAGNOSTIC_MASSES = [0.90, 0.95, 0.99, 0.995, 0.999]
SAVE_PLOT_METADATA_JSON = True
SAVE_PER_BIN_DIAGNOSTICS = True

# =============================================================================
# 16. DEVELOPMENT / DEBUGGING
# =============================================================================

OVERWRITE_EXISTING_PRODUCTS = False
FAIL_ON_WARNING = False
