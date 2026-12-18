"""
Every path this pipeline uses.

    data/       the inputs. Nothing here is written by the pipeline.
    outputs/    everything the pipeline produces.

`FN` is monkey **F** and `WI` is monkey **W** throughout; ANIMAL_LABEL
translates.
"""
from pathlib import Path

REPO = Path(__file__).resolve().parent

ANIMALS = ("FN", "WI")
ANIMAL_LABEL = {"FN": "F", "WI": "W"}

# --------------------------------------------------------------------------
# data/ -- the inputs
# --------------------------------------------------------------------------
DATA = REPO / "data"
DATA_BEHAVIOR = DATA / "behavior"
DATA_GROUPED_IMU = DATA / "grouped_imu"

# Trial-by-trial behaviour, one row per screen touch (Fig 2C, 2D, S1 Fig B)
BHV_CSV = {a: DATA_BEHAVIOR / f"{a}_TT_ALL_refined.csv" for a in ANIMALS}

# The per-trial IMU epoch cache, in its ragged form, plus its positional label
# partner. This is what the decoders are trained on.
# Use summary_all_*.csv, NOT all_task_info_*.csv: the latter holds the same
# rows in a different order, so a trial table built from it permutes every
# label and the decoders collapse to chance.
GROUPED_IMU = {a: DATA_GROUPED_IMU / f"grouped_imu_data_{a}.npy" for a in ANIMALS}
SUMMARY_ALL = {a: DATA_GROUPED_IMU / f"summary_all_{a}.csv" for a in ANIMALS}

# The six channels each block carries, in the order they sit in it. Column 0
# of a block is a unix timestamp; these follow.
IMU_CHANNELS = ("AVX", "AVY", "AVZ", "LAX", "LAY", "LAZ")

# State-space learning-curve fits behind Fig 2A/2B, and their flattened export.
# These come out of a MATLAB EM fit whose helper functions are not vendored, so
# no step here rebuilds them: they are inputs, like the behaviour tables.
PERF_TABLE_MAT = {a: DATA_BEHAVIOR / f"PerformanceTable_{a}.mat" for a in ANIMALS}
LEARNING_POINTS_CSV = {a: DATA_BEHAVIOR / f"learning_points_{a}.csv" for a in ANIMALS}
LEARNING_CURVES_CSV = {a: DATA_BEHAVIOR / f"learning_curves_{a}.csv" for a in ANIMALS}

# --------------------------------------------------------------------------
# outputs/ -- what the pipeline produces
#
# The two *_FULL directories hold what the trainers write; the notebooks read
# only the reductions of them that pipeline/03_reduce_outputs.py builds.
# --------------------------------------------------------------------------
OUT = REPO / "outputs"

# Per-trial kinematic summary + task variables (Fig 5, the GLM, Fig 2D's test)
KINEMATICS = OUT / "kinematics"
KINEMATICS_CSV = {a: KINEMATICS / f"merged_summary_{a}.csv" for a in ANIMALS}

# LSTM cross-validation results (Fig 3C, 3E, 3F)
DECODE_TARGETS = ("TouchedStimPos", "physical_screen", "SQelement", "Domain", "Correct")
DECODING_FULL = OUT / "decoding_full"
DECODING = OUT / "decoding"
DECODE_PKL = {t: DECODING / f"cv_results_{t}_256_slim.pkl" for t in DECODE_TARGETS}

# LSTM latent states, reduced to the timepoints the figures use (Fig 3D, Fig 4)
LATENT_FULL = OUT / "latent_full"
LATENT = OUT / "latent"
LATENT_NPZ = LATENT / "hidden_states_reduced.npz"
LATENT_META = LATENT / "hidden_states_metadata.csv"

# Where the figure code writes
OUT_FIG = OUT / "figures"
OUT_STATS = OUT / "stats"
OUT_SUPP = OUT / "supplementary"

# Derived intermediates, regenerated on demand and never shipped.
OUT_CACHE = OUT / "cache"

# Created on demand. data/ must already be there; silently creating an empty
# directory for it would turn a missing bundle into a confusing downstream
# error instead of an obvious one.
for _d in (KINEMATICS, LATENT, DECODING, DECODING_FULL):
    _d.mkdir(parents=True, exist_ok=True)
if not DATA.is_dir():
    raise FileNotFoundError(f"expected the data bundle at {DATA}")

# --------------------------------------------------------------------------
# Analysis constants
# --------------------------------------------------------------------------
# Chance level, by number of categories
CHANCE = {
    "TouchedStimPos": 1 / 4,     # 4 quadrants
    "physical_screen": 1 / 8,    # 8 physical screens
    "SQelement": 1 / 4,          # 4 sequence positions
    "Domain": 1 / 2,             # 2 corners (Recent / Remote)
    "Correct": 1 / 2,            # correct / incorrect
}

TARGET_LABEL = {
    "TouchedStimPos": "Selected quadrant",
    "physical_screen": "Screen identity",
    "SQelement": "Sequence position",
    "Domain": "Corner",
    "Correct": "Trial outcome",
}

# --------------------------------------------------------------------------
# Touchscreen geometry and sequence layout (S5 Fig)
# --------------------------------------------------------------------------
# (x, y) of TouchedStimPos -> the quadrant labels used everywhere in the repo.
QUADRANT_OF_POS = {(7, 10): "Q1", (7, -10): "Q2", (-7, 10): "Q3", (-7, -10): "Q4"}

# Computation order. Never reorder: tables, tests and CSVs all follow it.
QUADRANTS = ("Q1", "Q2", "Q3", "Q4")

# Where each quadrant label sits on the screen. x is unambiguous (+7 right, -7
# left); the y sign is a screen convention, and Q3 being bottom-left fixes it as
# y+ = DOWN. Flip these four strings if that is ever shown to be the other way
# round - nothing else depends on it.
QUADRANT_SCREEN_POS = {"Q1": "top-right", "Q2": "bottom-right",
                       "Q3": "top-left", "Q4": "bottom-left"}

# Display order only, so panels can be relabelled downstream without touching
# any table. Figures are drawn Q1, Q2, Q4, Q3.
QUADRANT_PLOT_ORDER = ("Q1", "Q2", "Q4", "Q3")

# Screens {1,2,5,6} form corner A, {3,4,7,8} corner B. The four alternatives on
# a trial are that trial's own elements, so an error can only ever be another
# element of the same corner.
CORNER_A_SCREENS = (1, 2, 5, 6)

# Ordinal position within a four-element sequence.
SQ_POSITIONS = (1, 2, 3, 4)

# How many errors a session needs before it contributes to a cell. Below this a
# session can only produce fractions in fifths or coarser.
MIN_ERRORS_PER_CELL = 5
MIN_ERRORS_PER_SCREEN = 5

# Every trial is resampled to this many points before it reaches the network.
SEQ_LEN = 256

# Timepoints retained in the reduced latent bundle. Fig 4 fits samples 0-24;
# Fig 3D uses the first and the last sample.
LATENT_EARLY_N = 25
LATENT_KEEP_LAST = True

# Principal components retained for the full 256-sample time course, used by
# the real-time (unwarped) supplementary analyses, which need every timepoint
# rather than every hidden unit.
LATENT_N_PCS = 10

# Sampling step of the real-time (unwarped) latent grid, in seconds. The warped
# epoch is 256 samples of a trial-length-dependent duration; unwarping puts
# every trial back on this common real-time grid. Every S2 Fig latency is
# quantised to it.
UNWARP_DT = 0.025
