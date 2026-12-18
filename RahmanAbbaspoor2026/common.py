"""
Shared loaders, plotting style and small helpers.

Both `notebooks/` and `pipeline/` import this.
"""
import pathlib
import pickle
import hashlib
import os
import shutil
import sys
from pathlib import Path

import matplotlib as mpl
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import config as C  # noqa: E402


# --------------------------------------------------------------------------
# Figure style and reproducible output
# --------------------------------------------------------------------------
# Applied at import so every script writes reproducible SVGs whether or not it
# calls set_style(). Without a fixed salt matplotlib names SVG elements
# differently on every run, so re-rendering an unchanged figure produces a
# large but meaningless diff. Blanking the creation date is the other half.
mpl.rcParams["svg.hashsalt"] = "plos-biology-2026"
SVG_METADATA = {"Date": None}

# Quadrant colours for the latent-space clusters (Fig 3D, Fig 4, S3 Fig).
# Q1 and Q2 are the light and dark greens, Q3 and Q4 the light and dark
# purples. Take the mapping from here and nowhere else: re-deriving it from
# the notebooks' positional colour list resolves against trial order and
# gives the purples backwards.
QUADRANT_COLORS = {"Q1": "#77dd77", "Q2": "#006400", "Q3": "#bd8ad0", "Q4": "#840884"}


def set_style(font_size=24):
    """Text stays as text in the SVG; Type-42 fonts in PDF."""
    mpl.rcParams.update({
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "font.family": "Arial",
        "font.size": font_size,
        "lines.antialiased": True,
        "patch.antialiased": True,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    })


def save_svg(fig, path):
    """Write one figure as a reproducible SVG to an explicit path."""
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="svg", bbox_inches="tight", metadata=SVG_METADATA)
    print(f"    wrote {path.relative_to(C.REPO)}")
    return path


def savefig(fig, name, subdir=None, formats=("svg",)):
    """Save into the active figures directory, returning the paths written."""
    out = C.OUT_FIG if subdir is None else C.OUT_FIG / subdir
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for fmt in formats:
        p = out / f"{name}.{fmt}"
        meta = SVG_METADATA if fmt in ("svg", "pdf") else None
        fig.savefig(p, format=fmt, bbox_inches="tight", metadata=meta)
        paths.append(p)
        print(f"    wrote {p.relative_to(C.REPO)}")
    return paths


def save_source_data(df, name, subdir=None):
    """Write the numerical values behind a panel to the active stats directory."""
    out = C.OUT_STATS if subdir is None else C.OUT_STATS / subdir
    out.mkdir(parents=True, exist_ok=True)
    p = out / f"{name}.csv"
    df.to_csv(p, index=False)
    print(f"    wrote {p.relative_to(C.REPO)}  ({len(df)} rows)")
    return p


def panel_letter(ax, letter, size=28, x=-0.12, y=1.06):
    """Bold panel letter in axes coordinates."""
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=size,
            fontweight="bold", va="bottom", ha="right")


def banner(title):
    print(f"\n{'=' * 72}\n{title}\n{'=' * 72}")


def source_banner():
    """The directories everything below reads and writes."""
    print(f"  inputs   {C.LATENT.relative_to(C.REPO)}, "
          f"{C.DECODING.relative_to(C.REPO)}, {C.KINEMATICS.relative_to(C.REPO)}")
    print(f"  outputs  {C.OUT_FIG.relative_to(C.REPO)}, "
          f"{C.OUT_STATS.relative_to(C.REPO)}")


def find_matlab():
    """MATLAB on PATH, else the newest R20xx under Program Files, else None."""
    exe = shutil.which("matlab")
    if exe:
        return exe
    for base in (Path(r"C:/Program Files/MATLAB"), Path(r"C:/Program Files (x86)/MATLAB")):
        if base.is_dir():
            for v in sorted((p for p in base.iterdir() if p.is_dir()), reverse=True):
                cand = v / "bin" / "matlab.exe"
                if cand.exists():
                    return str(cand)
    return None


# --------------------------------------------------------------------------
# Loaders -- raw inputs (data/)
# --------------------------------------------------------------------------
def load_behavior(animal):
    """Trial-by-trial behaviour table (one row per screen touch)."""
    return pd.read_csv(C.BHV_CSV[animal])


class TrialIMU:
    """
    Per-trial IMU for one animal, over the epoch cache in data/grouped_imu/.

        imu = load_trial_imu("FN")
        t, x = imu[0]              # (n_samples,), (n_samples, 6)
        imu.index.head()           # Date / TrialNum / SQelement per trial
        imu.warped(0)              # (256, 6), the decoder's input

    Trials are held as one ragged object array, so the whole animal is in
    memory (1.6 GB for F) for as long as this object lives. Let it go out of
    scope between animals rather than holding both.
    """

    def __init__(self, animal, blocks, index):
        self.animal = animal
        self.blocks = blocks          # object array of (n_samples, 7) float64
        self.index = index            # one row per block, in block order
        self.channels = list(C.IMU_CHANNELS)

    def __len__(self):
        return len(self.blocks)

    def __getitem__(self, i):
        # Column 0 is an absolute unix timestamp and the six channels follow.
        # Subtracting the trial's own first stamp gives seconds since onset.
        b = np.asarray(self.blocks[i])
        return b[:, 0] - b[0, 0], b[:, 1:7]

    def t0(self, i):
        """Unix seconds at this trial's first sample."""
        return float(np.asarray(self.blocks[i])[0, 0])

    def duration(self, i):
        t, _ = self[i]
        return float(t[-1])

    def warped(self, i, n=None):
        """Time-normalise one trial to `n` samples (see `warp_trial`)."""
        _, x = self[i]
        return warp_trial(x, n if n is not None else C.SEQ_LEN)


def load_trial_imu(animal):
    """
    Per-trial IMU and its task variables, from data/grouped_imu/.

    The index is summary_all_<animal>.csv, the positional label partner of the
    epoch cache, with `n_samples`, `t0_unix_s` and `duration_s` derived from
    the blocks so callers need not reach into them.
    """
    blocks, index = load_grouped_imu(animal)
    index = index.copy()
    first = np.array([np.asarray(b)[0, 0] for b in blocks], dtype=float)
    last = np.array([np.asarray(b)[-1, 0] for b in blocks], dtype=float)
    index["n_samples"] = [len(b) for b in blocks]
    index["t0_unix_s"] = first
    index["duration_s"] = last - first
    return TrialIMU(animal, blocks, index)


def load_grouped_imu(animal):
    """
    The per-trial IMU epoch cache in its original ragged form, with the
    positional label table that partners it.

    Returns (blocks, summary): `blocks` is an object array of (n_samples, 7)
    float blocks -- TimeStamp followed by the six channels -- and `summary` is
    one row per block, in block order. Loading pulls the whole array into
    memory (1.6 GB for F); `load_trial_imu` wraps this with the per-trial
    accessors most callers want.
    """
    path = C.GROUPED_IMU[animal]
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. data/grouped_imu/ is part of the data bundle; "
            f"check it out with `git lfs pull`.")
    blocks = np.load(path, allow_pickle=True)
    summary = pd.read_csv(C.SUMMARY_ALL[animal])
    if len(blocks) != len(summary):
        raise ValueError(f"{animal}: {len(blocks)} IMU blocks but "
                         f"{len(summary)} summary rows -- these must be "
                         f"positional partners")
    return blocks, summary


def warp_trial(x, n):
    """
    Time-normalise one (n_samples, n_channels) trial to `n` samples by linear
    interpolation. This is the transform applied before anything reaches the
    network.
    """
    from scipy.interpolate import interp1d
    x = np.asarray(x)
    if x.shape[0] == n:
        return x.astype(np.float64)
    old = np.linspace(0, 1, x.shape[0])
    new = np.linspace(0, 1, n)
    out = np.empty((n, x.shape[1]))
    for c in range(x.shape[1]):
        out[:, c] = interp1d(old, x[:, c].astype(np.float64), kind="linear",
                             fill_value="extrapolate")(new)
    return out


def load_warped_imu(animal=None, target_length=None):
    """
    Every trial resampled to a common length -- the decoders' input tensor.

    Returns (X, table) with X of shape (n_trials, target_length, 6) and one
    table row per trial, carrying the task variables and an `animal` column.
    """
    n = target_length if target_length is not None else C.SEQ_LEN
    animals = [animal] if animal is not None else list(C.ANIMALS)

    blocks_out, rows = [], []
    for a in animals:
        blocks, table = load_grouped_imu(a)
        table = table.copy()
        for b in blocks:
            # column 0 is TimeStamp; the six channels follow
            blocks_out.append(warp_trial(np.asarray(b)[:, 1:], n))
        # Both spellings, deliberately. `animal` is this repository's
        # convention; `Animal` is the lab table's, and trainer.py::train_cv
        # tests for it by name to stratify folds jointly by target and animal.
        # With only the lowercase name present that test silently fails and the
        # folds degrade to target-only stratification.
        table["animal"] = a
        table["Animal"] = a
        rows.append(table)

    X = np.stack(blocks_out).astype(np.float32)
    table = pd.concat(rows, ignore_index=True)
    if len(X) != len(table):
        raise ValueError(f"{len(X)} warped trials but {len(table)} table rows")
    return X, table


# --------------------------------------------------------------------------
# Loaders -- what the pipeline produced
# --------------------------------------------------------------------------
def load_cv(target):
    """Slimmed cross-validation results for one decoding target."""
    path = C.DECODE_PKL[target]
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. Train and stage first:\n"
            f"    python pipeline/02_train_lstm_cv.py\n"
            f"    python pipeline/03_reduce_outputs.py")
    with open(path, "rb") as f:
        return pickle.load(f)


def load_kinematics(animal=None):
    """
    Per-trial kinematic summary merged with task variables.

    animal=None concatenates both animals and adds an `animal` column.
    """
    animals = [animal] if animal is not None else list(C.ANIMALS)
    parts = []
    for a in animals:
        d = pd.read_csv(C.KINEMATICS_CSV[a])
        d["animal"] = a
        parts.append(d)
    df = pd.concat(parts, ignore_index=True)
    # The staged CSVs carry LAX_RMS; the GLM calls it LA_RMS.
    if "LAX_RMS" in df.columns and "LA_RMS" not in df.columns:
        df = df.rename(columns={"LAX_RMS": "LA_RMS"})
    return df


def load_latent():
    """
    Reduced LSTM latent states plus their trial metadata.

    Returns (arrays, metadata) where arrays has keys
      early : (n_trials, 25, 128)      first 25 samples of the choice epoch
      first : (n_trials, 128)          sample 0, choice-epoch onset
      last  : (n_trials, 128)          the final sample, the selection
      pcs   : (n_trials, 256, 10)      the whole time course in PC space
    """
    z = np.load(C.LATENT_NPZ)
    if "first" in z.files:
        first, last = z["first"], z["last"]
    else:
        # stage_rerun writes the two endpoints stacked, in the layout
        # hidden_states[:, [0, -1], :] produces.
        hs = z["hidden_states"]
        first, last = hs[:, 0, :], hs[:, -1, :]
    arrays = {"early": z["early"], "first": first, "last": last,
              "n_time_original": int(z["n_time_original"][0])}
    if "pcs" in z.files:
        arrays["pcs"] = z["pcs"]
        arrays["pcs_explained_variance_ratio"] = z["pcs_explained_variance_ratio"]
    meta = pd.read_csv(C.LATENT_META)
    assert len(meta) == arrays["early"].shape[0], "latent/metadata length mismatch"
    return arrays, meta


# --------------------------------------------------------------------------
# The real-time (unwarped) latent tensor
#
# Every trial reaches the network resampled to 256 samples, so sample index is
# a fraction of that trial's own duration, not a time. These helpers put the
# states back on a common real-time grid, which is what the supplementary
# latency analyses need.
# --------------------------------------------------------------------------
def unwarp(pcs, rt, seconds, anchor="onset"):
    """
    Latent states at real elapsed times.

    pcs     (n_trials, n_time, n_pcs) the warped time course
    rt      (n_trials,)               each trial's real duration, seconds
    seconds (n_grid,)                 the times wanted
    anchor  "onset"    -- seconds measured forward from choice-epoch onset
            "to_touch" -- seconds measured backward from the selection touch,
                          so the grid is negative and 0 is the touch

    Returns (states, valid): states is (n_trials, n_grid, n_pcs) linearly
    interpolated between the two bracketing warped samples, and valid is
    (n_trials, n_grid) False wherever the requested time falls outside that
    trial's own duration.
    """
    s = np.atleast_1d(np.asarray(seconds, dtype=float))
    rt = np.asarray(rt, dtype=float)
    n_time = pcs.shape[1]

    elapsed = s[None, :] if anchor == "onset" else rt[:, None] + s[None, :]
    frac = elapsed / rt[:, None]
    valid = (frac >= 0.0) & (frac <= 1.0)

    pos = np.clip(frac * (n_time - 1), 0.0, n_time - 1)
    i0 = np.floor(pos).astype(int)
    i1 = np.minimum(i0 + 1, n_time - 1)
    w = (pos - i0)[..., None]
    rows = np.arange(len(pcs))[:, None]
    return (1 - w) * pcs[rows, i0] + w * pcs[rows, i1], valid


# Grid spacing of the real-time tensor, in seconds. Every latency the
# supplementary emergence analysis reports is quantised to this, so changing it
# changes every number in that figure.
UNWARP_DT = C.UNWARP_DT
UNWARP_SPAN = {"to_touch": (-2.0, 0.0), "onset": (0.0, 2.0)}


def _unwarp_cache(anchor):
    return C.OUT_CACHE / f"latent_unwarped_{anchor}.npz"


def _latent_fingerprint(pcs):
    """
    Cheap content hash of the latent states, for cache invalidation.

    The cache key carries the anchor but says nothing about WHICH model
    produced the states, and the validity check below compares only
    the trial count and the time grid -- both of which are identical across
    retrains. Without this, re-running the pipeline at a different seed
    silently reuses the previous seed's unwarped tensor: same 7,139 trials,
    same grid, different model. Measured on a strided sample so it stays cheap
    on a (7139, 256, 10) array.
    """
    step = max(1, pcs.shape[0] // 64)
    sample = np.ascontiguousarray(pcs[::step])
    h = hashlib.sha256(sample.tobytes())
    h.update(str(pcs.shape).encode())
    return np.frombuffer(h.digest()[:8], dtype=np.int64)


def build_unwarped_latent(anchor="to_touch", force=False):
    """
    Build and cache the real-time latent tensor.

    Trials are merged against the kinematic table for their true duration; any
    trial without one is dropped. States outside a trial's own duration are
    NaN. The result is cached under outputs/cache/ and rebuilt whenever the
    trial set changes.
    """
    cache = _unwarp_cache(anchor)
    arrays, meta = load_latent()
    pcs = arrays["pcs"]

    keys = ["Date", "TrialNum", "SQelement", "Animal"]
    kin = load_kinematics()[["Date", "TrialNum", "SQelement", "animal", "Duration"]]
    kin = kin.rename(columns={"animal": "Animal"}).drop_duplicates(subset=keys)
    meta = meta.copy()
    meta["_row"] = np.arange(len(meta))
    # Take Duration from the kinematic table, always. The original tree's
    # latent metadata has 26 columns and no Duration, but a re-run's has 54
    # and does, so merging without this drops both into Duration_x/Duration_y
    # and every lookup below raises KeyError. Dropping it first makes the
    # loader indifferent to which metadata shape it is handed.
    m = meta.drop(columns=["Duration"], errors="ignore").merge(
        kin, on=keys, how="left")
    m = m[m["Duration"].notna() & (m["Duration"] > 0)].reset_index(drop=True)
    rows = m.pop("_row").to_numpy()

    lo, hi = UNWARP_SPAN[anchor]
    grid = np.arange(lo, hi + 1e-9, UNWARP_DT)

    fingerprint = _latent_fingerprint(pcs)
    if cache.exists() and not force:
        z = np.load(cache, allow_pickle=False)
        if (z["traj"].shape[0] == len(m) and len(z["grid"]) == len(grid)
                and np.allclose(z["grid"], grid)
                and "latent_fingerprint" in z.files
                and np.array_equal(z["latent_fingerprint"], fingerprint)):
            return z["traj"], z["grid"], pd.read_csv(
                cache.with_suffix(".meta.csv"))

    traj, valid = unwarp(pcs[rows], m["Duration"].to_numpy(dtype=float),
                         grid, anchor=anchor)
    traj = np.where(valid[..., None], traj, np.nan).astype(np.float32)

    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache, traj=traj, grid=grid,
                        latent_fingerprint=fingerprint)
    m.to_csv(cache.with_suffix(".meta.csv"), index=False)
    print(f"    built {cache.relative_to(C.REPO)}  "
          f"{traj.shape} over {grid[0]:+.2f}..{grid[-1]:+.2f} s at "
          f"{UNWARP_DT * 1000:.0f} ms")
    return traj, grid, m


def load_unwarped_latent(anchor="to_touch"):
    """The real-time latent tensor, built on first use and cached."""
    return build_unwarped_latent(anchor)


# --------------------------------------------------------------------------
# Stats helpers
# --------------------------------------------------------------------------
def sigstar(p):
    if p is None or not np.isfinite(p):
        return ""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


def per_class_accuracy(y_true, y_pred):
    """Recall for each class present in y_true, in sorted class order."""
    classes = np.unique(y_true)
    return classes, np.array([np.mean(y_pred[y_true == c] == c) for c in classes])


def worst_category_accuracy(cv):
    """Per-fold minimum per-class recall -- the statistic plotted in Fig 3C."""
    out = []
    for fold in cv["fold_results"]:
        _, accs = per_class_accuracy(np.asarray(fold["labels"]),
                                     np.asarray(fold["predictions"]))
        out.append(np.nanmin(accs))
    return np.array(out)


def worst_category_f1(cv):
    """Per-fold minimum per-class F1."""
    from sklearn.metrics import f1_score
    return np.array([np.min(f1_score(np.asarray(f["labels"]),
                                     np.asarray(f["predictions"]),
                                     average=None, zero_division=0))
                     for f in cv["fold_results"]])


def pooled_accuracy(cv):
    """Accuracy over all held-out predictions pooled, not the mean of folds."""
    y = np.concatenate([np.asarray(f["labels"]) for f in cv["fold_results"]])
    p = np.concatenate([np.asarray(f["predictions"]) for f in cv["fold_results"]])
    return float(np.mean(y == p))


def pooled_confusion(cv, normalize="true"):
    """
    Confusion matrix summed over folds.

    normalize="true" divides by row sums (recall), which is how Fig 3E and
    3F are drawn; "pred" divides by column sums.
    """
    cm = np.sum([np.asarray(f["confusion_matrix"]) for f in cv["fold_results"]], axis=0)
    if normalize == "true":
        denom = cm.sum(axis=1, keepdims=True)
    elif normalize == "pred":
        denom = cm.sum(axis=0, keepdims=True)
    else:
        return cm.astype(float)
    denom = np.where(denom == 0, 1, denom)
    return cm / denom
