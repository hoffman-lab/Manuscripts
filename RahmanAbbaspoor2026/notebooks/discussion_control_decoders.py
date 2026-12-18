"""Control decoders quoted in the Discussion: what else the head signal carries besides the
selected quadrant.

Screen identity is fixed by corner and ordinal step (corner A = screens 1, 2, 5, 6; corner B =
3, 4, 7, 8; one screen per step in each corner), so "screen with the step held constant" is a
two-way corner decode.

  1. Screen with ordinal step and touched quadrant held constant: one classifier per
     step x quadrant cell decodes the corner; the out-of-fold predictions of all cells are
     pooled into one balanced accuracy, against a shuffled-label control.
  2. Screen within a single ordinal step: the corner, decoded separately at each step.
  3. Ordinal step across the enclosure: a 4-way step classifier trained on one corner's trials
     is tested on held-out sessions at the same corner (within) and at the other corner
     (cross). "Retained" is the share of the within-corner performance above the
     label-shuffled null that survives the transfer: (cross - null) / (within - null).

Readout, as for S2 Table: standardised logistic regression; 5-fold cross-validation with whole
sessions held out (StratifiedGroupKFold, seed 0), per animal. Features: the 24 per-trial summary
statistics of the choice epoch in summary_all (mean, SD, mean |x| and SD of |x| of each of the
six IMU channels). Shuffled controls permute the training labels and are averaged over
N_SHUFFLES permutations.

INPUT
  data/grouped_imu/summary_all_{FN,WI}.csv
OUTPUT
  outputs/stats/discussion_screen_given_step_quadrant.csv   analysis 1
  outputs/stats/discussion_screen_within_step.csv           analysis 2
  outputs/stats/discussion_step_across_corners.csv          analysis 3

Run from anywhere:  python notebooks/discussion_control_decoders.py

Written for the R2 deposit. The script behind the R1 Discussion numbers was not kept; this
re-implementation approximates analyses 1 and 2 (within about 0.02) but not analysis 3, so the
Discussion quotes the values written here.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import config as C  # noqa: E402

warnings.filterwarnings("ignore", category=UserWarning)   # folds with a rare class

SEED = 0
N_FOLDS = 5
N_SHUFFLES = 20
FEATURES = [f"{stat}_{ch}" for stat in ("Mean", "Std", "Abs_Mean", "Abs_Std")
            for ch in C.IMU_CHANNELS]


def readout():
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=4000))


def folds(X, y, groups):
    return StratifiedGroupKFold(N_FOLDS, shuffle=True, random_state=SEED).split(X, y, groups)


def load(animal):
    d = pd.read_csv(C.SUMMARY_ALL[animal])
    d = d[np.isfinite(d[FEATURES]).all(axis=1)].reset_index(drop=True)
    d["corner"] = np.where(d["Screen"].isin(C.CORNER_A_SCREENS), "A", "B")
    return d


def out_of_fold(X, y, groups, rng=None):
    """Out-of-fold predictions, sessions held out; rng given = train on shuffled labels."""
    yhat = np.empty(len(y), dtype=object)
    for tr, te in folds(X, y, groups):
        ytr = y[tr] if rng is None else rng.permutation(y[tr])
        yhat[te] = readout().fit(X[tr], ytr).predict(X[te])
    return yhat


def screen_given_step_quadrant(d):
    """Analysis 1: corner within each step x quadrant cell, cells pooled."""
    X, y, g = d[FEATURES].to_numpy(float), d["corner"].to_numpy(), d["Date"].to_numpy()
    cells = (d["SQelement"].astype(str) + "_" + d["TouchedStimPos"]).to_numpy()
    usable = [c for c in np.unique(cells)
              if d.loc[cells == c, "corner"].nunique() == 2
              and d.loc[cells == c, "Date"].nunique() >= N_FOLDS]
    rows = np.flatnonzero(np.isin(cells, usable))

    def score(rng):
        yhat = np.empty(len(y), dtype=object)
        for c in usable:
            m = np.flatnonzero(cells == c)
            yhat[m] = out_of_fold(X[m], y[m], g[m], rng)
        return balanced_accuracy_score(y[rows], yhat[rows].astype(str))

    rng = np.random.default_rng(SEED)
    null = [score(rng) for _ in range(N_SHUFFLES)]
    return dict(n_trials=len(rows), n_cells=len(usable), n_sessions=d["Date"].nunique(),
                balanced_accuracy=score(None), shuffled_mean=np.mean(null),
                shuffled_sd=np.std(null, ddof=1), n_shuffles=N_SHUFFLES, chance=0.5)


def screen_within_step(d):
    """Analysis 2: corner at each ordinal step."""
    out = []
    rng = np.random.default_rng(SEED)
    for sq in C.SQ_POSITIONS:
        s = d[d["SQelement"] == sq]
        X, y, g = s[FEATURES].to_numpy(float), s["corner"].to_numpy(), s["Date"].to_numpy()
        null = [balanced_accuracy_score(y, out_of_fold(X, y, g, rng).astype(str))
                for _ in range(N_SHUFFLES)]
        out.append(dict(SQelement=sq, n_trials=len(s),
                        balanced_accuracy=balanced_accuracy_score(
                            y, out_of_fold(X, y, g).astype(str)),
                        shuffled_mean=np.mean(null), shuffled_sd=np.std(null, ddof=1),
                        n_shuffles=N_SHUFFLES, chance=0.5))
    return out


def step_across_corners(d):
    """Analysis 3: 4-way ordinal step, trained at one corner, tested at both."""
    X, y = d[FEATURES].to_numpy(float), d["SQelement"].to_numpy()
    g, corner = d["Date"].to_numpy(), d["corner"].to_numpy()

    def run(rng):
        pred = {k: ([], []) for k in ("A->A", "B->B", "A->B", "B->A")}
        for tr, te in folds(X, y, g):
            for src in ("A", "B"):
                trs = tr[corner[tr] == src]
                ytr = y[trs] if rng is None else rng.permutation(y[trs])
                model = readout().fit(X[trs], ytr)
                for tgt in ("A", "B"):
                    tes = te[corner[te] == tgt]
                    pred[f"{src}->{tgt}"][0].append(y[tes])
                    pred[f"{src}->{tgt}"][1].append(model.predict(X[tes]))

        def ba(*keys):
            yt = np.concatenate([a for k in keys for a in pred[k][0]])
            yp = np.concatenate([b for k in keys for b in pred[k][1]])
            return balanced_accuracy_score(yt, yp)
        return dict(within_A=ba("A->A"), within_B=ba("B->B"), within=ba("A->A", "B->B"),
                    cross_A_to_B=ba("A->B"), cross_B_to_A=ba("B->A"), cross=ba("A->B", "B->A"))

    real = run(None)
    rng = np.random.default_rng(SEED)
    null = [run(rng) for _ in range(N_SHUFFLES)]
    null_cross = np.mean([n["cross"] for n in null])
    null_within = np.mean([n["within"] for n in null])
    return dict(n_trials=len(d), **real, shuffled_cross_mean=null_cross,
                shuffled_within_mean=null_within,
                retained_above_null=(real["cross"] - null_cross) / (real["within"] - null_cross),
                n_shuffles=N_SHUFFLES, chance=0.25)


def main():
    a1, a2, a3 = [], [], []
    for animal in C.ANIMALS:
        d = load(animal)
        tag = dict(animal=animal, animal_label=C.ANIMAL_LABEL[animal])
        a1.append({**tag, **screen_given_step_quadrant(d)})
        a2 += [{**tag, **r} for r in screen_within_step(d)]
        a3.append({**tag, **step_across_corners(d)})
    a1, a2, a3 = pd.DataFrame(a1), pd.DataFrame(a2), pd.DataFrame(a3)

    pd.set_option("display.width", 200)
    print("1. Screen with ordinal step and touched quadrant held constant (balanced accuracy)")
    print(a1[["animal_label", "n_trials", "n_cells", "balanced_accuracy", "shuffled_mean"]]
          .round(3).to_string(index=False))
    print("\n2. Screen within a single ordinal step (balanced accuracy)")
    print(a2.pivot(index="animal_label", columns="SQelement", values="balanced_accuracy")
          .round(3).to_string())
    print("\n3. Ordinal step across corners (balanced accuracy, chance 0.25)")
    print(a3[["animal_label", "within", "cross", "shuffled_cross_mean", "retained_above_null"]]
          .round(3).to_string(index=False))

    C.OUT_STATS.mkdir(parents=True, exist_ok=True)
    a1.to_csv(C.OUT_STATS / "discussion_screen_given_step_quadrant.csv", index=False)
    a2.to_csv(C.OUT_STATS / "discussion_screen_within_step.csv", index=False)
    a3.to_csv(C.OUT_STATS / "discussion_step_across_corners.csv", index=False)
    print(f"\nwrote 3 tables to {C.OUT_STATS.relative_to(REPO)}")


if __name__ == "__main__":
    main()
