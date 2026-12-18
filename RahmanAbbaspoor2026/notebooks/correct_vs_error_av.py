"""Angular velocity on error vs correct choices, compared within session (Results, trial outcome).

For each session, the mean angular velocity (AV_RMS, choice epoch) of its error trials minus
that of its correct trials. Sessions with fewer than MIN_ERRORS error trials are left out, since
a handful of errors gives an unstable session mean. The differences are then tested against zero
across sessions (one-sample t-test, 95% CI), per animal.

INPUT
  outputs/kinematics/merged_summary_{FN,WI}.csv
OUTPUT
  outputs/stats/correct_vs_error_av_summary.csv      the values quoted in the text
  outputs/stats/correct_vs_error_av_by_session.csv   one row per session, with the exclusions marked

Run from anywhere:  python notebooks/correct_vs_error_av.py

Reconstructed for the R2 deposit: the original script was not kept. Checked against the
published values (W +0.004, p = 0.18, 95% CI -0.002 to +0.010, 28 sessions; F -0.004,
p = 0.25, 95% CI -0.011 to +0.003, 34 sessions).
"""
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import config as C  # noqa: E402

MIN_ERRORS = 10        # error trials a session needs to contribute

per_session, summary = [], []
for a in C.ANIMALS:
    k = pd.read_csv(C.KINEMATICS_CSV[a])
    g = k.groupby(["Date", "Correct"]).AV_RMS.agg(["mean", "size"]).unstack()
    s = pd.DataFrame({
        "animal": a, "animal_label": C.ANIMAL_LABEL[a],
        "n_correct": g[("size", 1)].fillna(0).astype(int),
        "n_error": g[("size", 0)].fillna(0).astype(int),
        "av_correct": g[("mean", 1)], "av_error": g[("mean", 0)],
    })
    s["diff_error_minus_correct"] = s.av_error - s.av_correct
    s["included"] = s.n_error >= MIN_ERRORS
    per_session.append(s.reset_index().rename(columns={"Date": "session"}))

    d = s.loc[s.included, "diff_error_minus_correct"]
    t = stats.ttest_1samp(d, 0)
    lo, hi = stats.t.interval(0.95, len(d) - 1, loc=d.mean(), scale=stats.sem(d))
    summary.append(dict(animal=a, animal_label=C.ANIMAL_LABEL[a], min_errors=MIN_ERRORS,
                        n_sessions=len(d), n_sessions_excluded=int((~s.included).sum()),
                        mean_diff_error_minus_correct=d.mean(), sem=stats.sem(d),
                        ci95_lo=lo, ci95_hi=hi, t=t.statistic, df=len(d) - 1, p_value=t.pvalue))

summary = pd.DataFrame(summary)
print(summary.round(4).to_string(index=False))
C.OUT_STATS.mkdir(parents=True, exist_ok=True)
summary.to_csv(C.OUT_STATS / "correct_vs_error_av_summary.csv", index=False)
pd.concat(per_session, ignore_index=True).to_csv(
    C.OUT_STATS / "correct_vs_error_av_by_session.csv", index=False)
print(f"\nwrote 2 tables to {C.OUT_STATS.relative_to(REPO)}")
