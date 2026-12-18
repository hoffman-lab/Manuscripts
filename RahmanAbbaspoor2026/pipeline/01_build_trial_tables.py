"""
Step 1 -- trial tables and per-trial kinematic summaries.

Walks every trial in data/grouped_imu/, computes the per-trial channel statistics
the GLM and Figure 5 use (RMS, means, magnitudes), joins them to that trial's
task variables, and writes merged_summary_<animal>.csv to
outputs/kinematics/.

Rewrites outputs/kinematics/ in place on every run.

    python pipeline/01_build_trial_tables.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common as K
import config as C

IDX_COLUMNS = ["Date", "TrialNum", "SQelement", "Screen", "Correct", "Domain",
               "CueContexSet", "TouchedStimPos", "TouchedStimID", "duration_s"]


def build_summary(animal):
    """Per-trial channel statistics joined to that trial's task variables."""
    imu = K.load_trial_imu(animal)
    channels = list(C.IMU_CHANNELS)

    rows = []
    for i in range(len(imu)):
        _, x = imu[i]
        trial = pd.DataFrame(x, columns=channels)
        mean_v, std_v = trial.mean(), trial.std()
        abs_mean_v, abs_std_v = trial.abs().mean(), trial.abs().std()
        # Mean per-sample vector magnitude, not sqrt(mean(square)),
        # despite the _RMS column names.
        av_rms = np.sqrt((trial[["AVX", "AVY", "AVZ"]] ** 2).sum(axis=1)).mean()
        la_rms = np.sqrt((trial[["LAX", "LAY", "LAZ"]] ** 2).sum(axis=1)).mean()

        row = {f"Mean_{c}": mean_v[c] for c in channels}
        row.update({f"Std_{c}": std_v[c] for c in channels})
        row.update({f"Abs_Mean_{c}": abs_mean_v[c] for c in channels})
        row.update({f"Abs_Std_{c}": abs_std_v[c] for c in channels})
        row["AV_RMS"] = av_rms
        row["LAX_RMS"] = la_rms
        rows.append(row)

    idx = (imu.index[IDX_COLUMNS].rename(columns={"duration_s": "Duration"})
           .reset_index(drop=True))
    merged = pd.concat([idx, pd.DataFrame(rows)], axis=1)

    _, inv = np.unique(merged["Date"], return_inverse=True)
    merged["session_id"] = inv

    # Day-within-set index, Recent-domain sessions only: each set's sessions
    # ordered by date, day 0 first. Every session date belongs to exactly one
    # set, so a plain Date -> day mapping is safe.
    recent = merged[merged["Domain"] == "Recent"]
    ordered = recent.groupby("CueContexSet")["Date"].apply(lambda d: sorted(d.unique()))
    date_to_day = {d: j for dates in ordered for j, d in enumerate(dates)}
    merged["set_day"] = merged["Date"].map(date_to_day)

    merged["corner_bin"] = merged["Domain"].map({"Recent": 1, "Remote": 0})
    merged["LA_Corner"] = merged["LAX_RMS"] * merged["corner_bin"]
    merged["AV_Corner"] = merged["AV_RMS"] * merged["corner_bin"]
    return merged


def main():
    K.banner("Rebuilding merged_summary from data/grouped_imu/")
    C.KINEMATICS.mkdir(parents=True, exist_ok=True)
    for animal in C.ANIMALS:
        print(f"\n  Animal {C.ANIMAL_LABEL[animal]} ({animal})")
        merged = build_summary(animal)
        out = C.KINEMATICS / f"merged_summary_{animal}.csv"
        merged.to_csv(out, index=False)
        print(f"    {len(merged)} trials -> wrote {out.relative_to(C.REPO)}")
    print(f"\n  Rewritten in place.")


if __name__ == "__main__":
    main()
