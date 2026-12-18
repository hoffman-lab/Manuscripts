"""S3 and S4 Tables -- per-session decoding accuracy against movement and behaviour.

For each held-out session of the alternating-session latent model (S1 Table), the
selected-quadrant decoding accuracy is correlated (Pearson) with

    S3 Table   that session's mean angular velocity  (mean AV_RMS over its trials)
    S4 Table   that session's behavioural accuracy   (mean Correct over its trials)

per animal, and for both animals together. The pooled row z-scores every variable
within each animal first (population SD), so it asks whether the within-animal
relationships agree rather than whether the two animals differ in level.

INPUT
  outputs/stats/table_session_split_decoding.csv   written by tableS1S2_decoder_controls.ipynb
  outputs/kinematics/merged_summary_{FN,WI}.csv     per-trial AV_RMS and Correct
OUTPUT
  outputs/stats/tableS3_decoding_vs_angular_velocity.csv
  outputs/stats/tableS4_decoding_vs_behavioral_accuracy.csv

Run from anywhere:  python notebooks/tableS3S4_decoding_vs_session.py

Reconstructed for the R2 deposit: the script that wrote the published tables was not
kept. Checked against the published S3/S4 Tables (all 12 r and p values agree).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import config as C  # noqa: E402

split = pd.read_csv(C.OUT_STATS / "table_session_split_decoding.csv")
split = split[split.scope == "session"]

per_session = []
for a in C.ANIMALS:
    kin = pd.read_csv(C.KINEMATICS_CSV[a])
    by_day = kin.groupby("Date").agg(mean_av=("AV_RMS", "mean"),
                                     behavioral_accuracy=("Correct", "mean"))
    s = split[split.animal == a].merge(by_day, left_on="held_out_session",
                                       right_index=True, how="left")
    if s[["mean_av", "behavioral_accuracy"]].isna().any().any():
        raise ValueError(f"{a}: a held-out session has no trials in the kinematics table")
    per_session.append(s.assign(animal_label=C.ANIMAL_LABEL[a]))
per_session = pd.concat(per_session, ignore_index=True)


def zscore(v):
    return (v - v.mean()) / v.std(ddof=0)


def table(column, title):
    rows = []
    for a in C.ANIMALS:
        s = per_session[per_session.animal == a]
        r, p = stats.pearsonr(s.accuracy, s[column])
        rows.append(dict(scope="animal", animal=a, animal_label=C.ANIMAL_LABEL[a],
                         n_sessions=len(s), r=r, p_value=p))
    z = per_session.groupby("animal")[["accuracy", column]].transform(zscore)
    r, p = stats.pearsonr(z.accuracy, z[column])
    rows.insert(0, dict(scope="both_animals", animal="both", animal_label="F + W",
                        n_sessions=len(per_session), r=r, p_value=p))
    out = pd.DataFrame(rows)
    print(f"\n{title}\n" + out.round(4).to_string(index=False))
    return out


C.OUT_STATS.mkdir(parents=True, exist_ok=True)
table("mean_av", "S3 Table -- decoding accuracy vs mean angular velocity").to_csv(
    C.OUT_STATS / "tableS3_decoding_vs_angular_velocity.csv", index=False)
table("behavioral_accuracy", "S4 Table -- decoding accuracy vs behavioural accuracy").to_csv(
    C.OUT_STATS / "tableS4_decoding_vs_behavioral_accuracy.csv", index=False)
per_session[["animal", "animal_label", "held_out_session", "n_trials", "accuracy",
             "mean_av", "behavioral_accuracy"]].to_csv(
    C.OUT_STATS / "tableS3S4_per_session.csv", index=False)
print(f"\nwrote 3 tables to {C.OUT_STATS.relative_to(REPO)}")
