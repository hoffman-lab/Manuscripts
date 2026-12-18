"""Build S1 Data -- the numerical values underlying every graph in the paper.

One sheet per figure panel, in the published numbering, plus a README sheet that says where
each table comes from. Every table is read from outputs/stats/, which the notebooks and scripts
write, so run `python notebooks/run_notebooks.py` first (this script is its last step).

OUTPUT
  outputs/S1_Data.xlsx

Run from anywhere:  python notebooks/build_s1_data.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
import config as C  # noqa: E402

PAPER = ("Rahman, Abbaspoor, Zinke, Tamaki & Hoffman. Head movement allocation in "
         "freely-moving macaques learning object-context sequences. PLOS Biology (2026).")
OUT = C.OUT / "S1_Data.xlsx"


def stats(name, query=None):
    def load():
        df = pd.read_csv(C.OUT_STATS / name)
        return df.query(query) if query else df
    return load


NB = "notebooks/"
# (sheet, panel caption, [(table title, loader, source file, code that writes it)])
SHEETS = [
    ("Fig2A-B", "Figure 2A, 2B. Learning of sequentially presented object-context associations.", [
        ("Top: learning point (trial) for each set and screen; the values behind the box plots. "
         "N = 15 sets (W) and 22 sets (F) after exclusions.",
         stats("fig02AB_learning_points_per_set.csv"), "fig02AB_learning_points_per_set.csv",
         NB + "fig02_behavior.ipynb"),
        ("Bottom: mean learning curve across sets for each screen (state-space model estimate of "
         "P(correct)), first 100 trials.",
         stats("fig02AB_learning_curves_matlab.csv"), "fig02AB_learning_curves_matlab.csv",
         NB + "matlab/fig02AB_learning_curves.m"),
    ]),
    ("Fig2C", "Figure 2C. Across-block recovery.", [
        ("Main panel: mean and SEM, across returns, of each trial's accuracy minus that return's "
         "learned level, with the one-sample t-test against zero.",
         stats("F2C_relative_to_level.csv"), "F2C_relative_to_level.csv",
         NB + "fig02C_across_block_recovery.py"),
        ("Main panel, values behind the means: one row per return and trial (trials 1-6 shown). "
         "acc = proportion correct over the trial's screens; diff = acc - learned_level.",
         stats("F2C_per_return_trials.csv", "trial <= 6"), "F2C_per_return_trials.csv",
         NB + "fig02C_across_block_recovery.py"),
        ("Shaded band and red markers: learned level with its 95% CI, and the recovery trial, "
         "per animal.",
         stats("F2C_relative_tests.csv"), "F2C_relative_tests.csv",
         NB + "fig02C_across_block_recovery.py"),
        ("Inset: cumulative fraction of returning blocks back at their learned level by each "
         "trial, for new, old and pooled material.",
         stats("F2C_cumulative_regained.csv"), "F2C_cumulative_regained.csv",
         NB + "fig02C_across_block_recovery.py"),
    ]),
    ("Fig2D", "Figure 2D. Proportion correct for each set when new and when reintroduced as old.", [
        ("Plotted points: proportion correct per set and screen, new vs old.",
         stats("fig02D_new_vs_old_points.csv"), "fig02D_new_vs_old_points.csv",
         NB + "fig02_behavior.ipynb"),
        ("Black line and statistics: mean and SEM of the plotted points, and the Welch t-test "
         "(one-sided) of old vs new per screen.",
         stats("fig02D_new_vs_old_by_screen.csv"), "fig02D_new_vs_old_by_screen.csv",
         NB + "fig02_behavior.ipynb"),
        ("Values entering the t-test: mean proportion correct per set, corner (Domain) and screen "
         "(SQelement).",
         stats("fig02D_new_vs_old_group_means.csv"), "fig02D_new_vs_old_group_means.csv",
         NB + "fig02_behavior.ipynb"),
    ]),
    ("Fig3C", "Figure 3C. Worst-category decoding accuracy for each target variable.", [
        ("Bars: worst-category accuracy across the 10 cross-validation folds (bar = median, "
         "error bar = SEM), chance level and one-sample t-test against chance.",
         stats("fig03C_worst_category_accuracy.csv"), "fig03C_worst_category_accuracy.csv",
         NB + "fig03_decoding.ipynb"),
    ]),
    ("Fig3D", "Figure 3D. LSTM hidden states at choice-epoch onset and at selection, first two PCs.", [
        ("Points: PC1 and PC2 of each trial's hidden state at onset (first) and selection (last).",
         stats("fig03D_latent_pca_points.csv"), "fig03D_latent_pca_points.csv",
         NB + "fig03_decoding.ipynb"),
        ("Shapes: quadrant centroids of the selection states, per animal.",
         stats("fig03D_quadrant_centroids.csv"), "fig03D_quadrant_centroids.csv",
         NB + "fig03_decoding.ipynb"),
        ("Silhouette scores of the selected-quadrant clusters (3 PCs) at selection and at onset.",
         stats("fig03D_silhouette_scores.csv"), "fig03D_silhouette_scores.csv",
         NB + "fig03_decoding.ipynb"),
        ("Coordinates the selection-state silhouette score is computed from (first 3 PCs).",
         stats("fig03D_silhouette_pca3_points.csv"), "fig03D_silhouette_pca3_points.csv",
         NB + "fig03_decoding.ipynb"),
    ]),
    ("Fig3E", "Figure 3E. Confusion matrix for the selected quadrant.", [
        ("Rows: true quadrant (index); columns: predicted quadrant; pooled over test folds and "
         "normalised by true class.",
         stats("fig03E_confusion_touchedstimpos.csv"), "fig03E_confusion_touchedstimpos.csv",
         NB + "fig03_decoding.ipynb"),
    ]),
    ("Fig3F", "Figure 3F. Confusion matrix for screen identity.", [
        ("Rows: true screen (index); columns: predicted screen; pooled over test folds.",
         stats("fig03F_confusion_physical_screen.csv"), "fig03F_confusion_physical_screen.csv",
         NB + "fig03_decoding.ipynb"),
        ("Homotypic off-diagonal cells (same sequence position, opposite corner) against the "
         "other off-diagonal cells.",
         stats("fig03F_homotypic_confusion_test.csv"), "fig03F_homotypic_confusion_test.csv",
         NB + "fig03_decoding.ipynb"),
    ]),
    ("Fig4A-B", "Figure 4A, 4B. Early choice-epoch dynamics of the hidden state, animal F.", [
        ("4A gray lines: first 25 of 256 samples of each trajectory drawn (session 17), PC1 and "
         "PC2.",
         stats("fig04A_animalF_trajectories.csv"), "fig04A_animalF_trajectories.csv",
         NB + "fig04_latent_dynamics.ipynb"),
        ("4A, 4B stars and squares: fixed points of the fitted dynamics and endpoint centroids.",
         stats("fig04_attractors_and_centroids.csv", "animal == 'FN'"),
         "fig04_attractors_and_centroids.csv", NB + "fig04_latent_dynamics.ipynb"),
        ("4B vector field: the fitted dynamics evaluated on a grid.",
         stats("fig04_vector_field.csv", "animal == 'FN'"), "fig04_vector_field.csv",
         NB + "fig04_latent_dynamics.ipynb"),
        ("The fitted (SINDy) equations.",
         stats("fig04_sindy_equations.csv", "animal == 'FN'"), "fig04_sindy_equations.csv",
         NB + "fig04_latent_dynamics.ipynb"),
    ]),
    ("Fig4C", "Figure 4C. GLM predicting session order.", [
        ("Coefficients (beta) with 95% confidence intervals, per animal (also S5 and S6 Tables).",
         stats("fig05A_glm_coefficients.csv"), "fig05A_glm_coefficients.csv",
         NB + "fig05_kinematics_glm.ipynb"),
    ]),
    ("Fig4D", "Figure 4D. Angular velocity across sessions.", [
        ("Per session: mean and SEM of AV_RMS across trials, raw and normalised as plotted. "
         "Trial-level values are in the deposited kinematics table.",
         stats("fig05B_angular_velocity_across_sessions.csv"),
         "fig05B_angular_velocity_across_sessions.csv", NB + "fig05_kinematics_glm.ipynb"),
    ]),
    ("S1Fig_B", "S1 Fig B. Memory lag between a set's last New and first Old presentation.", [
        ("One row per set; included_in_panel marks the N = 20 sets plotted.",
         stats("S1B_memory_lag.csv"), "S1B_memory_lag.csv", NB + "figS1_memory_lag.ipynb"),
    ]),
    ("S1Fig_C", "S1 Fig C. Proportion correct on the first trial across sets, by screen.", [
        ("Per animal and screen; the working-memory expectation is 0.25, 0.33, 0.50 and 1.0 for "
         "screens 1-4.",
         stats("fig02C_first_trial_by_screen.csv"), "fig02C_first_trial_by_screen.csv",
         NB + "fig02_behavior.ipynb"),
    ]),
    ("S2Fig", "S2 Fig. Decoding in real (unwarped) time before the selection touch.", [
        ("Curves: balanced accuracy and SEM at each time point.",
         stats("S2_fine_curves.csv"), "S2_fine_curves.csv",
         NB + "figS2_emergence_by_variable.ipynb"),
        ("Dashed lines: first time above chance and the 0.50 / 0.75 / 0.90 crossings.",
         stats("S2_latency_landmarks.csv"), "S2_latency_landmarks.csv",
         NB + "figS2_emergence_by_variable.ipynb"),
    ]),
    ("S3Fig", "S3 Fig. Fitted dynamics in warped vs real time.", [
        ("Fixed points and endpoint centroids.",
         stats("S3_fixed_points.csv"), "S3_fixed_points.csv", NB + "figS3_fig4_unwarped.ipynb"),
        ("Vector fields.",
         stats("S3_vector_field.csv"), "S3_vector_field.csv", NB + "figS3_fig4_unwarped.ipynb"),
        ("Summary: warped against real-time fit.",
         stats("S3_fig4_warped_vs_unwarped.csv"), "S3_fig4_warped_vs_unwarped.csv",
         NB + "figS3_fig4_unwarped.ipynb"),
    ]),
    ("S4Fig_A-B", "S4 Fig A, B. Steps of the latent trajectory directed at each option.", [
        ("A bars: mean steps per trial toward the selected option, the Q2 attractor and the other "
         "options; B: mean share toward the selected option (row 'both' = animals combined).",
         stats("S4_step_direction_summary.csv"), "S4_step_direction_summary.csv",
         NB + "figS4_step_direction.ipynb"),
        ("Values behind A and B: one row per trial.",
         stats("S4_per_trial_step_direction.csv"), "S4_per_trial_step_direction.csv",
         NB + "figS4_step_direction.ipynb"),
    ]),
    ("S4Fig_C", "S4 Fig C. Share of steps toward the selected option across the choice epoch.", [
        ("Per step, animals combined; plotted marks the steps drawn.",
         stats("S4_step_direction_timecourse.csv", "animal_label == 'F + W'"),
         "S4_step_direction_timecourse.csv",
         NB + "figS4_step_direction.ipynb"),
    ]),
]

NOTES = [
    "Animals: column 'animal' is FN = monkey F and WI = monkey W; 'animal_label' gives F or W.",
    "Quadrants: Q1 top-right, Q2 bottom-right, Q3 top-left, Q4 bottom-left of the 2 x 2 array.",
    "Every table is written by the deposited analysis code (column 'Produced by'); run "
    "python notebooks/run_notebooks.py to regenerate them and this workbook.",
    "Empty cells are missing values. Figure 1, Figure 3A-B and S1 Fig A are schematics with no "
    "underlying data.",
]

FONT = Font(name="Arial", size=10)
BOLD = Font(name="Arial", size=10, bold=True)
TITLE = Font(name="Arial", size=12, bold=True)
GREY = Font(name="Arial", size=9, italic=True, color="595959")
HEAD_FILL = PatternFill("solid", start_color="D9D9D9")


def cell(ws, r, c, v, font=FONT):
    if isinstance(v, (float, np.floating)) and not np.isfinite(v):
        v = None
    elif isinstance(v, np.generic):
        v = v.item()
    x = ws.cell(row=r, column=c, value=v)
    x.font = font
    return x


def write_table(ws, r, df, widths):
    for j, h in enumerate(df.columns, 1):
        x = cell(ws, r, j, str(h), BOLD)
        x.fill = HEAD_FILL
        widths[j] = max(widths.get(j, 0), len(str(h)))
    for row in df.itertuples(index=False):
        r += 1
        for j, v in enumerate(row, 1):
            cell(ws, r, j, v)
            if r < 200:
                widths[j] = max(widths.get(j, 0), min(len(str(v)), 24))
    return r


def main():
    wb = Workbook()
    readme = wb.active
    readme.title = "README"
    index = []

    for sheet, caption, tables in SHEETS:
        ws = wb.create_sheet(sheet)
        cell(ws, 1, 1, caption, TITLE)
        r, widths = 3, {}
        for title, load, src, code in tables:
            df = load()
            cell(ws, r, 1, title, BOLD)
            cell(ws, r + 1, 1, f"Source: outputs/stats/{src}  (written by {code})", GREY)
            header = r + 2
            end = write_table(ws, header, df, widths)
            if len(tables) == 1:
                ws.freeze_panes = ws.cell(row=header + 1, column=1)
            index.append((sheet, caption.split(".")[0], title, f"outputs/stats/{src}", code, len(df)))
            r = end + 3
        for j, w in widths.items():
            ws.column_dimensions[get_column_letter(j)].width = max(10, min(w + 2, 30))

    cell(readme, 1, 1, "S1 Data. Numerical values underlying the figures.", TITLE)
    cell(readme, 2, 1, PAPER)
    for i, note in enumerate(NOTES):
        cell(readme, 4 + i, 1, note)
    r = 5 + len(NOTES)
    hdr = ("Sheet", "Figure panel", "Table", "Source file in the code deposit", "Produced by", "Rows")
    for j, h in enumerate(hdr, 1):
        cell(readme, r, j, h, BOLD).fill = HEAD_FILL
    for row in index:
        r += 1
        for j, v in enumerate(row, 1):
            x = cell(readme, r, j, v)
            if j == 3:
                x.alignment = Alignment(wrap_text=True, vertical="top")
            else:
                x.alignment = Alignment(vertical="top")
    for col, w in zip("ABCDEF", (12, 18, 70, 48, 44, 8)):
        readme.column_dimensions[col].width = w

    OUT.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT)
    print(f"wrote {OUT.relative_to(REPO)}: {len(SHEETS)} panel sheets, {len(index)} tables")


if __name__ == "__main__":
    main()
