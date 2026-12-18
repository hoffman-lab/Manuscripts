# Code and data — Rahman, Abbaspoor et al., PLOS Biology (2026)

Analysis code and data for: Rahman KF, Abbaspoor S, Zinke W, Tamaki H, Hoffman KL.
*Tracking head kinematics in an immersive three-dimensional environment reveals flexible learning and durable memory in freely moving macaques.*
PLOS Biology (2026). doi: [to be added]

Data DOI: https://doi.org/10.6084/m9.figshare.35233333

This version accompanies the final manuscript, December 2026.

## Getting the files

The deposit is two figshare items:**data** (`data/` and `outputs/`).
Download both, then unzip the data item inside this folder, so that `data/` and `outputs/` sit
next to `notebooks/`. `config.py` expects them there.

## Contents

```
data/behavior/      trial-by-trial behaviour (*_TT_ALL_refined.csv) and learning-curve fits
                    (PerformanceTable_*.mat; CSV export in learning_points_*, learning_curves_*)
data/grouped_imu/   head IMU (3 angular velocity + 3 linear acceleration channels) for every
                    choice epoch (grouped_imu_data_*.npy), with its trial table (summary_all_*.csv)
outputs/            model outputs behind the published figures (decoding/, latent/, kinematics/),
                    and everything the notebooks regenerate (figures/, stats/, supplementary/,
                    S1_Data.xlsx)
notebooks/          one notebook or script per figure and table
pipeline/           trains the LSTM decoders and the latent-state model (optional, see below)
config.py, common.py
```

Animals are coded FN (monkey F) and WI (monkey W).

Everything in `outputs/figures/`, `outputs/supplementary/`, `outputs/S1_Data.xlsx` and
`outputs/stats/` is rebuilt by the notebooks, except
`outputs/stats/fig02AB_learning_curves_matlab.csv`. That table is the MATLAB export of the
Fig 2A–B learning curves, and it is an input: keep it.

## Reproduce the figures and tables

Python 3.11 (tested with 3.11.15). From this folder:

```
pip install -r requirements.txt
python notebooks/run_notebooks.py              # everything, about 7 min
python notebooks/run_notebooks.py --only fig03 # one notebook or script
```

Results are written to `outputs/figures/`, `outputs/stats/`, `outputs/supplementary/` and
`outputs/S1_Data.xlsx`. No GPU is needed. A run from a fresh environment reproduces the
deposited `outputs/stats/` tables exactly.

| Paper | Code (`notebooks/`) |
|---|---|
| Fig 2A–B | `fig02_behavior.ipynb` (learning points); drawn by `matlab/fig02AB_learning_curves.m` (MATLAB) |
| Fig 2C | `fig02C_across_block_recovery.py` |
| Fig 2D, S1 Fig C | `fig02_behavior.ipynb` |
| Fig 3C–F | `fig03_decoding.ipynb` |
| Fig 4A–B | `fig04_latent_dynamics.ipynb` |
| Fig 4C–D, S5–S6 Tables | `fig05_kinematics_glm.ipynb` |
| S1 Fig B | `figS1_memory_lag.ipynb` |
| S2, S3, S4 Fig | `figS2_emergence_by_variable.ipynb`, `figS3_fig4_unwarped.ipynb`, `figS4_step_direction.ipynb` |
| S1–S2 Tables | `tableS1S2_decoder_controls.ipynb` |
| S3–S4 Tables | `tableS3S4_decoding_vs_session.py` |
| Correct vs error angular velocity (Results) | `correct_vs_error_av.py` |
| Control decoders: screen within step and quadrant, step across corners (Discussion) | `discussion_control_decoders.py` |
| S1 Data | `build_s1_data.py` |

Output file names follow an earlier figure numbering: `fig05*` is Fig 4C–D, and
`fig02C_first_trial_by_screen*` is S1 Fig C. The Discussion control decoders write
`outputs/stats/discussion_*.csv`.

## Retraining the models (optional)

`outputs/decoding/` and `outputs/latent/` hold the trained-model outputs used in the paper. To
retrain from `data/` (CUDA GPU and `torch` needed, a few hours), run in order:

```
python pipeline/01_build_trial_tables.py
python pipeline/02_train_lstm_cv.py
python pipeline/latent_state_trainer.py
python pipeline/03_reduce_outputs.py
```


## Licence

Code: MIT (`LICENSE`). Data in `data/` and `outputs/`: CC BY 4.0 (`LICENSE-data`).
Please cite the paper when using either.
