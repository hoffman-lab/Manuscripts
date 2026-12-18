"""
Step 2 -- LSTM cross-validation.

python pipeline/02_train_lstm_cv.py
"""
import os

# Must be set before the first CUDA call (see torch.use_deterministic_algorithms).
os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import pickle
import sys
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import common as K
import config as C

from trainer import IMUTimeSeriesPredictorPyTorch

SEED = 0
SEQ_LEN = 256
EPOCHS = 100
N_FOLDS = 10


def physical_screen(summary):
    """
    8-class composite target: sequence position x physical corner.

    Screens {6,5,1,2} are one physical corner, {8,7,4,3} the other; combined
    with SQelement (1-4) this gives the 8 classes Fig 3F decodes.
    """
    trial_screens = (summary.groupby(["Date", "TrialNum"])["Screen"]
                            .unique().reset_index())

    def corner(screens):
        s = set(int(x) for x in screens)
        if s.issubset({6, 5, 1, 2}):
            return 0
        if s.issubset({8, 7, 4, 3}):
            return 1
        return np.nan

    trial_screens["physical_corner"] = trial_screens["Screen"].apply(corner)
    merged = summary.merge(trial_screens.drop(columns=["Screen"]),
                           on=["Date", "TrialNum"], how="left")
    merged["physical_screen"] = (merged["SQelement"]
                                 + merged["physical_corner"] * 4).astype(int)
    return merged


def load_all_animals():
    """
    Every trial, both animals, warped to SEQ_LEN samples.

    """
    return K.load_warped_imu(target_length=SEQ_LEN)


def main(seed=SEED, targets=None, suffix="", n_folds=N_FOLDS):
    torch.manual_seed(seed)
    np.random.seed(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False

    torch.use_deterministic_algorithms(True, warn_only=True)

    K.banner("Training LSTM decoders (10-fold CV) from data/grouped_imu/")
    imu_all, summary_all = load_all_animals()
    summary_all = physical_screen(summary_all)
    print(f"  combined: {imu_all.shape}, {len(summary_all)} trials")

    C.DECODING_FULL.mkdir(parents=True, exist_ok=True)
    for target in (targets or C.DECODE_TARGETS):
        print(f"\n  -- {target} --")
        predictor = IMUTimeSeriesPredictorPyTorch(sequence_length=SEQ_LEN)
        cv_results = predictor.train_cv(
            imu_all, summary_all, target_column=target,
            epochs=EPOCHS, batch_size=128, learning_rate=0.001, n_folds=n_folds, seed=seed)

        out = C.DECODING_FULL / f"cv_results_{target}_{SEQ_LEN}{suffix}.pkl"
        with open(out, "wb") as f:
            pickle.dump(cv_results, f)
        print(f"    wrote {out.relative_to(C.REPO)}  "
              f"(mean acc {cv_results['mean_accuracy']:.3f} "
              f"+/- {cv_results['std_accuracy']:.3f})")

    K.banner("done")


if __name__ == "__main__":
    main()
