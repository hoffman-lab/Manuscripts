"""
Step 4 -- reduce the trainers' output into the bundle the notebooks read.

`pipeline/02_train_lstm_cv.py` and `pipeline/latent_state_trainer.py` write
full-size artefacts; the notebooks read a much smaller reduction of them. This
builds that reduction:

    outputs/decoding_full/ -> outputs/decoding/   (slimmed CV results)
    outputs/latent_full/   -> outputs/latent/     (reduced hidden states)

1. Slims the LSTM cross-validation pickles: keeps per-fold predictions, labels,
   confusion matrices and accuracies; drops the trained model weights and the
   100-epoch training curves. 62 MB -> 0.07 MB per target, with no loss of
   anything the figures or the supplementary analyses use.
2. Reduces the latent-state array from (7139, 256, 128) to the timepoints the
   figures actually touch (first 25 for Fig 4, plus the last for Fig 3D).
   892 MB -> 161 MB.
3. Writes outputs/MANIFEST.csv with size + sha256 of every staged file.

    python pipeline/02_train_lstm_cv.py       # -> outputs/decoding_full/
    python pipeline/latent_state_trainer.py   # -> outputs/latent_full/
    python pipeline/03_reduce_outputs.py      # reduce both into outputs/
"""
import hashlib
import pickle
import shutil
import sys

import numpy as np
import pandas as pd

from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import config as C

# Which source each file staged in THIS run came from, keyed by file name:
# "local-training" means rebuilt from outputs/*_full/ by this machine. Written
# into MANIFEST.csv so a bundle always carries a record of what produced it --
# without it there is no way to tell one staged latent array from another by
# inspection, and different training runs give different Figure 4 panels.
PROVENANCE = {}

STAGED_NPZ = C.LATENT / "hidden_states_reduced.npz"
STAGED_META = C.LATENT / "hidden_states_metadata.csv"


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def copy(src, dst, label, force=False):
    if not src.exists():
        print(f"  [MISS] {label}: {src}")
        return False
    if not force and dst.exists() and dst.stat().st_size == src.stat().st_size:
        print(f"  [skip] {label} (already staged; --force to rebuild)")
        return True
    shutil.copy2(src, dst)
    print(f"  [ok]   {label} -> {dst.name} ({dst.stat().st_size / 1e6:.1f} MB)")
    return True


def slim_cv(src, dst):
    """Keep only what the figures and supplementary analyses read."""
    with open(src, "rb") as f:
        cv = pickle.load(f)
    slim = {
        "mean_accuracy": float(cv["mean_accuracy"]),
        "std_accuracy": float(cv["std_accuracy"]),
        "fold_accuracies": [float(x) for x in cv["fold_accuracies"]],
        "fold_f1_scores": [float(x) for x in cv["fold_f1_scores"]],
        "class_labels": np.asarray(cv["class_labels"]),
        "confusion_matrices": [np.asarray(m) for m in cv["confusion_matrices"]],
        "mean_confusion_matrix": np.asarray(cv["mean_confusion_matrix"]),
        "fold_results": [
            {
                "fold": int(fr["fold"]),
                "accuracy": float(fr["accuracy"]),
                "f1_score": float(fr["f1_score"]),
                "confusion_matrix": np.asarray(fr["confusion_matrix"]),
                "predictions": np.asarray(fr["predictions"], dtype=np.int16),
                "labels": np.asarray(fr["labels"], dtype=np.int16),
            }
            for fr in cv["fold_results"]
        ],
        # final validation accuracy per fold, enough to show the models converged
        "fold_final_val_accuracy": [float(h["val_accuracy"][-1]) for h in cv["fold_histories"]],
        "_provenance": {
            "source_file": str(src),
            "dropped": "fold_results[*].model (LSTM weights), fold_histories, "
                       "final_model_history -- not used by any figure",
        },
    }
    with open(dst, "wb") as f:
        pickle.dump(slim, f, protocol=4)
    return slim


def stage_decoding(force=False):
    print("\n[1/2] LSTM cross-validation results (slimmed)")
    ok = True
    for t in C.DECODE_TARGETS:
        src = C.DECODING_FULL / f"cv_results_{t}_256.pkl"
        dst = C.DECODING / f"cv_results_{t}_256_slim.pkl"
        if not src.exists():
            print(f"  [MISS] {t}: {src}")
            ok = False
            continue
        if dst.exists() and not force:
            print(f"  [skip] {t} (already staged; --force to rebuild)")
            continue
        PROVENANCE[dst.name] = "local-training"
        slim = slim_cv(src, dst)
        print(f"  [ok]   {t}: {src.stat().st_size/1e6:.0f} MB -> "
              f"{dst.stat().st_size/1e6:.2f} MB  "
              f"(mean acc {slim['mean_accuracy']:.3f}, {len(slim['fold_results'])} folds)")
    return ok


def stage_latent(force=False):
    print("\n[2/2] LSTM latent states (reduced)")

    # A local run of pipeline/latent_state_trainer.py is the only source; see
    # the note in the else branch for why there is no fallback.
    local = C.LATENT_FULL / "hidden_states_analysis"
    local_states = local.with_name(local.name + "_hidden_states.npy")
    local_meta = local.with_name(local.name + "_metadata.csv")
    if local_states.exists() and local_meta.exists():
        src_states, src_meta = local_states, local_meta
        provenance = "local-training"
        print(f"  using local run: {src_states.parent.relative_to(C.REPO)}")
    else:
        # There is deliberately no fallback to an archived latent array:
        # outputs/latent/ is built from local training or not at all, so it
        # can never silently contain states this script did not produce.
        print(f"  [MISS] no training output under "
              f"{C.LATENT_FULL.relative_to(C.REPO)}")
        print("         run: python pipeline/latent_state_trainer.py")
        return False

    if not src_states.exists():
        print(f"  [MISS] {src_states}")
        print(f"         run: python pipeline/latent_state_trainer.py")
        return False
    PROVENANCE[STAGED_META.name] = provenance
    PROVENANCE[STAGED_NPZ.name] = provenance
    if not copy(src_meta, STAGED_META, "latent metadata", force=force):
        return False
    if STAGED_NPZ.exists() and not force:
        print("  [skip] reduced latent states (already staged; --force to rebuild)")
        return True

    h = np.load(src_states, mmap_mode="r")            # (n_trials, 256, 128)
    n_trials, n_time, n_units = h.shape


    hidden_states = np.ascontiguousarray(h[:, [0, -1], :])
    early = np.ascontiguousarray(h[:, : C.LATENT_EARLY_N, :])

    # Full time course, projected onto the leading PCs. Needed to re-reference
    # the warped epoch to real elapsed time;
    # 128 dims x 256 samples would be 892 MB, 10 PCs is ~73 MB and retains the
    # geometry the distance-to-centroid analyses operate on.
    from sklearn.decomposition import PCA
    step = max(1, n_trials // 2000)
    fit_on = np.ascontiguousarray(h[::step]).reshape(-1, n_units)
    pca = PCA(n_components=C.LATENT_N_PCS, svd_solver="full").fit(fit_on)
    pcs = np.empty((n_trials, n_time, C.LATENT_N_PCS), dtype=np.float32)
    chunk = 250
    for i in range(0, n_trials, chunk):
        block = np.ascontiguousarray(h[i:i + chunk])
        pcs[i:i + chunk] = pca.transform(
            block.reshape(-1, n_units)).reshape(block.shape[0], n_time, -1)
    print(f"         PCA over all timepoints: "
          f"{pca.explained_variance_ratio_[:3].round(3).tolist()} ... "
          f"cumulative {pca.explained_variance_ratio_.sum():.3f}")

    np.savez_compressed(
        STAGED_NPZ,
        hidden_states=hidden_states,  # (n, 2, 128) -- [:, [0, -1], :], Fig 3D
        early=early,          # (n, 25, 128) -- Fig 4 / SINDy trajectories
        pcs=pcs,              # (n, 256, 10) -- full time course in PC space
        pcs_explained_variance_ratio=pca.explained_variance_ratio_,
        n_time_original=np.array([n_time]),
        early_n=np.array([C.LATENT_EARLY_N]),
    )
    print(f"  [ok]   reduced latent: {n_trials}x{n_time}x{n_units} "
          f"({src_states.stat().st_size/1e6:.0f} MB) -> "
          f"{STAGED_NPZ.stat().st_size/1e6:.1f} MB")
    return True



def write_manifest():
    # Carry forward the source recorded by earlier runs for anything this run
    # did not restage, so a partial rebuild does not erase provenance.
    previous = {}
    man = C.OUT / "MANIFEST.csv"
    if man.exists():
        old = pd.read_csv(man)
        if "source" in old.columns:
            previous = dict(zip(old["path"], old["source"]))

    # Only the directories this pipeline writes. Walking outputs/ whole would
    # sweep in anything else kept beside them -- a reference copy of an earlier
    # run, say -- and hash gigabytes of it into the manifest as if this run had
    # produced it.
    staged = ("kinematics", "decoding", "decoding_full", "latent",
              "latent_full", "figures", "stats", "supplementary")

    rows = []
    for d in staged:
        for p in sorted((C.OUT / d).rglob("*")):
            if p.is_file() and p.name != "MANIFEST.csv":
                rel = p.relative_to(C.OUT).as_posix()
                rows.append({
                    "path": rel,
                    "size_mb": round(p.stat().st_size / 1e6, 3),
                    "sha256": sha256(p),
                    "source": PROVENANCE.get(p.name,
                                             previous.get(rel, "repository")),
                })
    df = pd.DataFrame(rows)
    C.OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(C.OUT / "MANIFEST.csv", index=False)
    print(f"\nMANIFEST.csv: {len(df)} files, {df['size_mb'].sum():.1f} MB total")
    print(df.to_string(index=False))


def check():
    print("Checking bundle completeness...\n")

    print("Source data (in the repository; not built by this script):")
    source = (
        [(f"behaviour {a}", C.BHV_CSV[a]) for a in C.ANIMALS]
        + [(f"learning curves {a}", C.PERF_TABLE_MAT[a]) for a in C.ANIMALS]
        + [(f"kinematics {a}", C.KINEMATICS_CSV[a]) for a in C.ANIMALS]
    )
    # Derived here from outputs/{decoding,latent}_full/.
    derived = ([(f"decoding {t}", C.DECODING / f"cv_results_{t}_256_slim.pkl")
                for t in C.DECODE_TARGETS]
               + [("latent states", STAGED_NPZ),
                  ("latent metadata", STAGED_META)])

    missing = 0
    for group, items in (("", source), ("\nDerived by this script:", derived)):
        if group:
            print(group)
        for label, p in items:
            if p.exists():
                print(f"  OK   {label:28s} {p.stat().st_size/1e6:8.2f} MB  {p.name}")
            else:
                print(f"  MISS {label:28s}          --  {p.name}")
                missing += 1

    total = len(source) + len(derived)
    print(f"\n{total - missing}/{total} present.")

    # The epoch cache is the training input for steps 2 and 3. Redrawing the
    # figures from an already staged bundle does not need it, so its absence
    # is reported rather than treated as a failure.
    print("\nTraining input (needed to retrain, not to redraw):")
    opt = [(f"epoch cache {a}", C.GROUPED_IMU[a]) for a in C.ANIMALS]
    n_opt = 0
    for label, p in opt:
        if p.exists():
            print(f"  OK   {label:28s} {p.stat().st_size/1e6:8.2f} MB  {p.name}")
            n_opt += 1
        else:
            print(f"  --   {label:28s}          --  not present")
    print(f"{n_opt}/{len(opt)} present.")
    return missing == 0


if __name__ == "__main__":
    # Always restage both groups. Skipping what is already present would
    # leave a stale bundle behind a fresh training run, which is the failure
    # this script exists to prevent.
    steps = [stage_decoding(force=True), stage_latent(force=True)]
    ok = all(steps)
    write_manifest()
    print("\nDone." if ok else "\nDone, with missing sources (see [MISS] above).")
    sys.exit(0 if ok else 1)
