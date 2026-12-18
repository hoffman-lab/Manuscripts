"""
Execute every figure notebook in this folder, in order, in place, and the plain
.py scripts (Fig 2C, correct vs error, S3/S4 Tables, Discussion control decoders,
S1 Data) after the notebooks whose output they read.

    python notebooks/run_notebooks.py              # everything
    python notebooks/run_notebooks.py --only fig04

These notebooks read `outputs/` -- what pipeline/ produced from `data/` --
and write `outputs/{figures,stats,supplementary}`.

They are run in place, so afterwards this folder holds the figures inline,
next to the code that drew them.

One notebook is treated specially:

  fig02_behavior      does not render 2A/2B; see RUN_MATLAB in that notebook.
                      Nothing is lost -- 2A/2B comes from
                      PerformanceTable_*.mat, which no pipeline step rebuilds,
                      and the notebook's Python cross-check of it still runs.

figS1_memory_lag runs too, though the pipeline does not rebuild its inputs,
so that outputs/stats is complete.
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

import nbformat
from nbclient import NotebookClient
from nbclient.exceptions import CellExecutionError

HERE = Path(__file__).resolve().parent
REPO = HERE.parent

# Resolve the output tree through config rather than assuming where it sits,
# so moving it means editing config.py and nothing else.
sys.path.insert(0, str(REPO))
import config as C  # noqa: E402

# In figure order. A .py entry is a plain script; it follows the notebook whose
# output it reads (fig02 writes the learning points 2C compares against; the
# S1/S2 notebook writes the session-split table S3/S4 correlate).
ORDER = [
    "fig02_behavior",
    "fig02C_across_block_recovery.py",
    "fig03_decoding",
    "fig04_latent_dynamics",
    "fig05_kinematics_glm",
    "correct_vs_error_av.py",
    "figS1_memory_lag",
    "figS2_emergence_by_variable",
    "figS3_fig4_unwarped",
    "figS4_step_direction",
    "tableS1S2_decoder_controls",
    "tableS3S4_decoding_vs_session.py",
    "discussion_control_decoders.py",    # Discussion control decoders
    "build_s1_data.py",                  # last: reads everything above
]


def _file(n):
    return HERE / (n if n.endswith(".py") else f"{n}.ipynb")


def run_script(path):
    t0 = time.time()
    r = subprocess.run([sys.executable, str(path)], cwd=REPO)
    return r.returncode == 0, time.time() - t0, "" if r.returncode == 0 else f"exit {r.returncode}"


def execute(path, timeout):
    nb = nbformat.read(path, as_version=4)
    client = NotebookClient(nb, timeout=timeout, kernel_name="python3",
                            resources={"metadata": {"path": str(REPO)}},
                            allow_errors=False)
    t0 = time.time()
    try:
        client.execute()
        ok, why = True, ""
    except CellExecutionError as e:
        ok, why = False, str(e).strip().splitlines()[-1][:160]
    nbformat.write(nb, path)
    return ok, time.time() - t0, why


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", help="one notebook by stem prefix, e.g. fig04")
    a = ap.parse_args()

    names = [n for n in ORDER if not a.only or n.startswith(a.only)]
    if not names:
        sys.exit(f"no notebook matches {a.only!r}; choose from: "
                 + ", ".join(ORDER))
    missing = [n for n in names if not _file(n).exists()]
    if missing:
        sys.exit("missing file(s): " + ", ".join(missing))

    print(f"reading  {C.OUT.relative_to(REPO)}")
    print(f"writing  {C.OUT_FIG.relative_to(REPO)}, "
          f"{C.OUT_STATS.relative_to(REPO)}\n")
    if not C.LATENT_NPZ.exists():
        sys.exit(f"{C.LATENT.relative_to(REPO)} is empty -- nothing to"
                 " draw.\nTrain one first:  python pipeline/02_train_lstm_cv.py")

    results = []
    for n in names:
        print(f"{'#' * 72}\n# {n}\n{'#' * 72}", flush=True)
        ok, dt, why = (run_script(_file(n)) if n.endswith(".py")
                       else execute(_file(n), 3600))
        print(f"--- {n}: {'OK' if ok else 'FAILED'} in {dt:.1f}s"
              + (f"\n    {why}" if why else ""), flush=True)
        results.append((n, ok))

    print(f"\n{'=' * 72}\nSUMMARY\n{'=' * 72}")
    for n, ok in results:
        print(f"  {'OK  ' if ok else 'FAIL'}  {n}")
    n_ok = sum(ok for _, ok in results)
    print(f"\n{n_ok}/{len(results)} succeeded")
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
