"""Figure 2, panel c - across-block retrieval. Raw trial tables in; one panel and five tables out.

Run from anywhere:  python notebooks/fig02C_across_block_recovery.py

Each trial's accuracy minus the level that block left off at before the interruption. 

INPUT 
  data/behavior/FN_TT_ALL_refined.csv
  data/behavior/WI_TT_ALL_refined.csv
      One row per screen visit. Columns used: TrialNum, Date, Correct, Screen, NumDistractor,
      CueContexSet.
INPUT (optional)
  outputs/stats/fig02AB_learning_points_per_set.csv  (written by fig02_behavior.ipynb)
      Deposited learning points. Without it the comparison against initial acquisition is skipped
      and everything else still runs.

OUTPUT
  outputs/figures/fig02C_across_block_recovery.{png,svg}
  outputs/stats/F2C_per_return_trials.csv  one row per return and trial: accuracy, learned level, difference
  outputs/stats/F2C_relative_to_level.csv  each trial minus the learned level, with n, SEM, CI and test
  outputs/stats/F2C_relative_tests.csv     the reported recovery trial and reference CI, per animal
  outputs/stats/F2C_leftoff.csv            the summary statistics quoted in the text
  outputs/stats/F2C_pooling_check.csv      new against old on the two reported measures
  outputs/stats/F2C_cumulative_regained.csv % of returns back at the learned level by each trial
"""
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy import stats

CHANCE, MARGIN = 0.25, 0.20      # chance level; how far above it a level must be to count learned
CORNER_A = {3, 4, 7, 8}          # one of the two paths through the enclosure, from which screens
                                 # co-occur within a trial (NOT screens 1-4 against 5-8)
GAP_DAYS = 7                     # a set's episodes split at its first date gap of this many days
MAXTR, MINTR = 12, 6             # trials of a block used; minimum block length to use
PLOT_MAX = 6                     # trials shown, and the range the recovery criterion runs over
LAST = 2                         # trials of the previous block that define where it left off
                                 # (the previous block must itself be a full block of >= MINTR
                                 # trials: two trials do not establish a level to return to)
MIN_BLOCKS = 8                   # minimum blocks contributing to a plotted trial
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # the repository root
STATS = os.path.join(ROOT, "outputs", "stats")
FIGS = os.path.join(ROOT, "outputs", "figures")
os.makedirs(STATS, exist_ok=True); os.makedirs(FIGS, exist_ok=True)

#  1. trials, corners, blocks
def derive(df):
    """Per-screen rows -> one row per (set, date, trial) with its block and position in block.

    Phase comes from the SESSION DATES, not the Domain label: a set's episodes split at its first
    gap of GAP_DAYS or more, because the label is ambiguous at the episode boundary.
    """
    d = df[df.NumDistractor == 3].copy()                     # four-alternative trials only
    d["D"] = pd.to_datetime(d.Date, format="%m/%d/%Y")
    d["corner"] = d.Screen.isin(CORNER_A).astype(int)
    out = []
    for _, g in d.groupby("CueContexSet"):
        dates = sorted(pd.to_datetime(g.D.unique()))
        cut = next((dates[i] for i in range(1, len(dates))
                    if (dates[i] - dates[i - 1]).days >= GAP_DAYS), None)
        out.append(g.assign(phase=np.where(g.D >= cut, "re-exposure", "acquisition")
                            if cut is not None else "acquisition"))
    d = pd.concat(out)
    t = (d.groupby(["CueContexSet", "phase", "D", "TrialNum", "corner"], as_index=False)
           .Correct.mean().rename(columns={"Correct": "acc"}).sort_values(["D", "TrialNum"]))
    runs = []                                                # a block ends when the corner changes
    ses = d.sort_values(["D", "TrialNum"])[["D", "TrialNum", "corner"]].drop_duplicates()
    for dy, g in ses.groupby("D"):
        g = g.sort_values("TrialNum")
        runs.append(pd.DataFrame({"D": dy, "TrialNum": g.TrialNum.values,
                                  "block": (g.corner.diff().fillna(1) != 0).cumsum().values}))
    t = t.merge(pd.concat(runs), on=["D", "TrialNum"], how="left")
    t["rep"] = t.groupby(["CueContexSet", "D"]).block.rank(method="dense").astype(int)
    return t

TRI = {a: derive(pd.read_csv(os.path.join(ROOT, "data", "behavior", f"{a}_TT_ALL_refined.csv"))) for a in ["FN", "WI"]}

# Sets are kept only if they have BOTH an acquisition and a re-exposure episode
KEEP = {}
for a, t in TRI.items():
    n = t.groupby(["CueContexSet", "phase"]).size().unstack(fill_value=0)
    KEEP[a] = set(n[(n.get("acquisition", 0) > 0) & (n.get("re-exposure", 0) > 0)].index)

# 2. returns and their reference
# A return is a visit to a set that the animal had already worked earlier the same day, with a
# block of a DIFFERENT set at the other corner in between. Its reference - "the learned level" - is
# the mean of the last trials of that earlier visit, measured before the interruption. Exclusions:
#   no intervening block      not an across-block return at all
#   left-off level at chance  regaining a level that was never learned is not retrieval
#   block shorter than MINTR  too few trials to see a recovery
#    
rows, excl = [], {a: dict(no_intervening_block=0, left_off_not_learned=0,
                          reference_block_too_short=0) for a in TRI}
for a, t in TRI.items():
    seq = (t.groupby(["D", "CueContexSet", "rep"]).agg(block=("block", "first")).reset_index())
    for (s_, dy), g in t[t.CueContexSet.isin(KEEP[a])].groupby(["CueContexSet", "D"]):
        for u in sorted(g.rep.unique()):
            if u < 2:
                continue
            prev = g[g.rep == u - 1].sort_values("TrialNum").acc.values
            cur = g[g.rep == u].sort_values("TrialNum")
            if len(prev) < MINTR or len(cur) < MINTR:
                excl[a]["reference_block_too_short"] += len(prev) >= LAST and len(cur) >= MINTR
                continue
            day = seq[seq.D == dy]
            b_prev = day[(day.CueContexSet == s_) & (day.rep == u - 1)].block
            b_cur = day[(day.CueContexSet == s_) & (day.rep == u)].block
            if len(b_prev) and len(b_cur):
                between = day[(day.block > b_prev.iloc[0]) & (day.block < b_cur.iloc[0])]
                if len(between) == 0:
                    excl[a]["no_intervening_block"] += 1
                    continue
            level = prev[-LAST:].mean()                       # where it left off
            if level - CHANCE <= MARGIN:
                excl[a]["left_off_not_learned"] += 1
                continue
            acc = cur.acc.values[:MAXTR]
            regain = next((j for j, v in enumerate(acc, 1) if v >= level), np.nan)
            for j, v in enumerate(acc, 1):
                rows.append(dict(animal=a, material="new" if cur.phase.iloc[0] == "acquisition"
                                 else "old", set=s_, date=str(dy.date()), rep=int(u), trial=j,
                                 acc=v, learned_level=level, diff=v - level,
                                 trials_to_regain=regain))
RET = pd.DataFrame(rows)
BLOCKS = RET.drop_duplicates(["animal", "set", "date", "rep"])  # one row per returning block
RET.to_csv(os.path.join(STATS, "F2C_per_return_trials.csv"), index=False)  # values behind the means

# 3. the reported statistics
# Every trial is compared with its OWN block's learned level, so the test is a one-sample t-test on
# the within-block differences. The recovery trial is the first trial not significantly below the
# learned level that stays over the range shown.
rel, tests, summ = [], [], []
LP = (pd.read_csv(os.path.join(STATS, "fig02AB_learning_points_per_set.csv"))
      if os.path.exists(os.path.join(STATS, "fig02AB_learning_points_per_set.csv")) else None)
for a, g in RET.groupby("animal"):
    ps = {}
    for j in sorted(g[g.trial <= PLOT_MAX].trial.unique()):
        v = g[g.trial == j]["diff"].dropna()
        if len(v) < MIN_BLOCKS:
            continue
        tt = stats.ttest_1samp(v, 0)
        ci = stats.t.interval(0.95, len(v) - 1, loc=v.mean(), scale=stats.sem(v))
        ps[int(j)] = tt.pvalue
        rel.append(dict(animal=a, trial=int(j), n_blocks=len(v), mean_diff=v.mean(),
                        sem=stats.sem(v), ci_lo=ci[0], ci_hi=ci[1],
                         t=tt.statistic, df=len(v) - 1, p_vs_level=tt.pvalue))
    lv = BLOCKS[BLOCKS.animal == a].learned_level
    lci = stats.t.interval(0.95, len(lv) - 1, loc=lv.mean(), scale=stats.sem(lv))
    # The group test and the per-block median answer different questions and can disagree, because
    # the trial-1 differences are asymmetric. A block can exceed its learned level only by the
    # distance to ceiling, below 1.0, and can fall much further. 
    d1 = g[g.trial == 1]["diff"].dropna().values
    above, below = d1[d1 >= 0], d1[d1 < 0]
    tests.append(dict(animal=a, n_blocks=int(len(lv)), learned_level=lv.mean(),
                      learned_level_sem=stats.sem(lv), learned_level_ci_lo=lci[0],
                      learned_level_ci_hi=lci[1],
                      trial1_diff=next(r["mean_diff"] for r in rel
                                       if r["animal"] == a and r["trial"] == 1),
                      trial1_p=ps.get(1, np.nan), trial1_median=float(np.median(d1)),
                      frac_at_or_above=len(above) / len(d1), mean_above=above.mean(),
                      mean_below=below.mean(), worst_below=below.min(),
                      headroom_above_level=1.0 - lv.mean(),
                      n_below=len(below), p_sign=stats.binomtest(len(below), len(d1), 0.5).pvalue,
                 wilcoxon_W=stats.wilcoxon(d1).statistic,
                      p_wilcoxon=stats.wilcoxon(d1).pvalue,
                      recovery_trial=next((j for j in sorted(ps)
                                           if all(ps[q] >= 0.05 for q in sorted(ps) if q >= j)),
                                          np.nan)))
    r = BLOCKS[BLOCKS.animal == a].trials_to_regain
    row = dict(animal=a, n_returns=int(len(r)), learned_level=lv.mean(),
               frac_regained=r.notna().mean(), median_trials_to_regain=r.median(),
               frac_on_trial1=(r == 1).mean(), frac_within_3=(r <= 3).mean(),
               n_never_regained=int(r.isna().sum()), **excl[a])
    if LP is not None and (LP.animal == a).any():             # against learning it the first time
        ini = LP[LP.animal == a].learning_trial.dropna()
        row.update(median_initial_learning_trial=ini.median(), n_initial=len(ini),
                   fold_faster=ini.median() / max(r.median(), 1),
                   mannwhitney_U=stats.mannwhitneyu(r.dropna(), ini).statistic,
                   n_returns_tested=int(r.notna().sum()),
                   p_vs_initial=stats.mannwhitneyu(r.dropna(), ini).pvalue)
    summ.append(row)
REL, RELT, SUMM = pd.DataFrame(rel), pd.DataFrame(tests), pd.DataFrame(summ)
REL.to_csv(os.path.join(STATS, "F2C_relative_to_level.csv"), index=False)
RELT.to_csv(os.path.join(STATS, "F2C_relative_tests.csv"), index=False)
SUMM.to_csv(os.path.join(STATS, "F2C_leftoff.csv"), index=False)


# 3b. cumulative recovery
# The % of returns that have regained the learned level by each trial, cumulative. Computed
# per animal and within animal separately for new and old material - the inset shows those four
# curves, so the pooling in the main series is shown explicitly.
cum = []
for (a, m), g in BLOCKS.groupby(["animal", "material"]):
    r = g.trials_to_regain
    for j in range(1, PLOT_MAX + 1):
        cum.append(dict(animal=a, material=m, trial=j, n_returns=len(r),
                        n_regained=int((r <= j).sum()), cum_frac=(r <= j).mean()))
for a, g in BLOCKS.groupby("animal"):
    r = g.trials_to_regain
    for j in range(1, PLOT_MAX + 1):
        cum.append(dict(animal=a, material="pooled", trial=j, n_returns=len(r),
                        n_regained=int((r <= j).sum()), cum_frac=(r <= j).mean()))
CUM = pd.DataFrame(cum)
CUM.to_csv(os.path.join(STATS, "F2C_cumulative_regained.csv"), index=False)

# New and old material are pooled. 
pool = []
for a, g in BLOCKS.groupby("animal"):
    for dv in ["diff", "trials_to_regain"]:
        n_ = g[g.material == "new"][dv].dropna(); o_ = g[g.material == "old"][dv].dropna()
        pool.append(dict(animal=a, measure={"diff": "trial-1 difference from learned level",
                                            "trials_to_regain": "trials to regain it"}[dv],
                         n_new=len(n_), n_old=len(o_), median_new=n_.median(),
                         median_old=o_.median(), p_mannwhitney=stats.mannwhitneyu(n_, o_).pvalue))
pd.DataFrame(pool).to_csv(os.path.join(STATS, "F2C_pooling_check.csv"), index=False)

# 4. the panel
# Geometry matches the submitted panel it replaces (688.7 x 486 pt, aspect 1.417); the saved image
# is written at that aspect exactly, with no tight bounding box to trim it. Typography follows the
# sibling panels, whose SVGs carry font sizes of 12, 17.3, 20 and 22 px.
DARK, GREY = "#2b2b2b", "#6e6e6e"
MK, LS = {"FN": "o", "WI": "s"}, {"FN": "-", "WI": (0, (2.6, 1.6))}
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "font.size": 17, "axes.titlesize": 20, "axes.labelsize": 17,
                     "xtick.labelsize": 12, "ytick.labelsize": 12, "axes.titlepad": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 1.0})

fig, ax = plt.subplots(figsize=(6.80, 4.80))                 # 1.417, the slot's own aspect
ax.axhline(0, color=GREY, lw=1.4, zorder=2)
for a in ["FN", "WI"]:                                       # reference CI, per animal
    row = RELT.set_index("animal").loc[a]
    hw = float((row.learned_level_ci_hi - row.learned_level_ci_lo) / 2)
    for sgn in (-1, 1):
        ax.plot([0.6, PLOT_MAX + 0.4], [sgn * hw] * 2, ls=LS[a], color=GREY, lw=1.0,
                alpha=.85, zorder=1)
for a in ["FN", "WI"]:
    r = REL[REL.animal == a].sort_values("trial")
    ax.errorbar(r.trial, r.mean_diff, yerr=r["sem"], fmt=MK[a], ls=LS[a], color=DARK, ms=6.5,
                mfc=DARK, lw=1.8, capsize=2.6, elinewidth=1.1, zorder=3)
ax.plot([1.00], [-0.295], "o", color=DARK, ms=8.0, mfc=DARK)
ax.annotate("F", xy=(1.14, -0.295), fontsize=17, color=DARK, va="center")
ax.plot([1.00], [-0.355], "s", color=DARK, ms=8.0, mfc=DARK)
ax.annotate("W", xy=(1.14, -0.355), fontsize=17, color=DARK, va="center")

# Inset: cumulative proportion back at the learned level, new and old material drawn apart. Color
# encodes material (blue new, orange old) and marker encodes animal.
NEW, OLD = "#2c6fb5", "#e08a1e"
INS_TR = 4                                                   # trials shown in the inset
_l, _r, _b, _tp = 0.20, 0.975, 0.165, 0.90                    # the subplot box, set below
_h = 0.46                                                     # inset height, axes fraction
_w = _h * (4.80 * (_tp - _b)) / (6.80 * (_r - _l))            # equal in inches -> square
ins = ax.inset_axes([0.975 - _w, 0.075, _w, _h], facecolor="white")
ins.set_zorder(8); ins.patch.set_alpha(1.0)
for a in ["FN", "WI"]:
    for m, c in [("new", NEW), ("old", OLD)]:
        q = CUM[(CUM.animal == a) & (CUM.material == m) & (CUM.trial <= INS_TR)].sort_values("trial")
        ins.plot(q.trial, 100 * q.cum_frac, MK[a], ls=LS[a], color=c, ms=4.2, mfc=c,
                 lw=1.3, zorder=3)
ins.set_xticks(range(1, INS_TR + 1)); ins.set_xlim(0.6, INS_TR + 0.4)
ins.set_yticks([0, 50, 100]); ins.set_ylim(-4, 108)
ins.set_ylabel("% blocks rebounded", fontsize=12, labelpad=2)
ins.tick_params(labelsize=11, length=3)
ins.annotate("new", xy=(2.5, 26), fontsize=11, color=NEW)
ins.annotate("old", xy=(2.5, 5), fontsize=11, color=OLD)
ax.set_xlabel("Block elapsed trial number")
ax.set_ylabel("Proportion Correct\nrelative to learned level")
ax.set_title("Across-block retrieval")
ax.set_xticks(range(1, PLOT_MAX + 1)); ax.set_xlim(0.6, PLOT_MAX + 0.4)
ax.set_yticks(np.arange(-0.40, 0.101, 0.10)); ax.set_ylim(-0.40, 0.10)
fig.subplots_adjust(left=0.20, right=0.975, top=0.90, bottom=0.165)
fig.savefig(os.path.join(FIGS, "fig02C_across_block_recovery.png"), dpi=300)
# Vector copy for figure assembly: text stays editable text, not outlines.
plt.rcParams["svg.fonttype"] = "none"
fig.savefig(os.path.join(FIGS, "fig02C_across_block_recovery.svg"))

print(SUMM.round(4).to_string(index=False))
print()
print(RELT.round(4).to_string(index=False))
print()
print(REL.round(4).to_string(index=False))
