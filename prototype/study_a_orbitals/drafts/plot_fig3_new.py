"""Draft of Fig. 3 (study_a_subspaces) in the new orbitals: N2 RHF, Fe2S2 localized ROHF, Fe2S2 canonical ROHF.
Layout and style of study_a/plot_study_a_paper.py fig_subspaces: error and <S^2> against the subspace dimension for the
CSFs of the sampled configurations and the alpha x beta product, 10 ... 1e5 shots, medians over ten seeds.
CSFs and penalized product from runs/, product without penalty from runs_nopen/ (SqDRIFT N = 50: both from runs_orb8/).

fig3_new           product without penalty, exact ground-state and SKQD samples
fig3_new_penalty   product with the qiskit-addon-sqd spin penalty (for the SM)
fig3_new_sqdrift   product without penalty, SKQD and SqDRIFT samples (N = 20, diagonal terms kept; for the SM)
fig3_main          as fig3_new_sqdrift, prepared as the main figure (labels, triangles for points below the axis)
fig3_main_penalty  the same with the spin penalty
fig3_main_n50, fig3_main_n50_penalty  as fig3_main and fig3_main_penalty with SqDRIFT N = 50 (diagonal terms kept,
                   runs_orb8; seeds 0-2 of N2 RHF and localized ROHF from runs_pilotD) in place of N = 20
fig3_v2, fig3_v2_penalty  as fig3_main_n50(_penalty) with seaborn's "deep" orange (SKQD) and blue (SqDRIFT), panel (c)
                   from 10^3 shots on, axis ranges per panel fitted to the data (Werner, 2026-12-10)
fig3_v3, fig3_v3_penalty  as fig3_v2, but all shots in every panel and (c) cut along its axis (dimension 10^2 to
                   10^5): lines run in from the panel edge, markers only inside the plotted range. Fig. 3 of the
                   paper since 2026-12-10: fig3_v3 is also written to notes/figures/study_a_subspaces.pdf/.png and
                   fig3_v3_penalty to notes/figures/study_a_subspaces_penalty.pdf/.png (copied to Overleaf by
                   notes/paper/tools/overleaf_sync.sh)

Usage: python plot_fig3_new.py [name ...] -> drafts/<name>.png and .pdf (default: all drafts); prints all plotted points

"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORB = HERE.parent
sys.path.insert(0, str(ORB.parent / "study_a"))
import plot_study_a_paper as P  # noqa: E402  (style and helpers)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator  # noqa: E402

SYS = [("N2_rhf", "N$_2$, RHF orbitals"), ("Fe2S2_rohf_loc", "Fe$_2$S$_2$, localized ROHF orbitals"),
       ("Fe2S2_rohf", "Fe$_2$S$_2$, canonical ROHF orbitals")]
FULL = {"N2_rhf": 2640, "Fe2S2_rohf_loc": 19404, "Fe2S2_rohf": 19404}
# source -> (stem of the CSF/penalty runs, stem of the no-penalty runs, colour, label)
SRC = {"exact": ("X5_{s}_exact", "P_{s}_exact", "C0", "exact ground-state samples"),
       "skqd": ("X1_{s}_K16", "P_{s}_K16", "C1", "SKQD samples"),
       "sqdrift": ("X6_{s}_N20_s[0-9]", "P_{s}_N20_s[0-9]", "C2", "SqDRIFT samples ($N=20$)"),
       "sqdrift50": ("X6_{s}_N50_s[0-9]", "P_{s}_N50_s[0-9]", "C2", "SqDRIFT samples ($N=50$)")}
# source -> (directory of the CSF/penalty runs, directory of the no-penalty runs)
DIRS = {"sqdrift50": ("runs_orb8", "runs_orb8")}
YLIM = (2e-2, 3e3)
DEEP = {"blue": "#4C72B0", "orange": "#DD8452"}  # seaborn's default ('deep') palette
LEGEND_BOX = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0)  # as in Werner's papers


def _line(ax, x, y, color, ls, marker, filled, ylo, box=None):
    """P._line, but with box = (xlo, xhi, yhi) markers only inside the plotted range (lines are clipped anyway)."""
    if box is None:
        return P._line(ax, x, y, color, ls, marker, filled, ylo=ylo)
    ax.plot(x, y, color=color, ls=ls, lw=1.1, clip_on=True)
    m = (x >= box[0]) & (x <= box[1]) & (y <= box[2]) & (y >= (ylo if ylo is not None else -np.inf))
    ax.plot(x[m], y[m], ls="none", marker=marker, color=color, mfc=color if filled else "white",
            **(dict(mec="black", mew=0.5) if filled else dict(mew=1.0)), clip_on=False)  # filled: thin black edge


def rows(directory, stem):
    files = sorted((ORB / directory / "results").glob(f"{stem}.jsonl"))
    assert files, (directory, stem)
    return [r for f in files for r in map(json.loads, open(f)) if r.get("kind") == "scan"]


def figure(sources, penalty=False, main=False, colors=None, min_shots=None, xlim=None, ylim=YLIM, s2lim=(-0.005, 0.1),
           cut=False, size=(17, 10.5), ncol=2, top=None, h_pad=0.6, box=False, skqd_label="SKQD samples ($K=16$)",
           floor_marks=True):
    colors, min_shots, xlim = colors or {}, min_shots or {}, xlim or {}
    fig = plt.figure(figsize=(size[0] * P.CM, size[1] * P.CM))
    gs = fig.add_gridspec(2, 3, height_ratios=(1.6, 1))
    axes = np.empty((2, 3), dtype=object)
    for j in range(3):
        axes[0, j] = fig.add_subplot(gs[0, j], sharey=axes[0, 0] if j else None)
        axes[1, j] = fig.add_subplot(gs[1, j], sharex=axes[0, j], sharey=axes[1, 1] if j == 2 else None)
    for j, (s, title) in enumerate(SYS):
        ax_e, ax_s = axes[0, j], axes[1, j]
        for src in sources:
            stem, nopen, color, _ = SRC[src]
            color = colors.get(src, color)
            d_csf, d_prod = DIRS.get(src, ("runs", "runs_nopen"))
            r_csf = [r for r in rows(d_csf, stem.format(s=s)) if r["shots"] >= min_shots.get(s, 0)]
            r_prod = r_csf if penalty else [r for r in rows(d_prod, nopen.format(s=s)) if r["shots"] >= min_shots.get(s, 0)]
            csf = P._median_series(r_csf, "csf_n_0", "csf_err_0")
            prod = P._median_series(r_prod, "det_n", "det_err", "det_S2")
            xl = xlim.get(s, (1, 1e5))
            box_e = (*xl, ylim[1]) if cut else None
            box_s = (*xl, np.inf) if cut else None
            _line(ax_e, csf[:, 0], csf[:, 1], color, "-", "o", True, ylim[0], box_e)
            _line(ax_e, prod[:, 0], prod[:, 1], color, "--", "s", False, ylim[0], box_e)
            _line(ax_s, prod[:, 0], prod[:, 2], color, "--", "s", False, None, box_s)
            if main and floor_marks:  # triangles at the lower edge for points below the axis
                for series, full in ((csf, True), (prod, False)):
                    low = series[:, 1] < ylim[0]
                    if cut:
                        low &= (series[:, 0] >= xl[0]) & (series[:, 0] <= xl[1])
                    if not low.any():
                        continue
                    ax_e.plot(series[low, 0], np.full(low.sum(), ylim[0]), ls="none", marker="v", color=color,
                              mfc=color if full else "white", mew=1.0, ms=6, clip_on=False)
            print(f"[{s} {src}{' pen' if penalty else ''}] csf     " + " ".join(f"{n:.0f}:{e:.3g}" for n, e, _ in csf))
            print(f"[{s} {src}{' pen' if penalty else ''}] product " + " ".join(f"{n:.0f}:{e:.3g}/{x:.3f}" for n, e, x in prod))
        ax_e.set_yscale("log")
        ax_e.set_ylim(*ylim)
        ax_e.axhline(1.6, color=P.REF[0], lw=P.REF[1], ls=":")
        if j:
            ax_s.set_ylim(-0.2, 5.4)
            ax_s.set_yticks([0, 1, 2, 3, 4, 5])
        else:
            ax_s.set_ylim(*s2lim)
        ax_s.axhline(0, color="0.25", lw=1.1)
        for ax in (ax_e, ax_s):
            ax.set_xscale("log")
            ax.set_xlim(*xlim.get(s, (1, 1e5)))
            ax.axvline(FULL[s], color=P.REF[0], lw=P.REF[1], ls=":")
        ax_s.set_xlabel("subspace dimension")
        plt.setp(ax_e.get_xticklabels(), visible=False)
        if j:
            plt.setp(ax_e.get_yticklabels(), visible=False)
        if j == 2:
            plt.setp(ax_s.get_yticklabels(), visible=False)
        ax_e.set_title(title, loc="left", pad=3)
        ax_e.text(-0.02, 1.02, f"({'abc'[j]})", transform=ax_e.transAxes, fontweight="bold", ha="right",
                  va="bottom", fontsize=9)
    axes[0, 0].set_ylabel(r"$\Delta E$ (mH)")
    axes[1, 0].set_ylabel(r"$\langle S^2\rangle$")
    axes[0, 0].yaxis.set_major_locator(FixedLocator([1e-1, 1e0, 1e1, 1e2, 1e3]))
    axes[0, 0].text(1.2, 1.6 / 1.25, "1.6 mH", color=P.REF[0], ha="left", va="top")
    axes[0, 0].text(FULL["N2_rhf"] * 1.12, 2e2 if main else 1e-1, "all CSFs", color=P.REF[0], ha="left", va="center", rotation=90)
    axes[1, 1].text(1.3, 0.25, "CSFs", color="0.25", ha="left", va="bottom")
    lab = r"$\alpha\times\beta$ product of the sampled strings" + (", spin penalty" if penalty else "")
    names = {**{k: SRC[k][3] for k in SRC}, **({"skqd": skqd_label} if main else {})}
    h = [Line2D([], [], color=colors.get(k, SRC[k][2]), lw=5, solid_capstyle="butt", label=names[k]) for k in sources]
    h += [Line2D([], [], color="0.25", ls="-", marker="o", mec="black", mew=0.5, label="CSFs of the sampled configurations"),
          Line2D([], [], color="0.25", ls="--", marker="s", mfc="white", label=lab)]
    leg = fig.legend(handles=h, loc="upper center", ncol=ncol, columnspacing=3.0 if ncol == 2 else 1.6,
                     handlelength=2.6, borderaxespad=0.2, **(LEGEND_BOX if box else dict(frameon=False)))
    if box:
        leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(rect=(0, 0, 1, top or (0.87 if main else 0.86)), h_pad=h_pad, w_pad=0.8)
    return fig


V2 = dict(colors={"skqd": DEEP["orange"], "sqdrift50": DEEP["blue"]}, min_shots={"Fe2S2_rohf": 1000},
          xlim={"N2_rhf": (1, 1e5), "Fe2S2_rohf_loc": (1, 4e4), "Fe2S2_rohf": (5e2, 1e5)}, ylim=(2e-2, 5e2),
          s2lim=(-0.002, 0.04))
V3 = dict(colors=V2["colors"], xlim={"N2_rhf": (1, 1e5), "Fe2S2_rohf_loc": (1, 4e4), "Fe2S2_rohf": (1e2, 1e5)},
          ylim=(2e-2, 1e3), s2lim=(-0.002, 0.04), cut=True, size=(17, 8.0), ncol=2, top=0.89, h_pad=0.3)
V4 = dict(V3, box=True, skqd_label="SKQD samples", top=0.875)  # legend box as in Werner's papers, no K in the legend
V5 = dict(V4, floor_marks=False)  # no triangles: lines end at the lower edge (Werner, 2026-12-14)
DRAFTS = (("fig3_new", (("exact", "skqd"), False)), ("fig3_new_penalty", (("exact", "skqd"), True)),
          ("fig3_new_sqdrift", (("skqd", "sqdrift"), False)),
          ("fig3_main", (("skqd", "sqdrift"), False, True)), ("fig3_main_penalty", (("skqd", "sqdrift"), True, True)),
          ("fig3_main_n50", (("skqd", "sqdrift50"), False, True)),
          ("fig3_main_n50_penalty", (("skqd", "sqdrift50"), True, True)),
          ("fig3_v2", (("skqd", "sqdrift50"), False, True), V2), ("fig3_v2_penalty", (("skqd", "sqdrift50"), True, True), V2),
          ("fig3_v3", (("skqd", "sqdrift50"), False, True), V3), ("fig3_v3_penalty", (("skqd", "sqdrift50"), True, True), V3),
          ("fig3_v4", (("skqd", "sqdrift50"), False, True), V4), ("fig3_v4_penalty", (("skqd", "sqdrift50"), True, True), V4),
          ("fig3_v5", (("skqd", "sqdrift50"), False, True), V5), ("fig3_v5_penalty", (("skqd", "sqdrift50"), True, True), V5))
PAPER = {"fig3_v5": "study_a_subspaces", "fig3_v5_penalty": "study_a_subspaces_penalty"}  # paper figure files
PAPER_FIG = ORB.parents[1] / "notes" / "figures"
for name, args, *kw in DRAFTS:
    if sys.argv[1:] and name not in sys.argv[1:]:
        continue
    f = figure(*args, **(kw[0] if kw else {}))
    for ext in ("png", "pdf"):
        f.savefig(HERE / f"{name}.{ext}", dpi=200)
        if name in PAPER:
            f.savefig(PAPER_FIG / f"{PAPER[name]}.{ext}", dpi=300)
    plt.close(f)
    print(HERE / f"{name}.png")
