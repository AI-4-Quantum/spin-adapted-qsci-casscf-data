"""Drafts of Fig. 7 (Sec. III E) and of the SI figure against shots (the former Fig. 8, moved to the SI on 2026-12-14) with [Fe2S2(SCH3)4]2- CAS(22e,16o) in ROHF orbitals (canonical and
split-localized) instead of the CASSCF natural orbitals and the CASSCF split basis (2026-12-13).

fig7_two (Fig. 3 of the paper): error against subspace dimension for the CSFs of the sampled configurations and the alpha x beta product of
           the sampled strings, SKQD and SqDRIFT (N = 50) samples (no exact ground-state samples and no CSFs of the
           configurations of the product, 2026-12-14); style of Fig. 3 (colour = sampler, line and marker = subspace); inset: <S^2> of
           the product solutions (spin penalty 0.1, as the paper's products) against their dimension, own y range per
           panel; single column (8.5 cm) without the chemical-accuracy line (2026-12-14); since 2026-12-21 without N2
           CAS(10e,20o) (Werner: dropped everywhere), N2 (10e,18o) and split-localized Fe2S2 below each other as in Fig. 4,
           one legend above both panels.
figS_shots_rohf (SI, former fig8_rohf): CSFs of the sampled configurations against shots, one row: N2 CAS(10e,18o), Fe2S2 canonical ROHF and
           split-localized ROHF; SKQD and SqDRIFT samples with the styles of the CSF curves of fig7_two (2026-12-14:
           no exact samples, no N2 CAS(10e,20o), no row against the dimension, which repeats fig7_two).

Both ROHF Hamiltonians carry no point-group labels (ORBSYM = 1 for all orbitals), so the CSF counts and the full space
(4 504 864 singlet CSFs) cover all irreducible representations in both bases.

Added: the alpha x beta product of the canonical ROHF SqDRIFT samples (seed 0) at 1e4 and 3e4 shots, beyond the scan's
cap of 1e5 determinants, from the chain solve scans/C_Fe2S2_rohf_can_sqdrift_g50_det_chain3e4.jsonl (converged).

Usage: python drafts/plot_fig78_rohf.py  -> drafts/fig7_two.{png,pdf}, drafts/figS_shots_rohf.{png,pdf}; prints the series
       Fig. 3 of the paper: cp drafts/fig7_two.pdf notes/figures/study_c_subspaces.pdf (and .png)
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import plot_study_c as P  # noqa: E402

LEGEND_LW = 0.6
YLABEL = r"$\Delta E$ (mH)"
FULL = {"N2_18": 2_082_144, "rohf_can": 4_504_864, "rohf_split": 4_504_864}
RESOLVED = {"C_Fe2S2_rohf_can_sqdrift_g50": "C_Fe2S2_rohf_can_sqdrift_g50_det_chain3e4.jsonl",
            "C_Fe2S2_rohf_split_exact": "C_Fe2S2_rohf_split_exact_det_resolve.jsonl"}  # 1e5: first solves unconverged (72-393 mH), re-solve and chain agree (5.6 mH)
FE = P.FE


def resolved(stem, rows):
    """Product records of RESOLVED replaced by the converged re-solves (same seed and shots)."""
    if stem not in RESOLVED:
        return rows
    import json
    new = {(r["seed"], r["shots"]): r for r in map(json.loads, open(P.SCANS / RESOLVED[stem])) if r["converged"]}
    return [{**r, **{k: new[r["seed"], r["shots"]][k] for k in ("det_n", "det_E", "det_err", "det_S2")}}
            if (r["seed"], r["shots"]) in new else r for r in rows]


def series(stem, rows, subspace):
    """P.series (shots, median dimension, median error in mH, seeds) with the RESOLVED product records."""
    return P.series(resolved(stem, rows) if subspace == "det" else rows, subspace)


def s2_series(stem, rows):
    """Median dimension and median <S^2> of the alpha x beta product solution per shot count (all seeds solved)."""
    from collections import defaultdict
    by = defaultdict(list)
    for r in resolved(stem, rows):
        by[r["shots"]].append((r.get("det_n"), r.get("det_S2")))
    out = [(np.median([n for n, _ in v]), np.median([x for _, x in v])) for _, v in sorted(by.items())
           if all(x is not None for _, x in v)]
    return np.array(out).reshape(-1, 2)


def legend(fig, handles, ncol, **kw):
    leg = fig.legend(handles=handles, loc="upper center", ncol=ncol, **{"columnspacing": 1.5, "handlelength": 2.6,
                                                                         **P.LEGEND_BOX, **kw})
    leg.get_frame().set_linewidth(LEGEND_LW)
    return leg


def full_space(ax, n):
    """Dimension of the full space: dotted line, label rotated along its left side."""
    ax.axvline(n, color="0.6", lw=0.6, ls=":")
    ax.text(n / 1.12, 0.3, "all CSFs", fontsize=7, color="0.35", ha="right", va="bottom", rotation=90)


DASHDOTDOT = (0, (3, 1, 1, 1, 1, 1))
# Style of Fig. 3 (study_a_orbitals/drafts/plot_fig3_new.py, 2026-12-14): colour = sampler (seaborn deep orange for
# SKQD, blue for SqDRIFT), line and marker = subspace (CSFs: solid, filled circles with a thin black edge; alpha x beta
# product: dashed, open squares)
COLOR = {"skqd": "#DD8452", "sqdrift_g50": "#4C72B0"}
SAMPLER = {"skqd": "SKQD samples", "sqdrift_g50": "SqDRIFT samples"}
SUBSPACE = {"csf": ("-", "o", True, "CSFs"), "det": ("--", "s", False, r"$\alpha\times\beta$ product")}


def mstyle(color, filled, ms=4.0):
    """Marker keywords of Fig. 3: filled with a thin black edge, or open (white face, coloured edge)."""
    return dict(color=color, mfc=color if filled else "white", ms=ms,
                **(dict(mec="black", mew=0.5) if filled else dict(mec=color, mew=1.0)))


def legend_handles(subspaces=True):
    """Colour patches for the samplers, grey lines for the subspaces (as Fig. 3)."""
    h = [Line2D([], [], color=c, lw=5, solid_capstyle="butt", label=SAMPLER[k]) for k, c in COLOR.items()]
    if subspaces:
        h += [Line2D([], [], ls=ls, marker=mk, lw=1.1, label=lab, **mstyle("0.25", filled))
              for ls, mk, filled, lab in SUBSPACE.values()]
    return h


# ---------------------------------------------------------------------------------------------------------------
def s2_inset(ax, curves, box=(0.2, 0.1, 0.3, 0.3)):
    """<S^2> of the alpha x beta product solutions against their dimension, in the empty lower-left corner, moved right
    so that its tick labels stay inside the main axes; own y range per panel (ticks 0 and one rounded value), x range
    of the data, y label at the top of its left side."""
    ins = ax.inset_axes(list(box), zorder=5)
    ins.set_facecolor("white")
    for sp in ins.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.5)
    for (c, ls, mk, filled), s in curves:
        ins.plot(s[:, 0], s[:, 1], ls=ls, marker=mk, lw=0.7, clip_on=False,
                 **{**mstyle(c, filled, ms=2.4), "mew": 0.3 if filled else 0.6})
    n = np.concatenate([s[:, 0] for _, s in curves])
    ymax = max(s[:, 1].max() for _, s in curves)
    e = np.floor(np.log10(ymax))
    top = np.floor(ymax / 10**e) * 10**e
    ins.set_xscale("log")
    ins.set_xlim(n.min() / 1.6, n.max() * 1.6)
    ins.set_ylim(0, ymax * 1.2)
    ins.set_yticks([0, top], ["0", f"{top:g}"])
    ins.xaxis.set_major_locator(plt.LogLocator(base=100))
    ins.xaxis.set_minor_locator(plt.NullLocator())
    ins.tick_params(labelsize=5.5, length=1.5, pad=1)
    ins.set_ylabel(r"$\langle\hat S^2\rangle$", fontsize=6, rotation=0, ha="right", va="bottom")
    ins.yaxis.set_label_coords(-0.02, 0.97)


DIM_PANELS = {  # key -> (title, scan stem, sample sources, Fe2S2)
    "n2_18": ("N$_2$ (10e,18o)", "C_N2_cas10_18", ["skqd", "sqdrift_g50"], False),
    "fe_can": ("Fe$_2$S$_2$ (22e,16o), canonical", "C_Fe2S2_rohf_can", ["skqd", "sqdrift_g50"], True),
    "fe_split": ("Fe$_2$S$_2$ (22e,16o), split-localized", "C_Fe2S2_rohf_split", ["skqd", "sqdrift_g50"], True),
}


def dim_panel(ax, key, lab, inset_box=(0.2, 0.1, 0.3, 0.3)):
    """Error against subspace dimension, CSFs and alpha x beta product, <S^2> inset (one panel of Fig. 4)."""
    title, base, sources, fe = DIM_PANELS[key]
    print(f"[{lab}] {title}")
    s2 = []
    for src in sources:
        main = P.records(f"{base}_{src}", f"{base}_{src}_large")
        det = P.records(f"{base}_{src}_det") if fe else main
        for sub, rows in (("csf", main), ("det", det)):
            s = series(f"{base}_{src}", rows, sub)
            if not len(s):
                continue
            c, (ls, mk, filled, _) = COLOR[src], SUBSPACE[sub]
            ax.plot(s[:, 1], s[:, 2], ls=ls, marker=mk, lw=1.1, clip_on=False, **mstyle(c, filled, ms=3.8))
            print(f"  {src:<12} {sub:<4} " + "  ".join(f"{int(a)}:{b:.0f}->{e:.3g}({int(k)})" for a, b, e, k in s))
            if sub == "det":
                s2.append(((c, ls, mk, filled), s2_series(f"{base}_{src}", rows)))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(2e2, 2e6)
    ax.set_ylim(0.1, 300)
    ax.xaxis.set_major_locator(plt.LogLocator(base=100))
    ax.set_title(title, loc="left", pad=1.5, fontsize=7.5)
    P.panel_label(ax, f"({lab})")
    s2_inset(ax, s2, box=inset_box)


def fig7_two():
    """Fig. 3 of the paper since 2026-12-21 (Werner: N2 CAS(10e,20o) dropped everywhere): N2 (10e,18o) and Fe2S2
    split-localized below each other as in Fig. 4, panel labels top left, legend in the lower right of (b) (labels
    without "samples"), <S^2> insets clear of the x axis; y range to 500 mH for the labels."""
    fig, axes = plt.subplots(2, 1, figsize=(8.5 * P.CM, 7.6 * P.CM), sharex=True, sharey=True,
                             gridspec_kw=dict(hspace=0.06, left=0.15, right=0.97, top=0.985, bottom=0.115))
    for j, (ax, key) in enumerate(zip(axes, ("n2_18", "fe_split"))):
        dim_panel(ax, key, "ab"[j], inset_box=(0.1, 0.15, 0.28, 0.3))
        ax.set_title("", loc="left")
        for t in list(ax.texts):  # panel label of dim_panel: replaced by the label inside, top left
            t.remove()
        ax.set_ylim(0.1, 500)
        ax.set_yticks([0.1, 1, 10, 100])
        ax.text(0.02, 0.95, f"({'ab'[j]}) {DIM_PANELS[key][0]}", transform=ax.transAxes, ha="left", va="top",
                fontsize=7.5)
        ax.set_ylabel(YLABEL, labelpad=1)
        ax.tick_params(labelsize=7)
    axes[-1].set_xlabel("subspace dimension", labelpad=1)
    h = [Line2D([], [], color=c, lw=4, solid_capstyle="butt", label=lab)
         for c, lab in ((COLOR["skqd"], "SKQD"), (COLOR["sqdrift_g50"], "SqDRIFT"))]
    h += [Line2D([], [], ls=ls, marker=mk, lw=1.1, label=lab, **mstyle("0.25", filled, ms=3.4))
          for ls, mk, filled, lab in SUBSPACE.values()]
    leg = axes[1].legend(handles=h, loc="lower right", fontsize=6, handlelength=1.5, handletextpad=0.3,
                         borderpad=0.25, labelspacing=0.15, borderaxespad=0.25, **P.LEGEND_BOX)
    leg.get_frame().set_linewidth(LEGEND_LW)
    return fig


# ---------------------------------------------------------------------------------------------------------------
SRC8 = {src: (COLOR[src], SAMPLER[src]) for src in COLOR}


def fig8():
    fig, axes = plt.subplots(1, 3, figsize=(17 * P.CM, 4.3 * P.CM), sharey=True,
                             gridspec_kw=dict(wspace=0.1, left=0.07, right=0.99, top=0.9, bottom=0.2))
    cols = [
        ("N$_2$ CAS(10e,18o)", "C_N2_cas10_18"),
        ("Fe$_2$S$_2$, canonical ROHF", "C_Fe2S2_rohf_can"),
        ("Fe$_2$S$_2$, split-localized ROHF", "C_Fe2S2_rohf_split"),
    ]
    for ax, lab, (title, base) in zip(axes, "abc", cols):
        print(f"[{lab}] {title}")
        for src, (c, _) in SRC8.items():
            s = series(f"{base}_{src}", P.records(f"{base}_{src}", f"{base}_{src}_large"), "csf")
            if not len(s):
                continue
            ax.plot(s[:, 0], s[:, 2], ls="-", marker="o", lw=1.1, clip_on=False, **mstyle(c, True))
            print(f"  {src:<12} " + "  ".join(f"{int(a)}:{b:.0f}->{e:.3g}({int(k)})" for a, b, e, k in s))
        ax.set_title(title, loc="left", pad=1.5)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.3, 300)
        ax.set_xlim(8e2, 1.25e7)
        P.chem_acc(ax, 1)
        P.panel_label(ax, f"({lab})")
        ax.set_xlabel("shots", labelpad=1)
    axes[0].set_ylabel(YLABEL, labelpad=1)
    h = [Line2D([], [], ls="-", marker="o", lw=1.1, label=lab, **mstyle(c, True)) for c, lab in SRC8.values()]
    leg = axes[1].legend(handles=h, loc="lower left", handlelength=2.4, borderaxespad=0.3, **P.LEGEND_BOX)
    leg.get_frame().set_linewidth(LEGEND_LW)
    return fig


# ---------------------------------------------------------------------------------------------------------------
# Main-text sampler figure of the large active spaces (2026-12-15, replaces the CAS(10e,10o) Figs. 5 and 6, which go
# to the SM): CSF subspace of the sampled configurations against shots (top) and against its dimension (bottom); curve
# styles of the CAS(10e,10o) sampler figures and of the hardware figure (plot_fig4_new.SPLIT).
DEEP10 = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]
SRC_LARGE = {  # key -> (colour, line style, marker, label)
    "exact": (DEEP10[0], "-", "o", "exact ground-state samples"),
    "skqd": (DEEP10[1], "--", "s", "SKQD"),
    "sqdrift_g50": (DEEP10[2], (0, (3, 1, 1, 1, 1, 1)), "D", "SqDRIFT, $N=50$"),
}


def fig_samplers_large():
    """One row against shots (2026-12-15: the row against the dimension repeated the CSF curves of Fig. 4)."""
    fig, axes = plt.subplots(1, 3, figsize=(17 * P.CM, 5.6 * P.CM), sharey=True,
                             gridspec_kw=dict(wspace=0.08, left=0.075, right=0.99, top=0.76, bottom=0.17))
    cols = [
        ("N$_2$ CAS(10e,18o)", "C_N2_cas10_18"),
        ("Fe$_2$S$_2$ canonical", "C_Fe2S2_rohf_can"),
        ("Fe$_2$S$_2$ split-localized", "C_Fe2S2_rohf_split"),
    ]
    for j, (title, base) in enumerate(cols):
        ax = axes[j]
        print(f"[{'abc'[j]}] {title}")
        for src, (c, ls, mk, _) in SRC_LARGE.items():
            s = series(f"{base}_{src}", P.records(f"{base}_{src}", f"{base}_{src}_large"), "csf")
            if not len(s):
                continue
            ax.plot(s[:, 0], s[:, 2], ls=ls, marker=mk, lw=1.1, clip_on=False, **mstyle(c, True))
            print(f"  {src:<12} " + "  ".join(f"{int(a)}:{b:.0f}->{e:.3g}({int(k)})" for a, b, e, k in s))
        ax.set_title(title, loc="left", pad=2)
        P.panel_label(ax, f"({'abc'[j]})")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.1, 300)
        P.chem_acc(ax, 1)
        ax.set_xlim(7e2, 1.4e7)
        ax.set_xlabel("shots", labelpad=1)
    axes[0].set_ylabel(YLABEL, labelpad=1)
    h = [Line2D([], [], ls=ls, marker=mk, lw=1.1, label=lab, **mstyle(c, True)) for c, ls, mk, lab in SRC_LARGE.values()]
    legend(fig, h, ncol=3, bbox_to_anchor=(0.53, 1.0), fontsize=8)
    return fig

def fig_samplers_large_prod():
    """Draft (2026-12-15): Fig. 5 with the alpha x beta product of the same samples against shots (open markers, dotted
    lines, colour and marker of the sampler); CSFs as in Fig. 5 (filled markers, line style of the sampler)."""
    fig, axes = plt.subplots(1, 3, figsize=(17 * P.CM, 6.2 * P.CM), sharey=True,
                             gridspec_kw=dict(wspace=0.08, left=0.075, right=0.99, top=0.70, bottom=0.155))
    cols = [
        ("N$_2$ CAS(10e,18o)", "C_N2_cas10_18", False),
        ("Fe$_2$S$_2$ canonical", "C_Fe2S2_rohf_can", True),
        ("Fe$_2$S$_2$ split-localized", "C_Fe2S2_rohf_split", True),
    ]
    for j, (title, base, fe) in enumerate(cols):
        ax = axes[j]
        print(f"[{'abc'[j]}] {title}")
        for src, (c, ls, mk, _) in SRC_LARGE.items():
            main = P.records(f"{base}_{src}", f"{base}_{src}_large")
            s = series(f"{base}_{src}", main, "csf")
            if len(s):
                ax.plot(s[:, 0], s[:, 2], ls=ls, marker=mk, lw=1.1, clip_on=False, **mstyle(c, True))
            d = series(f"{base}_{src}", P.records(f"{base}_{src}_det") if fe else main, "det")
            if len(d):
                ax.plot(d[:, 0], d[:, 2], ls=":", marker=mk, lw=0.9, clip_on=False, **mstyle(c, False, ms=4.2))
            print(f"  {src:<12} csf " + "  ".join(f"{int(a)}:{e:.3g}" for a, b, e, k in s))
            print(f"  {src:<12} det " + "  ".join(f"{int(a)}:{b:.0f}->{e:.3g}" for a, b, e, k in d))
        ax.set_title(title, loc="left", pad=2)
        P.panel_label(ax, f"({'abc'[j]})")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.1, 300)
        P.chem_acc(ax, 1)
        ax.set_xlim(7e2, 1.4e7)
        ax.set_xlabel("shots", labelpad=1)
    axes[0].set_ylabel(YLABEL, labelpad=1)
    h = [Line2D([], [], ls=ls, marker=mk, lw=1.1, label=lab, **mstyle(c, True)) for c, ls, mk, lab in SRC_LARGE.values()]
    sub = [Line2D([], [], ls="-", marker="o", lw=1.1, label="CSFs", **mstyle("0.35", True)),
           Line2D([], [], ls=":", marker="o", lw=0.9, label=r"$\alpha\times\beta$ product", **mstyle("0.35", False, ms=4.2)),
           Line2D([], [], ls="none", label=" ")]
    # column-major filling: row 1 the samplers, row 2 the subspaces
    legend(fig, [h[0], sub[0], h[1], sub[1], h[2], sub[2]], ncol=3, bbox_to_anchor=(0.53, 1.0), fontsize=7.5)
    return fig


SHOT_COLOR = {"exact": "#55A868", **COLOR}
SHOT_LABEL = {"exact": "exact ground-state samples", **SAMPLER}
SHOT_PANELS = {"n2_18": ("N$_2$ (10e,18o)", "C_N2_cas10_18", False),
               "fe_can": ("Fe$_2$S$_2$ (22e,16o), canonical", "C_Fe2S2_rohf_can", True),
               "fe_split": ("Fe$_2$S$_2$ (22e,16o), split-localized", "C_Fe2S2_rohf_split", True)}


def shots_panel(ax, key):
    """Error against shots for exact, SKQD and SqDRIFT samples, CSFs and alpha x beta product (one panel of Fig. 5)."""
    title, base, fe = SHOT_PANELS[key]
    for src in ("exact", "skqd", "sqdrift_g50"):
        main = P.records(f"{base}_{src}", f"{base}_{src}_large")
        for sub, rows in (("csf", main), ("det", P.records(f"{base}_{src}_det") if fe else main)):
            s = series(f"{base}_{src}", rows, sub)
            if not len(s):
                continue
            ls, mk, filled, _ = SUBSPACE[sub]
            ax.plot(s[:, 0], s[:, 2], ls=ls, marker=mk, lw=1.1, clip_on=False, **mstyle(SHOT_COLOR[src], filled, ms=3.6))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(7e2, 1.4e7)
    P.chem_acc(ax, 1)
    return title


def shot_legends(src_ax, sub_ax, **kw):
    src = [Line2D([], [], color=SHOT_COLOR[k], lw=4, solid_capstyle="butt", label=SHOT_LABEL[k])
           for k in ("exact", "skqd", "sqdrift_g50")]
    sub = [Line2D([], [], ls=ls, marker=mk, lw=1.1, label=lab, **mstyle("0.25", filled, ms=3.6))
           for ls, mk, filled, lab in SUBSPACE.values()]
    for ax, h in ((src_ax, src), (sub_ax, sub)):
        leg = ax.legend(handles=h, **{"loc": "lower left", "fontsize": 6.2, "handlelength": 2.0, "handletextpad": 0.4,
                                      "borderpad": 0.3, "labelspacing": 0.2, "borderaxespad": 0.4, **P.LEGEND_BOX, **kw})
        leg.get_frame().set_linewidth(LEGEND_LW)


def fig_samplers_col():
    """Fig. 5 of the paper: single column at its natural size (6.6 cm, Werner 2026-12-16), N2 and split-localized Fe2S2
    below each other (canonical Fe2S2 in the SM since 2026-12-16), error against shots for the CSFs of the sampled
    configurations and the alpha x beta product of the sampled strings; colour = sample source (exact samples green,
    SKQD orange, SqDRIFT blue), line and marker = subspace; titles inside, legends in the empty lower-left corners."""
    fig, axes = plt.subplots(2, 1, figsize=(7.6 * P.CM, 7.4 * P.CM), sharex=True, sharey=True,  # larger: legends clear
                             gridspec_kw=dict(hspace=0.06, left=0.165, right=0.97, top=0.985, bottom=0.115))  # of the curves
    for j, (ax, key) in enumerate(zip(axes, ("n2_18", "fe_split"))):
        title = shots_panel(ax, key)
        ax.set_ylim(0.1, 600)  # room for the panel labels top left (2026-12-21)
        ax.set_yticks([0.1, 1, 10, 100])
        ax.text(0.02, 0.95, f"({'ab'[j]}) {title}", transform=ax.transAxes, ha="left", va="top", fontsize=7.5)
        ax.set_ylabel(YLABEL, labelpad=1)
        ax.tick_params(labelsize=7)
    axes[-1].set_xlabel("shots", labelpad=1)
    shot_legends(axes[0], axes[1])
    return fig


def fig_canonical_si():
    """SM figure (2026-12-16): Fe2S2 CAS(22e,16o) in canonical ROHF orbitals, (a) against the subspace dimension as
    Fig. 4, (b) against shots as Fig. 5."""
    fig, axes = plt.subplots(1, 2, figsize=(17 * P.CM, 5.6 * P.CM),
                             gridspec_kw=dict(wspace=0.22, left=0.07, right=0.99, top=0.9, bottom=0.17))
    dim_panel(axes[0], "fe_can", "a")
    axes[0].set_xlabel("subspace dimension", labelpad=1)
    axes[0].set_ylim(0.3, 600)
    axes[0].set_xlim(1e3, 3e6)
    title = shots_panel(axes[1], "fe_can")
    axes[1].set_ylim(0.3, 600)
    axes[1].set_title(title, loc="left", pad=1.5, fontsize=7.5)
    P.panel_label(axes[1], "(b)")
    axes[1].set_xlabel("shots", labelpad=1)
    for ax in axes:
        ax.set_ylabel(YLABEL, labelpad=1)
    shot_legends(axes[1], axes[1])
    axes[1].get_legend().remove()
    src = [Line2D([], [], color=SHOT_COLOR[k], lw=4, solid_capstyle="butt", label=SHOT_LABEL[k])
           for k in ("exact", "skqd", "sqdrift_g50")]
    sub = [Line2D([], [], ls=ls, marker=mk, lw=1.1, label=lab, **mstyle("0.25", filled, ms=3.6))
           for ls, mk, filled, lab in SUBSPACE.values()]
    leg = axes[1].legend(handles=src + sub, loc="lower left", fontsize=6.5, handlelength=2.0, handletextpad=0.4,
                         borderpad=0.3, labelspacing=0.2, borderaxespad=0.4, **P.LEGEND_BOX)
    leg.get_frame().set_linewidth(LEGEND_LW)
    return fig


if __name__ == "__main__":
    for name, make in (("fig7_two", fig7_two), ("figS_shots_rohf", fig8), ("fig_samplers_large", fig_samplers_large), ("fig_samplers_large_prod", fig_samplers_large_prod), ("fig_samplers_col", fig_samplers_col), ("fig_canonical_si", fig_canonical_si)):
        f = make()
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"{name}.{ext}", dpi=200)
        plt.close(f)
        print(HERE / f"{name}.png")
