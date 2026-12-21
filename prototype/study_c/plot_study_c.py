"""Study C figures for the paper: fixed orbitals, large active spaces (N2 CAS(10e,18o)/(10e,20o) in SCF orbitals,
[Fe2S2(SCH3)4]2- CAS(22e,16o) in natural and split-localized orbitals).

1. study_c_subspaces: error against subspace dimension for the three subspaces built from the same samples (CSFs of
   the sampled configurations, alpha x beta product of the sampled strings, CSFs of the product's configurations),
   samples from the exact ground state, SKQD and SqDRIFT (N = 20).
2. study_c_samplers: CSF subspace only; error against shots (top) and against CSFs (bottom) for all sample sources,
   N2 CAS(10e,20o) dashed next to CAS(10e,18o), and the projector split of Fe2S2 next to the occupation split.

Each point is the median over the seeds that exist for that set (scans/*.jsonl; a point is drawn only where all seeds
of the set were solved). Style as in notes/paper/style/style_sheet.md, section 5b: matplotlib default colours (one per
sample source), line style and marker per subspace, open frame, no grid, 8 pt type, 17 cm wide.

Usage: python plot_study_c.py [--check]  -> notes/figures/study_c_*.pdf and .png; --check prints the plotted series
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
SCANS = HERE / "scans"
FIG = HERE.parents[1] / "notes" / "figures"
CM = 1 / 2.54
CHECK = "--check" in sys.argv

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
    "lines.linewidth": 1.1, "lines.markersize": 4, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "pdf.fonttype": 42, "font.family": "sans-serif",
    "mathtext.default": "regular",
})
SOURCE = {"exact": "C0", "skqd": "C1", "sqdrift_g20": "C2", "sqdrift_g5": "C3"}
DEEP = {"exact": "#4C72B0", "skqd": "#DD8452", "sqdrift_g50": "#55A868"}  # colours of Figs. 3-5 (seaborn 'deep')
LEGEND_BOX = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0)  # as in Werner's papers
SUBSPACE = {  # key in the records -> (n key, error key, line style, marker, filled)
    "csf": ("csf_n_0", "csf_err_0", "-", "o", True),
    "det": ("det_n", "det_err", "--", "s", False),
    "csfprod": ("csf_prod_n", "csf_prod_err", "-.", "^", True),
}
FE = "[Fe$_2$S$_2$(SCH$_3$)$_4$]$^{2-}$"
# full S = 0 spaces of the target irrep (Ag; C1 for the split basis), counted from the FCIDUMPs
FULL_CSF = {"N2_18": 2_082_144, "N2_20": 6_583_040, "no": 1_127_588, "split_occupation": 4_504_864}


def records(*names):
    rows = []
    for name in names:
        f = SCANS / f"{name}.jsonl"
        if f.exists():
            rows += [r for r in map(json.loads, open(f)) if r.get("kind") == "scan"]
    return rows


def series(rows, subspace):
    """Median subspace size and error (mH) per shot count, over all seeds; None if any seed was not solved."""
    nk, ek = SUBSPACE[subspace][:2]
    by = defaultdict(list)
    for r in rows:
        by[r["shots"]].append((r.get(nk), r.get(ek)))
    out = []
    for shots in sorted(by):
        v = by[shots]
        if any(e is None for _, e in v):
            continue
        out.append((shots, np.median([n for n, _ in v]), 1e3 * np.median([e for _, e in v]), len(v)))
    return np.array(out).reshape(-1, 4)


def draw(ax, rows, source, subspace, x="n", label=None, ls=None, alpha=1.0, name="", colors=None, edge=False):
    s = series(rows, subspace)
    if not len(s):
        return
    _, _, ls0, marker, filled = SUBSPACE[subspace]
    c = (colors or SOURCE)[source]
    mk = dict(mec="black", mew=0.5) if (edge and filled) else dict(mew=1.0)
    ax.plot(s[:, 0] if x == "shots" else s[:, 1], s[:, 2], ls=ls or ls0, marker=marker, color=c,
            mfc=c if filled else "white", **mk, label=label, alpha=alpha, clip_on=False)
    if CHECK:
        print(f"  {name:<34} {source:<12} {subspace:<8} " + "  ".join(
            f"{int(a)}:{b:.0f}->{e:.3g}({int(k)})" for a, b, e, k in s))


def panel_label(ax, text):
    ax.text(-0.02, 1.02, text, transform=ax.transAxes, fontweight="bold", ha="right", va="bottom", fontsize=9)


def chem_acc(ax, xlo):
    ax.axhline(1.6, color="0.6", lw=0.6, ls=":")


def full_space(ax, n, ytext):
    ax.axvline(n, color="0.6", lw=0.6, ls=":")
    ax.text(n * 1.15, ytext, "all CSFs", fontsize=8, color="0.35", ha="left", va="bottom")


# ---------------------------------------------------------------------------------------------------------------
def fig_subspaces():
    fig, axes = plt.subplots(2, 2, figsize=(17 * CM, 12.5 * CM), sharey=True)
    panels = [
        ("N2_18", "N$_2$ CAS(10e,18o), RHF orbitals", "C_N2_cas10_18", ["exact", "skqd", "sqdrift_g20"]),
        ("N2_20", "N$_2$ CAS(10e,20o), RHF orbitals", "C_N2_cas10_20", ["exact", "skqd"]),
        ("no", f"{FE} CAS(22e,16o), natural orbitals", "C_Fe2S2_no", ["exact", "skqd", "sqdrift_g20"]),
        ("split_occupation", f"{FE} CAS(22e,16o), split-localized", "C_Fe2S2_split_occupation",
         ["exact", "skqd", "sqdrift_g20"]),
    ]
    for ax, lab, (key, title, base, sources) in zip(axes.flat, "abcd", panels):
        if CHECK:
            print(f"[{lab}] {title}")
        for src in sources:
            main = records(f"{base}_{src}", f"{base}_{src}_large")
            draw(ax, main, src, "csf", name=title)
            det = main if key.startswith("N2") else records(f"{base}_{src}_det")
            draw(ax, det, src, "det", name=title)
            draw(ax, records(f"{base}_{src}_csfprod"), src, "csfprod", name=title)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(60, 3e7)
        ax.set_ylim(0.08, 800)
        chem_acc(ax, 60)
        full_space(ax, FULL_CSF[key], 0.1)
        ax.set_title(title, loc="left", pad=3)
        panel_label(ax, f"({lab})")
    for ax in axes[1]:
        ax.set_xlabel("subspace dimension (CSFs or determinants)")
    for ax in axes[:, 0]:
        ax.set_ylabel("|E − E$_{ref}$| (mH)")
    src = [Line2D([], [], color=SOURCE[s], lw=5, solid_capstyle="butt", label=l) for s, l in
           (("exact", "exact ground-state samples"), ("skqd", "SKQD samples"), ("sqdrift_g20", "SqDRIFT samples (N = 20)"))]
    sub = [Line2D([], [], color="0.25", ls=ls, marker=m, mfc="0.25" if f else "white", label=l) for (ls, m, f), l in
           (((SUBSPACE["csf"][2:]), "CSFs of the sampled configurations"),
            ((SUBSPACE["det"][2:]), r"$\alpha\times\beta$ product of the sampled strings"),
            ((SUBSPACE["csfprod"][2:]), r"CSFs of the configurations of the $\alpha\times\beta$ product"))]
    fig.legend(handles=src + sub, loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0),
               columnspacing=3.0, handlelength=2.6)  # column 1: sample sources, column 2: subspaces
    fig.tight_layout(rect=(0, 0, 1, 0.87), h_pad=1.2, w_pad=1.0)
    return fig


# ---------------------------------------------------------------------------------------------------------------
def fig_samplers():
    fig, axes = plt.subplots(2, 3, figsize=(17 * CM, 11.5 * CM), sharey=True)
    cols = [
        ("N$_2$, RHF orbitals", [("C_N2_cas10_18", "-"), ("C_N2_cas10_20", "--")],
         ["exact", "skqd", "sqdrift_g20"]),
        ("Fe$_2$S$_2$, natural orbitals", [("C_Fe2S2_no", "-")], ["exact", "skqd", "sqdrift_g20", "sqdrift_g5"]),
        ("Fe$_2$S$_2$, split-localized", [("C_Fe2S2_split_occupation", "-"), ("C_Fe2S2_split_projector", ":")],
         ["exact", "skqd", "sqdrift_g20", "sqdrift_g5"]),
    ]
    for j, (title, bases, sources) in enumerate(cols):
        if CHECK:
            print(f"[column {j}] {title}")
        for base, ls in bases:
            for src in sources:
                rows = records(f"{base}_{src}", f"{base}_{src}_large")
                if not rows:
                    continue
                draw(axes[0, j], rows, src, "csf", x="shots", ls=ls, name=base)
                draw(axes[1, j], rows, src, "csf", x="n", ls=ls)
        axes[0, j].set_title(title, loc="left", pad=3)
        for i, ax in enumerate(axes[:, j]):
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_ylim(0.2, 400)
            chem_acc(ax, 1)
            panel_label(ax, f"({'abcdef'[3 * i + j]})")
        axes[0, j].set_xlim(6e2, 1.6e7)
        axes[1, j].set_xlim(60, 1e6)
        axes[0, j].set_xlabel("shots")
        axes[1, j].set_xlabel("CSFs in the subspace (S = 0)")
    for ax in axes[:, 0]:
        ax.set_ylabel("|E − E$_{ref}$| (mH)")
    h = [Line2D([], [], color=SOURCE[s], marker="o", label=l) for s, l in
         (("exact", "exact ground-state samples"), ("skqd", "SKQD samples"),
          ("sqdrift_g20", "SqDRIFT, N = 20"), ("sqdrift_g5", "SqDRIFT, N = 5"))]
    h += [Line2D([], [], color="0.25", ls="--", label="N$_2$ CAS(10e,20o)"),
          Line2D([], [], color="0.25", ls=":", label="Fe$_2$S$_2$ projector split")]
    fig.legend(handles=h, loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0), columnspacing=2.0,
               handlelength=2.6)
    fig.tight_layout(rect=(0, 0, 1, 0.9), h_pad=1.2, w_pad=0.8)
    return fig


def fig_subspaces_v2():
    """Draft 2026-12-11: without the CSFs of the product configurations, SqDRIFT N = 50 (diagonal terms kept), style of
    Figs. 3-5."""
    fig, axes = plt.subplots(2, 2, figsize=(17 * CM, 11.5 * CM), sharey=True)
    panels = [
        ("N2_18", "N$_2$ CAS(10e,18o), RHF orbitals", "C_N2_cas10_18", ["exact", "skqd", "sqdrift_g50"]),
        ("N2_20", "N$_2$ CAS(10e,20o), RHF orbitals", "C_N2_cas10_20", ["exact", "skqd"]),
        ("no", f"{FE} CAS(22e,16o), natural orbitals", "C_Fe2S2_no", ["exact", "skqd", "sqdrift_g50"]),
        ("split_occupation", f"{FE} CAS(22e,16o), split-localized", "C_Fe2S2_split_occupation",
         ["exact", "skqd", "sqdrift_g50"]),
    ]
    for ax, lab, (key, title, base, sources) in zip(axes.flat, "abcd", panels):
        if CHECK:
            print(f"[{lab}] {title}")
        for src in sources:
            main = records(f"{base}_{src}", f"{base}_{src}_large")
            draw(ax, main, src, "csf", name=title, colors=DEEP, edge=True)
            det = main if key.startswith("N2") else records(f"{base}_{src}_det")
            draw(ax, det, src, "det", name=title, colors=DEEP, edge=True)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(60, 3e7)
        ax.set_ylim(0.08, 800)
        chem_acc(ax, 60)
        full_space(ax, FULL_CSF[key], 0.1)
        ax.set_title(title, loc="left", pad=3)
        panel_label(ax, f"({lab})")
    for ax in axes[1]:
        ax.set_xlabel("subspace dimension (CSFs or determinants)")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\Delta E$ (mH)")
    src = [Line2D([], [], color=DEEP[s], lw=5, solid_capstyle="butt", label=l) for s, l in
           (("exact", "exact ground-state samples"), ("skqd", "SKQD samples"), ("sqdrift_g50", "SqDRIFT samples ($N=50$)"))]
    sub = [Line2D([], [], color="0.25", ls="-", marker="o", mec="black", mew=0.5, label="CSFs of the sampled configurations"),
           Line2D([], [], color="0.25", ls="--", marker="s", mfc="white", label=r"$\alpha\times\beta$ product of the sampled strings")]
    leg = fig.legend(handles=src + sub, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.995), columnspacing=3.0,
                     handlelength=2.6, **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(rect=(0, 0, 1, 0.86), h_pad=1.2, w_pad=1.0)
    return fig


def main():
    for name, make in (("study_c_subspaces", fig_subspaces), ("study_c_samplers", fig_samplers)):
        fig = make()
        for ext in ("pdf", "png"):
            fig.savefig(FIG / f"{name}.{ext}", dpi=300)
        plt.close(fig)
        print(FIG / f"{name}.pdf")


if __name__ == "__main__":
    if "v2" in sys.argv:
        (HERE / "drafts").mkdir(exist_ok=True)
        f = fig_subspaces_v2()
        for ext in ("pdf", "png"):
            f.savefig(HERE / "drafts" / f"fig6_v2.{ext}", dpi=200)
        print(HERE / "drafts" / "fig6_v2.png")
    else:
        main()
