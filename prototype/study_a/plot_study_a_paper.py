"""Study A figures and table for the paper (CAS(10e,10o) at fixed orbitals, full/results), in the style of
notes/paper/style/style_sheet.md section 5b (as prototype/study_c/plot_study_c.py).

1. study_a_subspaces_casscf: error and <S^2> against the subspace dimension for the CSFs of the sampled configurations
   and the alpha x beta product of the sampled strings (lowest eigenvalue of H, nopen/), exact and SKQD samples, 10 ...
   1e5 shots; N2, Fe2S2 NO, Fe2S2 loc (the CASSCF orbitals; Fig. 3 of the paper until 2026-12-10).
   study_a_subspaces_casscf_penalty: the same with the qiskit-addon-sqd spin penalty. The paper's Fig. 3
   (notes/figures/study_a_subspaces.pdf) now comes from prototype/study_a_orbitals/drafts/plot_fig3_new.py fig3_v3.
2. study_a_samplers: CSF subspace, error against shots (top) and CSFs (bottom), all sample sources.
3. study_a_skqd_settings: SKQD with K = 4 ... 32, dt x 0.5 / x 2 and Trotter, error against CSFs.
4. notes/paper/overleaf/apl/table_ladder.tex: exchange coupling J from one S = 0 sample set (median energies of the CSF
   subspaces of S = 0 ... 5 on the same configurations, linear fit of E(S) - E(0) against S(S+1) with intercept).

Each point: median over the 10 seeds of one shot count (1000 ... 100 000). Usage: python plot_study_a_paper.py [--check]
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
from matplotlib.ticker import FixedLocator  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "full" / "results"
RES_SMALL = HERE / "small" / "results"  # same draws with 10 ... 300 shots added (study_a_subspaces only)
FIG = HERE.parents[1] / "notes" / "figures"
TAB = HERE.parents[1] / "notes" / "paper" / "overleaf" / "apl" / "table_ladder.tex"
CM, HARTREE_CM = 1 / 2.54, 219474.6313632
CHECK = "--check" in sys.argv
plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.7,
    "lines.linewidth": 1.1, "lines.markersize": 4, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "pdf.fonttype": 42, "mathtext.default": "regular"})
FLOOR = 1e-3  # mH; errors below are drawn at the floor
REF = ("0.35", 0.8)  # colour and width of the reference lines (1.6 mH, full space) in study_a_subspaces
SYS = [("N2", "N$_2$, natural orbitals"), ("Fe2S2_NO", "Fe$_2$S$_2$, natural orbitals"),
       ("Fe2S2_loc", "Fe$_2$S$_2$, localized orbitals")]
FULL = {"N2": 2640, "Fe2S2_NO": 19404, "Fe2S2_loc": 19404}
FULL_DET = 63504  # determinants with M_S = 0 in the CAS(10e,10o), the full alpha x beta product
SUB = {"csf": ("csf_n_0", "csf_err_0", "-", "o", True), "det": ("det_n", "det_err", "--", "s", False),
       "detlist": ("detlist_n", "detlist_err", ":", "D", False)}
# sample source -> (task name per system, colour, label)
SRC = {
    "exact": (lambda s: f"A5_{s}_exact", "C0", "exact ground-state samples"),
    "skqd": (lambda s: f"A1_{s}_K16" if s == "N2" else f"A4_{s}_bs_K16", "C1", "SKQD, $K=16$ (N$_2$: RHF, Fe$_2$S$_2$: BS)"),
    "skqd_rhf": (lambda s: None if s == "N2" else f"A1_{s}_K16", "C1", "SKQD from RHF (Fe$_2$S$_2$)"),
    "sqdrift20": (lambda s: f"A6_{s}_N20", "C2", "SqDRIFT, $N=20$"),
    "sqdrift5": (lambda s: f"A6_{s}_N5", "C3", "SqDRIFT, $N=5$"),
    "lucj": (lambda s: f"A5_{s}_lucj", "C4", "LUCJ (RHF, CCSD)"),
    "lucj_uhf": (lambda s: None if s == "N2" else f"A5_{s}_lucj-uhf_bs", "C5", "LUCJ (BS-UHF, Fe$_2$S$_2$)"),
}


def load(name, small=False):
    """Scan records with 1000 ... 100 000 shots from full/results; small=True adds 10 ... 300 shots from
    small/results (prefixes of the same draws, so the shared shot counts agree)."""
    if name is None:
        return []
    rows = []
    for res, lo in ((RES, 1000), (RES_SMALL, 0)) if small else ((RES, 0),):
        files = [res / f"{name}.jsonl"]
        if not files[0].exists():
            files = sorted(res.glob(f"{name}_s[0-9]*.jsonl"))
        hi = 100000 if res == RES else 999
        for f in files:
            rows += [r for r in map(json.loads, open(f)) if r.get("kind") == "scan" and lo <= r["shots"] <= hi]
    return rows


def series(rows, sub, floor=FLOOR):
    nk, ek = SUB[sub][:2]
    by = defaultdict(list)
    for r in rows:
        by[r["shots"]].append((r.get(nk), r.get(ek)))
    out = []
    for s in sorted(by):
        v = by[s]
        if any(e is None for _, e in v):
            continue
        n, e = np.median([n for n, _ in v]), 1e3 * np.median([e for _, e in v])
        if floor is None and sub == "det" and n >= FULL_DET:
            continue  # the alpha x beta product spans the full space (zero error): not shown in study_a_subspaces
        out.append((s, n, e if floor is None else max(e, floor)))
    return np.array(out).reshape(-1, 3)


def draw(ax, rows, color, sub, x="n", ls=None, marker=None, label=None, floor=FLOOR):
    s = series(rows, sub, floor)
    if not len(s):
        return
    _, _, ls0, m0, filled = SUB[sub]
    ax.plot(s[:, 0] if x == "shots" else s[:, 1], s[:, 2], ls=ls or ls0, marker=marker or m0, color=color,
            mfc=color if filled else "white", mew=1.0, label=label, clip_on=False)
    if CHECK:
        print(f"   {color} {sub:8s} " + " ".join(f"{int(a)}:{b:.0f}->{e:.3g}" for a, b, e in s))


def axes_style(ax, lab, title=None, ref=("0.6", 0.6)):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axhline(1.6, color=ref[0], lw=ref[1], ls=":")
    if title:
        ax.set_title(title, loc="left", pad=3)
    ax.text(-0.02, 1.02, f"({lab})", transform=ax.transAxes, fontweight="bold", ha="right", va="bottom", fontsize=9)


RES_NOPEN = HERE / "nopen" / "results"  # alpha x beta product without spin penalty, same draws, 10 ... 1e5 shots
ZERO = 1e-12  # zero error (product = full space): drawn below the axis, the line runs off the bottom edge


def _rows(directory, name):
    files = [directory / f"{name}.jsonl"]
    if not files[0].exists():
        files = sorted(directory.glob(f"{name}_s[0-9]*.jsonl"))
    return [r for f in files for r in map(json.loads, open(f)) if r.get("kind") == "scan" and r["shots"] <= 100000]


def _median_series(rows, nk, ek, sk=None):
    """(dimension, error in mH, <S^2>) per shot count, medians over the seeds; zero errors at ZERO."""
    by = defaultdict(list)
    for r in rows:
        if r.get(nk) is not None and r.get(ek) is not None:
            by[r["shots"]].append(r)
    out = [(np.median([r[nk] for r in v]), max(1e3 * np.median([r[ek] for r in v]), ZERO),
            0.0 if sk is None else np.median([r[sk] for r in v])) for _, v in sorted(by.items())]
    return np.array(out).reshape(-1, 3)


def _line(ax, x, y, color, ls, marker, filled, ylo=None):
    """Line clipped at the axes (so it can run off the bottom), markers only for points inside the y range."""
    ax.plot(x, y, color=color, ls=ls, lw=1.1, clip_on=True)
    m = np.ones(len(y), bool) if ylo is None else y >= ylo
    ax.plot(x[m], y[m], ls="none", marker=marker, color=color, mfc=color if filled else "white", mew=1.0,
            clip_on=False)


def fig_subspaces(penalty=False):
    """Error and <S^2> against the subspace dimension: CSFs of the sampled configurations and the alpha x beta product
    of the sampled strings (lowest eigenvalue of H, or with the qiskit-addon-sqd spin penalty), exact ground-state and
    SKQD samples; separate <S^2> axis for N2."""
    ylim = (5e-5, 3e3)
    fig = plt.figure(figsize=(17 * CM, 10.5 * CM))
    gs = fig.add_gridspec(2, 3, height_ratios=(1.6, 1))
    axes = np.empty((2, 3), dtype=object)
    for j in range(3):
        axes[0, j] = fig.add_subplot(gs[0, j], sharey=axes[0, 0] if j else None)
        axes[1, j] = fig.add_subplot(gs[1, j], sharex=axes[0, j], sharey=axes[1, 1] if j == 2 else None)
    for j, (s, title) in enumerate(SYS):
        ax_e, ax_s = axes[0, j], axes[1, j]
        for src in ("exact", "skqd"):
            name, color = SRC[src][0](s), SRC[src][1]
            csf = _median_series(load(name, small=True), "csf_n_0", "csf_err_0")
            prod_rows = load(name, small=True) if penalty else _rows(RES_NOPEN, name)
            prod = _median_series(prod_rows, "det_n", "det_err", "det_S2")
            _line(ax_e, csf[:, 0], csf[:, 1], color, "-", "o", True, ylo=ylim[0])
            _line(ax_e, prod[:, 0], prod[:, 1], color, "--", "s", False, ylo=ylim[0])
            _line(ax_s, prod[:, 0], prod[:, 2], color, "--", "s", False)
            if CHECK:
                print(f"[{s} {src}] csf " + " ".join(f"{n:.0f}:{e:.3g}" for n, e, _ in csf))
                print(f"[{s} {src}] product " + " ".join(f"{n:.0f}:{e:.3g}/{x:.2f}" for n, e, x in prod))
        ax_e.set_yscale("log")
        ax_e.set_ylim(*ylim)
        ax_e.axhline(1.6, color=REF[0], lw=REF[1], ls=":")
        if s == "N2":
            ax_s.set_ylim(-0.005, 0.1)
        else:
            ax_s.set_ylim(-0.2, 5.4)
            ax_s.set_yticks([0, 1, 2, 3, 4, 5])
        ax_s.axhline(0, color="0.25", lw=1.1)
        for ax in (ax_e, ax_s):
            ax.set_xscale("log")
            ax.set_xlim(1, 1e5)
            ax.axvline(FULL[s], color=REF[0], lw=REF[1], ls=":")
        ax_s.set_xlabel("subspace dimension")
        plt.setp(ax_e.get_xticklabels(), visible=False)
        if j:
            plt.setp(ax_e.get_yticklabels(), visible=False)
        if j == 2:
            plt.setp(ax_s.get_yticklabels(), visible=False)
        ax_e.set_title(title, loc="left", pad=3)
        ax_e.text(-0.02, 1.02, f"({'abc'[j]})", transform=ax_e.transAxes, fontweight="bold", ha="right",
                  va="bottom", fontsize=9)
    axes[0, 0].set_ylabel("|E − E$_{ref}$| (mH)")
    axes[1, 0].set_ylabel(r"$\langle S^2\rangle$")
    axes[0, 0].yaxis.set_major_locator(FixedLocator([1e-4, 1e-2, 1e0, 1e2]))
    axes[0, 0].text(1.2, 1.6 / 1.25, "1.6 mH", color=REF[0], ha="left", va="top")
    axes[0, 0].text(FULL["N2"] * 1.12, 1e-2, "all CSFs", color=REF[0], ha="left", va="center", rotation=90)
    axes[1, 1].text(1.3, 0.25, "CSFs", color="0.25", ha="left", va="bottom")
    prod_label = r"$\alpha\times\beta$ product of the sampled strings" + (", spin penalty" if penalty else "")
    handles = [Line2D([], [], color=SRC[k][1], lw=5, solid_capstyle="butt", label=l)
               for k, l in (("exact", "exact ground-state samples"), ("skqd", "SKQD samples"))]
    handles += [Line2D([], [], color="0.25", ls="-", marker="o", label="CSFs of the sampled configurations"),
                Line2D([], [], color="0.25", ls="--", marker="s", mfc="white", label=prod_label)]
    fig.legend(handles=handles, loc="upper center", ncol=2, frameon=False, columnspacing=3.0, handlelength=2.6)
    fig.tight_layout(rect=(0, 0, 1, 0.86), h_pad=0.6, w_pad=0.8)
    return fig


def fig_samplers():
    fig, axes = plt.subplots(2, 3, figsize=(17 * CM, 11.5 * CM), sharey=True)
    order = ("exact", "skqd", "skqd_rhf", "lucj", "lucj_uhf", "sqdrift5", "sqdrift20")
    for j, (s, title) in enumerate(SYS):
        if CHECK:
            print(f"[column {j}] {s}")
        for src in order:
            rows = load(SRC[src][0](s))
            ls = "--" if src == "skqd_rhf" else "-"
            mk = "^" if src == "lucj_uhf" else "o"
            draw(axes[0, j], rows, SRC[src][1], "csf", x="shots", ls=ls, marker=mk)
            draw(axes[1, j], rows, SRC[src][1], "csf", ls=ls, marker=mk)
        axes_style(axes[0, j], "abc"[j], title)
        axes_style(axes[1, j], "def"[j])
        axes[0, j].set_xlabel("shots")
        axes[1, j].set_xlabel("CSFs in the subspace (S = 0)")
        axes[1, j].set_xlim(10, 3e4)
        for ax in axes[:, j]:
            ax.set_ylim(FLOOR * 0.7, 1e3)
    for ax in axes[:, 0]:
        ax.set_ylabel("|E − E$_{ref}$| (mH)")
    h = [Line2D([], [], color=SRC[k][1], ls="--" if k == "skqd_rhf" else "-", marker="^" if k == "lucj_uhf" else "o",
                label=SRC[k][2]) for k in order]
    fig.legend(handles=h, loc="upper center", ncol=3, frameon=False, columnspacing=1.5, handlelength=2.6)
    fig.tight_layout(rect=(0, 0, 1, 0.86), h_pad=1.2, w_pad=0.8)
    return fig


def fig_settings():
    fig, axes = plt.subplots(1, 3, figsize=(17 * CM, 6.8 * CM), sharey=True)
    sets = [("K4", "C0", "-", "o", "$K=4$"), ("K8", "C1", "-", "o", "$K=8$"), ("K16", "C2", "-", "o", "$K=16$"),
            ("K32", "C3", "-", "o", "$K=32$"), ("dt0.5", "C4", "--", "v", r"$K=16$, $\Delta t\times0.5$"),
            ("dt2", "C5", "--", "^", r"$K=16$, $\Delta t\times2$"), ("trotter", "k", ":", "x", "$K=16$, Trotter")]
    for ax, lab, (s, title) in zip(axes, "abc", SYS):
        for tag, c, ls, mk, _ in sets:
            name = (f"A1_{s}_{tag}" if tag.startswith("K") else f"A2_{s}_{tag}" if tag.startswith("dt")
                    else f"A3_{s}_trotter") if s == "N2" else f"A4_{s}_bs_{tag}"
            draw(ax, load(name), c, "csf", ls=ls, marker=mk)
        draw(ax, load(f"A5_{s}_exact"), "0.5", "csf", ls="-", marker="s")
        axes_style(ax, lab, title)
        ax.set_xlim(10, 3e3 if s == "N2" else 3e3)
        ax.set_ylim(FLOOR * 0.7, 1e3)
        ax.set_xlabel("CSFs in the subspace (S = 0)")
    axes[0].set_ylabel("|E − E$_{ref}$| (mH)")
    h = [Line2D([], [], color=c, ls=ls, marker=mk, label=l) for _, c, ls, mk, l in sets]
    h.append(Line2D([], [], color="0.5", marker="s", label="exact ground-state samples"))
    fig.legend(handles=h, loc="upper center", ncol=4, frameon=False, columnspacing=1.5, handlelength=2.6)
    fig.tight_layout(rect=(0, 0, 1, 0.76), w_pad=0.8)
    return fig


LADDER_LABEL = {"exact": "exact ground state", "skqd": "SKQD, BS, $K=16$", "lucj_uhf": "LUCJ, BS-UHF",
                "sqdrift5": "SqDRIFT, $N=5$"}


def ladder_table():
    """J from median energies E(S) of the CSF subspaces on one S = 0 sample set (Fe2S2 loc and NO)."""
    def fit(e):  # e: {S: energy}
        s = np.array(sorted(e))
        x, y = s * (s + 1), np.array([e[k] for k in s]) - e[0]
        return np.polyfit(x, y, 1)[0] * HARTREE_CM
    lines = [r"\begin{tabular}{llrrrrr}", r"\hline\hline",
             r"orbitals & samples & $10^3$ & $3\times10^3$ & $10^4$ & $3\times10^4$ & $10^5$ \\", r"\hline"]
    for s, label in (("Fe2S2_loc", "localized"), ("Fe2S2_NO", "natural")):
        ref = {}
        for r in map(json.loads, open(RES / f"A5_{s}_exact.jsonl")):
            if r.get("kind") == "reference":
                ref[r["stot"] // 2] = r["energy"]
        jref = fit(ref)
        for src in ("exact", "skqd", "lucj_uhf", "sqdrift5"):
            rows = load(SRC[src][0](s))
            cells = []
            for shots in (1000, 3000, 10000, 30000, 100000):
                v = [r for r in rows if r["shots"] == shots]
                e, worst = {}, 0.0
                for S in range(6):
                    es = [r.get(f"csf_E_{2 * S}") for r in v]
                    if es and all(x is not None for x in es):
                        e[S] = float(np.median(es))
                        worst = max(worst, float(np.median([r[f"csf_err_{2 * S}"] for r in v])))
                ok = len(e) == 6 and worst < 0.010  # every state of the ladder within 10 mH
                cells.append(f"{fit(e):.1f}" if ok else "--")
            lines.append(f"{label} & {LADDER_LABEL[src]} & " + " & ".join(cells) + r" \\")
        lines.append(rf"\multicolumn{{2}}{{l}}{{exact ({label})}} & \multicolumn{{5}}{{c}}{{{jref:.1f}}} \\")
    lines += [r"\hline\hline", r"\end{tabular}", ""]
    TAB.write_text("\n".join(lines))
    print("\n".join(lines))


def main():
    for name, make in (("study_a_subspaces_casscf", fig_subspaces),
                       ("study_a_subspaces_casscf_penalty", lambda: fig_subspaces(penalty=True)),
                       ("study_a_samplers_paper", fig_samplers), ("study_a_skqd_settings_paper", fig_settings)):
        fig = make()
        for ext in ("pdf", "png"):
            fig.savefig(FIG / f"{name}.{ext}", dpi=300)
        plt.close(fig)
        print(FIG / f"{name}.pdf")
    # Table II now from study_a_orbitals/drafts/table_ladder_new.py (ROHF and CASSCF bases, 2026-12-14)


if __name__ == "__main__":
    main()
