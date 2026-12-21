#!/usr/bin/env python3
"""Figure of the SqDRIFT hardware runs (project .venv): Delta E of the CSF subspace of the sampled configurations against
the number of shots, for the hardware shots (hw_analyse.py), the same circuits simulated without noise and uniform
random bitstrings with the same number of shots (hw_noisefree.py, medians over the sample draws); subsets = the first m
shots of every circuit. Style as the fixed-orbital figures of the paper (prototype/study_a_orbitals/drafts).

Usage: python hw_plot.py [--with-random] -> hw/fig_hw.png, .pdf (the paper's Fig. 6 now comes from hw_plot_ref.py)
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R = HERE.parents[2]
sys.path.insert(0, str(R / "prototype" / "study_a"))
import plot_study_a_paper as P  # noqa: E402  (rcParams, axes_style)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

RUNS = (("N2_rhf_N50_s0_k500", "N$_2$ (10e,10o), RHF, $N=50$"),
        ("Fe2S2_rohf_loc_N50_s0_k500", "Fe$_2$S$_2$ (10e,10o), localized, $N=50$"),
        ("Fe2S2_rohf_N20_s0_k100", "Fe$_2$S$_2$ (10e,10o), canonical, $N=20$"))
STYLE = {  # kind -> colour, line style, marker, label
    "hardware": ("#4C72B0", "-", "o", "hardware"),  # deep blue (black = SKQD from RHF in Fig. 5)
    "ideal": ("#55A868", (0, (3, 1, 1, 1, 1, 1)), "D", "noise-free"),
    "random": ("#8C8C8C", ":", "^", "random bitstrings"),
}
PAPER_KINDS = ("hardware", "ideal")  # the paper figure leaves out the random bitstrings
XLIM = {"N2_rhf_N50_s0_k500": (1e3, 1.5e6), "Fe2S2_rohf_loc_N50_s0_k500": (1.2e3, 1.3e4),
        "Fe2S2_rohf_N20_s0_k100": (2e2, 1.5e6)}  # own shot axis per panel (less white space)
TICKS = {  # panels spanning less than a decade: explicit major ticks, no minor labels
    "N2_rhf_N50_s0_k500": dict(y=([2, 5, 10, 20], ["2", "5", "10", "20"])),
    "Fe2S2_rohf_loc_N50_s0_k500": dict(y=([0.3, 0.5, 1, 2], ["0.3", "0.5", "1", "2"]),
                                       x=([2e3, 5e3, 1e4], [r"$2\times10^3$", r"$5\times10^3$", r"$10^4$"])),
}
LEGEND_BOX = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0)
EDGE = dict(mec="black", mew=0.5)


def series(label, kind):
    d = HERE / "hw" / label
    if kind == "hardware":
        scan = json.loads((d / "analysis.json").read_text())["scan"]
        return np.array([(s["shots"], 1e3 * s["err"]) for s in scan if s["err"] is not None])
    f = d / f"noisefree_{kind}.json"
    if not f.exists():
        return None
    scan = json.loads(f.read_text())["scan"]
    rows = [(s["shots"], 1e3 * np.median([e for e in s["err"] if e is not None])) for s in scan
            if s["err"] and all(e is not None for e in s["err"])]
    return np.array(rows) if rows else None


def main():
    kinds = PAPER_KINDS if "--with-random" not in sys.argv else tuple(STYLE)
    fig, axes = plt.subplots(3, 1, figsize=(8.5 * P.CM, 11.0 * P.CM))
    for ax, (label, title), lab in zip(axes, RUNS, "abc"):
        for kind in kinds:
            color, ls, mk, _ = STYLE[kind]
            v = series(label, kind)
            if v is None:
                continue
            ax.plot(v[:, 0], v[:, 1], color=color, ls=ls, marker=mk, ms=4, clip_on=False, **EDGE,
                    zorder=3 if kind == "hardware" else 2)
            print(f"[{label} {kind}] " + " ".join(f"{int(a)}:{b:.3g}" for a, b in v))
        P.axes_style(ax, lab, title)
        ax.set_xlim(*XLIM[label])
        ax.set_ylabel(r"$\Delta E$ (mH)")
        for axis, (ticks, labels) in TICKS.get(label, {}).items():
            a = ax.yaxis if axis == "y" else ax.xaxis
            a.set_minor_formatter(NullFormatter())
            a.set_ticks(ticks, labels)
    axes[-1].set_xlabel("shots")
    h = [Line2D([], [], color=STYLE[k][0], ls=STYLE[k][1], marker=STYLE[k][2], ms=4, label=STYLE[k][3], **EDGE)
         for k in kinds]
    leg = fig.legend(handles=h, loc="upper center", ncol=len(kinds), columnspacing=1.2, handlelength=2.4,
                     handletextpad=0.4, borderpad=0.35, bbox_to_anchor=(0.5, 0.99), **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(rect=(0, 0, 1, 0.935), h_pad=0.6)
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "hw" / f"fig_hw.{ext}", dpi=200)
        # the paper's Fig. 6 comes from hw_plot_ref.py since 2026-12-14
    print(HERE / "hw" / "fig_hw.png")


if __name__ == "__main__":
    main()
