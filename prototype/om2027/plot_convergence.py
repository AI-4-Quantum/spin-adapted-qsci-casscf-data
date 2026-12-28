"""CASSCF energy error per macroiteration for the OpenMolcas 2027 contribution (N2 CAS(6,6) and CAS(10,10)).

Reads results/n2_cas*_socket_<tag>/iterations.csv (RASSCF energy per macroiteration, written by run_case.sh) and
the native reference from results/n2_cas*_native_native/. Errors below FLOOR (exact within the full determinant
space, SqDRIFT in CAS(6,6)) are not drawn (Werner, 2026-10-20); exact-sample SQD is left out. Style as in Werner's published figures (2026-10-20): matplotlib's default colours, one fixed
colour per solver in both panels, plus marker and line style; open frame without the top and right axis lines (Werner,
2026-10-20), no grid; legend on top.
Usage: python plot_convergence.py  ->  convergence.pdf, convergence.png
       python plot_convergence.py --apl  ->  notes/figures/convergence_apl.pdf, .png (APL supplement): SqDRIFT from the reruns (runs_sqdrift50, diagonal
       terms kept, N = 50, k = 1-3, 100 circuits per k), in the style of the APL paper figures (seaborn deep colours with
       the paper's sampler colours, legend box with shadow, filled markers with a thin black edge, Delta E label)
"""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).parent
APL = "--apl" in sys.argv
DEEP = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860"]  # seaborn deep, as the APL figures
SOLVERS_APL = [  # LUCJ red, SqDRIFT green, SKQD orange as in Figs. 4-5 of the APL paper
    ("sqd", "QSCI (LUCJ)", DEEP[3], "^", "-."),  # QSCI in the APL paper (Werner 2026-12-15)
    ("sqdrift", "SqDRIFT", DEEP[2], "D", (0, (3, 1, 1, 1, 1, 1))),
    ("skqd", "SKQD", DEEP[1], "s", "--"),
    ("vqe", "VQE (UCCSD)", DEEP[4], "o", "-"),
    ("varqite", "VarQITE (UCCSD)", DEEP[5], "v", ":"),
]
FLOOR = 1e-4  # mH
SOLVERS = [  # tag, label, colour, marker, line style: matplotlib's default colours, as in Werner's published figures
    ("sqd", "SQD (LUCJ)", "C0", "o", "-"),
    ("sqdrift", "SqDRIFT", "C1", "s", "-"),
    ("skqd", "SKQD", "C2", "^", "-"),
    ("vqe", "VQE (UCCSD)", "C3", "D", "--"),
    ("varqite", "VarQITE (UCCSD)", "C4", "v", "--"),
]


def energies(run: Path) -> list[float]:
    rows = list(csv.DictReader(open(run / "iterations.csv")))
    return [float(r["energy"]) for r in rows]


def final_energy(run: Path) -> float:
    for line in open(next(p for p in run.glob("*.log") if p.name != "server.log")):
        if "RASSCF root number  1 Total energy" in line:
            return float(line.split()[-1])
    raise RuntimeError(f"no final energy in {run}")


def panel(ax, system: str, title: str):
    ref = final_energy(HERE / "results" / f"n2_{system}_native_native")
    for tag, label, colour, marker, ls in (SOLVERS_APL if APL else SOLVERS):
        run = HERE / "results" / f"n2_{system}_socket_{tag}"
        if APL and tag == "sqdrift":
            run = HERE / "runs_sqdrift50" / "results" / f"n2_{system}_socket_E_{system}_sqdrift50"
        if not (run / "iterations.csv").exists():  # not run (VQE/VarQITE in CAS(10,10)) or still running
            continue
        err = [(e - ref) * 1e3 for e in energies(run)]
        err = [x if x >= FLOOR else float("nan") for x in err]  # not drawn on the log scale
        every = max(1, round(len(err) / 15))  # about 15 markers per curve: long runs (CAS(10,10)) stay readable
        edge = dict(mec="black", mew=0.5) if APL else {}
        ax.plot(range(1, len(err) + 1), err, color=colour, marker=marker, ls=ls, lw=1.2, ms=4, markevery=every,
                label=label, **edge)
    ax.set_yscale("log")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xlabel("macroiteration")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, steps=[1, 2, 5, 10]))
    ax.text(0.0, 1.03, title[:3], transform=ax.transAxes, fontweight="bold", va="bottom", ha="left")
    ax.text(0.09, 1.03, title[4:], transform=ax.transAxes, va="bottom", ha="left")


def main():
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 8, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "font.family": "DejaVu Sans", "pdf.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(17 / 2.54, 7.0 / 2.54), constrained_layout=True)
    panel(axes[0], "cas66", "(a) CAS(6e,6o)")
    panel(axes[1], "cas1010", "(b) CAS(10e,10o)")
    axes[0].set_ylabel(r"$\Delta E$ (mH)" if APL else r"$E - E_\mathrm{CASSCF}$ (mH)")
    handles, labels = axes[0].get_legend_handles_labels()
    box = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0) if APL else dict(frameon=False)
    leg = fig.legend(handles, labels, loc="outside upper center", ncol=len(handles) if len(handles) <= 5 else 3,
                     handlelength=2.6, columnspacing=1.5, **box)
    if APL:
        leg.get_frame().set_linewidth(0.6)
    out = (HERE.parents[1] / "notes" / "figures" / "convergence_apl") if APL else (HERE / "convergence")
    for ext in ("pdf", "png"):
        fig.savefig(f"{out}.{ext}", dpi=300)


if __name__ == "__main__":
    main()
