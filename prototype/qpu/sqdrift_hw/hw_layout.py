#!/usr/bin/env python3
"""Qubit layout of the SqDRIFT hardware runs on ibm_chicago (project .venv; reads hw/<label>/circuits.json and the device
snapshot of its run_dir, nothing is submitted).

The device is a square lattice of 12 rows of 10 qubits (qubit q at row q // 10, column q % 10, 218 couplers). Each run
uses a fixed region of 20 qubits: virtual (Jordan-Wigner) qubit v is physical qubit region[v], v = 0 ... 9 the alpha
and v = 10 ... 19 the beta spin orbitals of the active orbitals 0 ... 9.

draw(ax, label, small=False, rows=None): the device (or the given rows of it) with the region of one run (alpha blue,
beta orange, or the given colors; couplers inside the region dark), with orbital indices unless small. stats(label): medians of the calibration data on the region.

Usage: python hw_layout.py -> hw/fig_layout.{png,pdf} and notes/figures/qpu_layout.{png,pdf} (SI figure; (d): the 32-qubit
       block of the CAS(22e,16o) run, without orbital labels, since its circuits use Qiskit's SABRE layout), stats on stdout
"""

import json
from pathlib import Path

import numpy as np

import hw_plot as W

HERE = Path(__file__).resolve().parent
plt = W.plt
P = W.P
ALPHA, BETA = "#4C72B0", "#DD8452"  # seaborn deep C0 / C1, as the paper figures
NCOL = 10


def load(label):
    meta = json.loads((HERE / "hw" / label / "circuits.json").read_text())
    snap = json.loads(((HERE / meta["run_dir"]) / "snapshot.json").read_text())
    return meta, snap


def xy(q):
    return q % NCOL, -(q // NCOL)


def draw(ax, label, small=False, rows=None, colors=(ALPHA, BETA), single=None, dots=(7, 1.2)):
    """single: one colour for all qubits of the region, no orbital labels (a region in which Qiskit chooses the
    assignment of the spin orbitals per circuit); dots: marker areas of the used and the other qubits (small only)."""
    meta, snap = load(label)
    region = [int(q) for q in meta["region"]]
    n = len(region) // 2
    inside = set(region)
    for e in snap["edges"]:
        a, b = e["q"]
        (x1, y1), (x2, y2) = xy(a), xy(b)
        used = a in inside and b in inside
        ax.plot([x1, x2], [y1, y2], color="0.15" if used else "0.82", lw=(0.7 if small else 1.6) if used else (0.3 if small else 0.7),
                zorder=2 if used else 1, solid_capstyle="round")
    rest = [q for q in range(snap["num_qubits"]) if q not in inside]
    ax.scatter(*np.array([xy(q) for q in rest]).T, s=dots[1] if small else 9, color="0.75", zorder=3, lw=0)
    for v, q in enumerate(region):
        x, y = xy(q)
        c = single or (colors[0] if v < n else colors[1])
        ax.scatter([x], [y], s=dots[0] if small else 120, color=c, edgecolor="black", lw=0.2 if small else 0.5, zorder=4)
        if not small and single is None:
            ax.text(x, y, str(v % n), ha="center", va="center", fontsize=6.5, color="white", zorder=5, fontweight="bold")
    ax.set_xlim(-0.6, NCOL - 0.4)
    lo, hi = rows or (0, snap["num_qubits"] // NCOL - 1)  # rows shown
    ax.set_ylim(-hi - 0.6, -lo + 0.6)
    ax.set_aspect("equal")
    if small:  # inset: white background over grid lines of the host panel, no frame
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_facecolor("white")
        for sp in ax.spines.values():
            sp.set_visible(False)
    else:
        ax.axis("off")


def stats(label):
    meta, snap = load(label)
    region = [int(q) for q in meta["region"]]
    inside = set(region)
    qp = {q["id"]: q for q in snap["qubits"]}
    cz = [e["error"] for e in snap["edges"] if e["q"][0] in inside and e["q"][1] in inside]
    med = lambda key, f=1.0: float(np.median([qp[q][key] for q in region])) * f  # noqa: E731
    return dict(label=label, region=region, couplers=len(cz), cz_error=float(np.median(cz)), readout_error=med("readout_error"),
                sx_error=med("sx_error"), t1_us=med("t1", 1e6), t2_us=med("t2", 1e6), calibration_time=snap["calibration_time"],
                taken_at=snap["taken_at"], family=snap["family"], revision=snap["revision"])


BLOCK = "#8172B3"  # seaborn deep C4: the 32-qubit block of the CAS(22e,16o)
RUN22 = "Fe2S2_22_split_N50_s0_k500"


def main():
    titles = ["(a) N$_2$, RHF orbitals", "(b) Fe$_2$S$_2$, localized ROHF orbitals", "(c) Fe$_2$S$_2$, canonical ROHF orbitals"]
    fig = plt.figure(figsize=(17 * P.CM, 9.4 * P.CM))
    gs = fig.add_gridspec(2, 3, height_ratios=[5, 8], hspace=0.12, wspace=0.04, left=0.01, right=0.99, top=0.95,
                          bottom=0.01)
    for j, ((label, _), title) in enumerate(zip(W.RUNS, titles)):
        ax = fig.add_subplot(gs[0, j])
        draw(ax, label, rows=(7, 11))  # the three 20-qubit regions lie in the lowest five of the twelve rows
        ax.set_title(title, fontsize=8, loc="left", pad=2)
        print(json.dumps(stats(label)))
    ax = fig.add_subplot(gs[1, 0])
    draw(ax, RUN22, rows=(4, 11), single=BLOCK)
    ax.set_title("(d) Fe$_2$S$_2$, CAS(22e,16o), split-localized ROHF orbitals", fontsize=8, loc="left", pad=2)
    print(json.dumps(stats(RUN22)))
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls="", marker="o", ms=7, color=ALPHA, mec="black", mew=0.5, label=r"$\alpha$ spin orbital"),
         Line2D([], [], ls="", marker="o", ms=7, color=BETA, mec="black", mew=0.5, label=r"$\beta$ spin orbital"),
         Line2D([], [], ls="", marker="o", ms=7, color=BLOCK, mec="black", mew=0.5, label="qubit of the 32-qubit region"),
         Line2D([], [], color="0.15", lw=1.6, label="coupler in the region"),
         Line2D([], [], ls="", marker="o", ms=3, color="0.75", label="unused qubit")]
    leg_ax = fig.add_subplot(gs[1, 1:])
    leg_ax.axis("off")
    leg = leg_ax.legend(handles=h, loc="center left", bbox_to_anchor=(0.12, 0.5), fontsize=7.5, borderpad=0.5,
                        handletextpad=0.4, labelspacing=0.7, **W.LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "hw" / f"fig_layout.{ext}", dpi=300)
        fig.savefig(W.R / "notes" / "figures" / f"qpu_layout.{ext}", dpi=300)
    print(HERE / "hw" / "fig_layout.png")


if __name__ == "__main__":
    main()
