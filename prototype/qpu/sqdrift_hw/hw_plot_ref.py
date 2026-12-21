#!/usr/bin/env python3
"""Draft of Fig. 6 with simulated references (2026-12-14): the hardware run and its noise-free circuits (as hw_plot.py),
plus, from the fixed-orbital scans of Figs. 4/5 (study_a_orbitals, ten seeds, 10 ... 1e5 shots, noise-free):

  SqDRIFT with the same N and 500 circuits per k: median over the ten circuit draws (line) and the best to the worst
  draw (band); the hardware circuits are one such draw (canonical basis: N = 20 with 100 circuits per k, the
  same setting as the hardware run, study_a_orbitals/runs_hwref, 2026-12-14)
  SKQD (K = 16) from the same start determinant: median over ten seeds
and, when hw/<label>/recovery.json exists (hw_recover.py), the hardware shots with configuration recovery instead of
post-selection

Usage: python hw_plot_ref.py [--with-draws] [--no-layout (without the qubit-region insets, Fig. 6 since 2026-12-14)] -> hw/fig_hw_ref.{png,pdf} and, without --with-draws, the paper's Fig. 6
(notes/figures/study_a_hardware.{png,pdf}); without
--with-draws only the hardware circuits without noise represent noise-free SqDRIFT (Werner 2026-12-14: two
noise-free SqDRIFT curves are confusing)
"""

import json
import sys
from pathlib import Path

import numpy as np

import hw_plot as W

HERE = Path(__file__).resolve().parent
ORB = W.R / "prototype" / "study_a_orbitals"
plt = W.plt
Line2D = W.Line2D
P = W.P

REF = {  # hardware label -> (SqDRIFT scan of the same N, SKQD scan)
    "N2_rhf_N50_s0_k500": (("runs_orb8", "X6_N2_rhf_N50_s[0-9]"), ("runs", "X1_N2_rhf_K16")),
    "Fe2S2_rohf_loc_N50_s0_k500": (("runs_orb8", "X6_Fe2S2_rohf_loc_N50_s[0-9]"), ("runs", "X1_Fe2S2_rohf_loc_K16")),
    "Fe2S2_rohf_N20_s0_k100": (("runs_hwref", "H6_Fe2S2_rohf_N20_k100_s[0-9]"), ("runs", "X1_Fe2S2_rohf_K16")),
}
STYLE = {
    "hardware": (*W.STYLE["hardware"][:3], "SqDRIFT, HW"),
    "recovery": ("#64B5CD", (0, (1, 1)), "h", "SqDRIFT, HW, recovery"),
    "ideal": (W.STYLE["ideal"][0], W.STYLE["ideal"][1], W.STYLE["ideal"][2], "SqDRIFT, noiseless"),
    "draws": ("#8172B3", "--", "v", "SqDRIFT, simulated"),
    "skqd": ("#DD8452", (0, (5, 1.5)), "s", "SKQD, noiseless"),
}
YLIM = {"N2_rhf_N50_s0_k500": (0.3, 40), "Fe2S2_rohf_loc_N50_s0_k500": (0.15, 6), "Fe2S2_rohf_N20_s0_k100": (3e-3, 800)}
XLIM = {**W.XLIM, "Fe2S2_rohf_loc_N50_s0_k500": (8e2, 1.3e4)}
if "--no-layout" not in sys.argv:  # more room on the left of (b) for the inset
    XLIM["Fe2S2_rohf_loc_N50_s0_k500"] = (5e2, 1.3e4)
TICKS = {"N2_rhf_N50_s0_k500": dict(y=([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"])),
         "Fe2S2_rohf_loc_N50_s0_k500": dict(y=([0.2, 0.5, 1, 2, 5], ["0.2", "0.5", "1", "2", "5"]),
                                            x=([1e3, 3e3, 1e4], [r"$10^3$", r"$3\times10^3$", r"$10^4$"]))}


def scan(folder, stem):
    rows = [r for f in sorted((ORB / folder / "results").glob(f"{stem}.jsonl")) for r in map(json.loads, open(f))
            if r.get("kind") == "scan" and r.get("csf_err_0") is not None]
    by = {}
    for r in rows:
        by.setdefault(r["shots"], []).append(1e3 * r["csf_err_0"])
    return np.array([(s, np.median(v), min(v), max(v), len(v)) for s, v in sorted(by.items()) if s >= 100])


DRAWS = "--with-draws" in sys.argv  # SqDRIFT median over ten seeds with band (off: only the hardware circuits)
LAYOUT = "--no-layout" not in sys.argv  # inset of the qubit region on the device in every panel (hw_layout.py)
INSET = {"N2_rhf_N50_s0_k500": (0.015, 0.03), "Fe2S2_rohf_loc_N50_s0_k500": (0.015, 0.03),
         "Fe2S2_rohf_N20_s0_k100": (0.015, 0.03)}  # lower-left corner of the inset (axes fraction), in the empty lower left


def main():
    from matplotlib.patches import Patch
    fig, axes = plt.subplots(3, 1, figsize=(8.5 * P.CM, 12.0 * P.CM))
    for ax, (label, title), lab in zip(axes, W.RUNS, "abc"):
        xlo, xhi = XLIM[label]
        rec = HERE / "hw" / label / "recovery.json"
        if rec.exists():
            r = json.loads(rec.read_text())["scan"]
            v = np.array([(x["shots"], 1e3 * x["err"]) for x in r])
            c, ls, mk, _ = STYLE["recovery"]
            ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3, **W.EDGE)
            print(f"[{label}] recovery " + " ".join(f"{int(a)}:{b:.3g}" for a, b in v))
        for kind in ("hardware", "ideal"):
            c, ls, mk, _ = STYLE[kind]
            v = W.series(label, kind)
            ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3 if kind == "hardware" else 2,
                    **W.EDGE)
        (fs, ss), (fk, sk) = REF[label]
        d = scan(fs, ss).reshape(-1, 5)
        d = d[(d[:, 0] >= xlo) & (d[:, 0] <= xhi)]
        if DRAWS and len(d):
            c, ls, mk, _ = STYLE["draws"]
            ax.fill_between(d[:, 0], d[:, 2], d[:, 3], color=c, alpha=0.18, lw=0, zorder=1)
            ax.plot(d[:, 0], d[:, 1], color=c, ls=ls, marker=mk, ms=4, zorder=2, **W.EDGE)
        k = scan(fk, sk)
        k = k[(k[:, 0] >= xlo) & (k[:, 0] <= xhi)]
        c, ls, mk, _ = STYLE["skqd"]
        ax.plot(k[:, 0], k[:, 1], color=c, ls=ls, marker=mk, ms=4, zorder=2, **W.EDGE)
        print(f"[{label}] draws " + " ".join(f"{int(a)}:{b:.3g}[{lo:.3g},{hi:.3g}]" for a, b, lo, hi, _ in d)
              + " | SKQD " + " ".join(f"{int(a)}:{b:.3g}" for a, b, *_ in k))
        P.axes_style(ax, lab, title)
        if LAYOUT:
            import hw_layout
            x0, y0 = INSET[label]
            ins = ax.inset_axes([x0, y0, 0.24, 0.5])
            hw_layout.draw(ins, label, small=True, rows=(6, 11), colors=("0.2", "white"))  # not the data colours  # lower half of the chip; the regions lie in rows 8 to 11
            ins.set_anchor("SW")
        ax.set_xlim(xlo, xhi)
        ax.set_ylim(*YLIM[label])
        ax.set_ylabel(r"$\Delta E$ (mH)")
        for axis, (ticks, labels) in TICKS.get(label, {}).items():
            a = ax.yaxis if axis == "y" else ax.xaxis
            a.set_minor_formatter(W.NullFormatter())
            a.set_ticks(ticks, labels)
    axes[-1].set_xlabel("shots")
    keys = [k for k in STYLE if DRAWS or k != "draws"]
    h = [Line2D([], [], color=STYLE[k][0], ls=STYLE[k][1], marker=STYLE[k][2], ms=4, **W.EDGE) for k in keys]
    if DRAWS:
        i = keys.index("draws")
        h[i] = (Patch(color=STYLE["draws"][0], alpha=0.18, lw=0), h[i])  # band and median line in one entry
    labels = [STYLE[k][3] for k in keys]
    leg = fig.legend(h, labels, loc="upper center", ncol=2, columnspacing=0.8, handlelength=2.2, fontsize=6.5,
                     handletextpad=0.4, borderpad=0.35, labelspacing=0.25, bbox_to_anchor=(0.5, 0.995), **W.LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(rect=(0, 0, 1, 0.91), h_pad=0.6)
    for ext in ("png", "pdf"):
        if LAYOUT:  # copy under the draft name of 2026-12-14
            fig.savefig(HERE / "hw" / f"fig_hw_ref_layout.{ext}", dpi=300)
        fig.savefig(HERE / "hw" / f"fig_hw_ref.{ext}", dpi=200)
        # Fig. 6 of the paper comes from hw_plot_ref22.py since 2026-12-16 (2 x 2 with the CAS(22e,16o) run)
    print(HERE / "hw" / "fig_hw_ref.png")


if __name__ == "__main__":
    main()
