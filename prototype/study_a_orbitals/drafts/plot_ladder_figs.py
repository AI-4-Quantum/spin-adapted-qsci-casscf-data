"""Draft figures for Sec. III E (spin ladder from one set of singlet samples), 2026-12-14:

ladder_J      exchange coupling J against shots, four panels (ROHF localized, ROHF canonical, CASSCF localized, CASSCF
              natural), one curve per sample source in the styles of Figs. 4/5; J from the median energies E(S) of the
              CSF subspaces of S = 0 ... 5 (fit of E(S) - E(0) against S(S+1), as Table II), open markers where at
              least one state of the ladder is more than 10 mH above the exact one (the "--" of Table II); dotted line:
              exact J of the basis
ladder_levels E(S) - E(0) against S(S+1): exact ladder and SKQD samples at 1e3, 1e4 and
              1e5 shots, localized orbitals only (CAS(10e,10o) ROHF and CASSCF, CAS(22e,16o) split-localized ROHF
              with the ibm_chicago shots; Werner 2026-12-15); ladder_levels_si: the same for canonical ROHF,
              CASSCF natural orbitals and CAS(22e,16o) canonical ROHF (SI); y ranges fitted to all plotted points
              CAS(22e,16o): exact ladder study_c/fe2s2_22_16_rohf/ref.json + ladder_S*.json (ladder22.py), sampled
              ladders study_c/scans/L_*.jsonl (ladder_c.py, medians over seeds 0-2)

CASSCF-basis SqDRIFT: sqdrift_diag_ladder (N = 5 and 50, diagonal terms kept, run 2026-12-14) when present.
Usage: python plot_ladder_figs.py -> drafts/ladder_J, ladder_levels, ladder_levels_si (.png, .pdf)
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ORB = HERE.parent
CAS = ORB.parent / "study_a"
sys.path.insert(0, str(CAS))
import plot_study_a_paper as P  # noqa: E402  (rcParams, CM)

HARTREE_CM = 219474.6313632
DEEP = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]
LEGEND_BOX = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0)
STYLE = {  # as Figs. 4/5 (plot_fig4_new.SPLIT)
    "exact": (DEEP[0], "-", "o", "exact ground-state samples"),
    "skqd": (DEEP[1], "--", "s", "SKQD"),
    "lucj_uhf": (DEEP[5], (0, (3, 1, 1, 1)), "<", "LUCJ from UHF"),
    "sqdrift5": (DEEP[9], ":", "v", "SqDRIFT, $N=5$"),
    "sqdrift50": (DEEP[2], (0, (3, 1, 1, 1, 1, 1)), "D", "SqDRIFT, $N=50$"),
}
ROHF = {"exact": ("runs", "X5_{s}_exact"), "skqd": ("runs", "X1_{s}_K16"), "lucj_uhf": ("runs", "X5_{s}_lucj-uhf"),
        "sqdrift5": ("runs_orb5", "X6_{s}_N5_s[0-9]"), "sqdrift50": ("runs_orb8", "X6_{s}_N50_s[0-9]")}
CASSCF = {"exact": (CAS / "full", "A5_{s}_exact"), "skqd": (CAS / "full", "A4_{s}_bs_K16"),
          "lucj_uhf": (CAS / "full", "A5_{s}_lucj-uhf_bs"),
          "sqdrift5": (CAS / "sqdrift_diag_ladder", "A6d_{s}_N5_s[0-9]"),
          "sqdrift50": (CAS / "sqdrift_diag_ladder", "A6d_{s}_N50_s[0-9]")}
PANELS = [("Fe2S2_rohf_loc", "ROHF, localized", ROHF, ("runs", "X5_{s}_exact")),
          ("Fe2S2_rohf", "ROHF, canonical", ROHF, ("runs", "X5_{s}_exact")),
          ("Fe2S2_loc", "CASSCF, localized", CASSCF, (CAS / "full", "A5_{s}_exact")),
          ("Fe2S2_NO", "CASSCF, natural", CASSCF, (CAS / "full", "A5_{s}_exact"))]
SHOTS = (100, 300, 1000, 3000, 10000, 30000, 100000)


def load(folder, stem):
    return [r for f in sorted((ORB / folder / "results").glob(f"{stem}.jsonl")) for r in map(json.loads, open(f))]


def fit(e):
    s = np.array(sorted(e))
    return np.polyfit(s * (s + 1), np.array([e[k] for k in s]) - e[0], 1)[0] * HARTREE_CM


def reference(folder, stem):
    return {r["stot"] // 2: r["energy"] for r in load(folder, stem) if r.get("kind") == "reference"}


def ladder(rows, shots):
    """median E(S) and the largest median error over S (None if a state is missing)."""
    v = [r for r in rows if r["shots"] == shots]
    e, worst = {}, 0.0
    for S in range(6):
        es = [r.get(f"csf_E_{2 * S}") for r in v]
        if not es or any(x is None for x in es):
            return None, None
        e[S] = float(np.median(es))
        worst = max(worst, float(np.median([r[f"csf_err_{2 * S}"] for r in v])))
    return e, worst


def frame(ax):
    leg = ax
    return leg


def fig_J():
    fig, axes = plt.subplots(2, 2, figsize=(8.5 * P.CM, 8.0 * P.CM), sharex=True, sharey=True,
                             gridspec_kw=dict(wspace=0.08, hspace=0.25, left=0.13, right=0.985, top=0.8, bottom=0.11))
    for ax, lab, (s, title, src, refsrc) in zip(axes.flat, "abcd", PANELS):
        ref = reference(*(x.format(s=s) if isinstance(x, str) else x for x in refsrc))
        jref = fit(ref)
        ax.axhline(jref, color="0.4", lw=0.8, ls=":")
        print(f"[{lab}] {title}: exact J {jref:.1f}")
        for key, (folder, stem) in src.items():
            rows = [r for r in load(folder, stem.format(s=s)) if r.get("kind") == "scan"]
            pts = []
            for shots in SHOTS:
                e, worst = ladder(rows, shots)
                if e is not None:
                    pts.append((shots, fit(e), worst < 0.010))
            if not pts:
                continue
            c, ls, mk, _ = STYLE[key]
            x, y, ok = (np.array(v) for v in zip(*pts))
            ax.plot(x, y, color=c, ls=ls, lw=1.1, clip_on=True)
            for good in (True, False):
                m = ok == good
                ax.plot(x[m], y[m], ls="none", marker=mk, ms=4, color=c, mfc=c if good else "white",
                        mec="black" if good else c, mew=0.5 if good else 1.0, clip_on=True)
            print(f"  {key:<10} " + "  ".join(f"{int(a)}:{b:.1f}{'' if g else '*'}" for a, b, g in pts))
        ax.set_xscale("log")
        ax.set_xlim(70, 1.4e5)
        ax.set_ylim(0, 135)
        ax.set_title(title, loc="left", pad=1.5, fontsize=7.5)
        ax.text(-0.02, 1.02, f"({lab})", transform=ax.transAxes, fontweight="bold", ha="right", va="bottom", fontsize=9)
        ax.text(1.1e5, jref + 3, f"{jref:.1f}", color="0.3", fontsize=6.5, ha="right", va="bottom")
    for ax in axes[1]:
        ax.set_xlabel("shots", labelpad=1)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$J$ (cm$^{-1}$)", labelpad=1)
    h = [Line2D([], [], color=c, ls=ls, marker=mk, ms=4, mfc=c, mec="black", mew=0.5, lw=1.1, label=l)
         for c, ls, mk, l in STYLE.values()]
    leg = fig.legend(handles=h, loc="upper center", ncol=2, fontsize=7, columnspacing=1.2, handlelength=2.6,
                     borderpad=0.35, labelspacing=0.25, bbox_to_anchor=(0.55, 1.0), **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    return fig


LEVEL_SHOTS = {  # one colour, line style and marker per curve (Werner's style), seaborn order after the blue hardware
    1000: (DEEP[1], ":", "v"), 10000: (DEEP[2], "--", "s"), 100000: (DEEP[3], "-.", "D"),
    1000000: (DEEP[4], (0, (5, 1.5)), "o")}  # 10^6: CAS(22e,16o) only, as the ibm_chicago shots (Werner 2026-12-17)
C22_SHOTS = (10000, 100000, 1000000)  # no 10^3 curve in the CAS(22e,16o) panels (Werner 2026-12-17)
HW_STYLE = (DEEP[0], (0, (3, 1, 1, 1, 1, 1)), "P")  # seaborn blue, as the hardware curves of Fig. 5
HW_LW, HW_MS = 1.8, 5.5  # ibm_chicago thicker and with larger markers than the SKQD curves (Werner 2026-12-17)
STUDYC = ORB.parent / "study_c"
C22 = STUDYC / "fe2s2_22_16_rohf"


def c22_reference():
    """Exact ladder of Fe2S2 CAS(22e,16o): S = 0 from reference.py, S = 1..5 from ladder22.py (missing S left out)."""
    e = {0: json.load(open(C22 / "ref.json"))["energy"]}
    for S in range(1, 6):
        f = C22 / f"ladder_S{S}.json"
        if f.exists():
            e[S] = json.load(open(f))["energy"]
    return e


def c22_rows(stem):
    """ladder_c.py records of study_c/scans/STEM*.jsonl, merged per (seed, shots) (the hardware solves at 667 shots
    per circuit are one file per S)."""
    out = {}
    for f in sorted((STUDYC / "scans").glob(f"{stem}*.jsonl")):
        for r in map(json.loads, open(f)):
            if r.get("kind") == "ladder":
                out.setdefault((r["seed"], r["shots"]), {}).update(r)
    return list(out.values())


def median_ladder(rows, shots):
    """Median E(S) over the seeds at this shot count (None unless every S is present for every seed)."""
    v = [r for r in rows if r["shots"] == shots]
    e = {}
    for S in range(6):
        es = [r.get(f"csf_E_{2 * S}") for r in v]
        if not es or any(x is None for x in es):
            return None
        e[S] = float(np.median(es))
    return e


def panel_curves(panel):
    """(exact ladder, [(shots, E(S) of SKQD samples)], hardware (shots, E(S)) or None) of one panel."""
    if panel[0] == "C22":
        _, basis, *_ = panel
        rows = c22_rows(f"L_Fe2S2_rohf_{basis}_skqd_s")
        skqd = [(s, median_ladder(rows, s)) for s in C22_SHOTS]
        hw = None
        if basis == "split":
            rows = c22_rows("L_Fe2S2_rohf_split_hw")
            done = [(s, median_ladder(rows, s)) for s in sorted({r["shots"] for r in rows})]
            done = [(s, e) for s, e in done if e is not None]
            hw = done[-1] if done else None
        return c22_reference(), skqd, hw
    _, s, _, src, refsrc, _ = panel
    ref = reference(*(x_.format(s=s) if isinstance(x_, str) else x_ for x_ in refsrc))
    folder, stem = src["skqd"]
    rows = [r for r in load(folder, stem.format(s=s)) if r.get("kind") == "scan"]
    return ref, [(shots, ladder(rows, shots)[0]) for shots in LEVEL_SHOTS], None


def panel_J(panel):
    """(J of the exact ladder, [(shots, J of the SKQD samples)], [(shots, J of the hardware shots)] or None) of one
    panel, for the insets J against shots (draft, Werner 2026-12-17)."""
    if panel[0] == "C22":
        _, basis, *_ = panel
        rows = c22_rows(f"L_Fe2S2_rohf_{basis}_skqd_s")
        skqd = [(s, median_ladder(rows, s)) for s in sorted({r["shots"] for r in rows})]
        hw = None
        if basis == "split":
            rows = c22_rows("L_Fe2S2_rohf_split_hw")
            hw = [(s, median_ladder(rows, s)) for s in sorted({r["shots"] for r in rows})]
            hw = [(s, fit(e)) for s, e in hw if e is not None]
        ref = c22_reference()
    else:
        _, s, _, src, refsrc, _ = panel
        ref = reference(*(x_.format(s=s) if isinstance(x_, str) else x_ for x_ in refsrc))
        folder, stem = src["skqd"]
        rows = [r for r in load(folder, stem.format(s=s)) if r.get("kind") == "scan"]
        skqd = [(shots, ladder(rows, shots)[0]) for shots in SHOTS]
        hw = None
    skqd = [(s, fit(e)) for s, e in skqd if e is not None and s >= 1000]
    return fit(ref), skqd, hw


def j_inset(ax, panel, box=None, inline_label=False):
    """Inset J against shots: SKQD (markers of the shot counts of the main panel in their colours), hardware in (c),
    J of the exact ladder dotted."""
    jref, skqd, hw = panel_J(panel)
    if box is None:  # lower right; in (c) further down and right, clear of the exact ladder (Werner 2026-12-17)
        box = (0.62, 0.115, 0.36, 0.27) if panel[0] == "C22" else (0.57, 0.175, 0.40, 0.29)
    ins = ax.inset_axes(box)
    ins.axhline(jref, color="black", lw=0.7, ls=":", zorder=1)
    x, y = (np.array(v) for v in zip(*skqd))
    ins.plot(x, y, color="0.45", lw=0.8, zorder=2)
    shown = C22_SHOTS if panel[0] == "C22" else tuple(s for s in LEVEL_SHOTS if s < 1000000)
    for s, j in skqd:
        if s in shown:
            c, _, mk = LEVEL_SHOTS[s]
            ins.plot([s], [j], ls="none", marker=mk, ms=2.8, mfc=c, mec="black", mew=0.4, zorder=3)
        else:
            ins.plot([s], [j], ls="none", marker="o", ms=1.6, color="0.45", zorder=3)
    if hw:
        c, ls, mk = HW_STYLE
        h = [(s, j) for s, j in hw if j > 0]
        ins.plot(*zip(*h), color=c, ls=ls, lw=1.2, marker=mk, ms=4.0, mfc=c, mec="black", mew=0.4, zorder=3)
    ins.set_xscale("log")
    hi = max([jref] + [j for _, j in skqd] + ([j for _, j in hw] if hw else []))
    ins.set_ylim(0, 1.15 * hi)
    ins.set_xlim(7e2, 1.5e6 if panel[0] == "C22" else 1.5e5)
    ins.set_xticks([1e3, 1e5] if panel[0] != "C22" else [1e3, 1e4, 1e5, 1e6])
    ins.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ins.set_xticklabels(["$10^3$", "$10^5$"] if panel[0] != "C22" else
                        (["$10^3$", "", "", "$10^6$"] if inline_label else ["$10^3$", "", "$10^5$", ""]))
    ins.tick_params(labelsize=5.5, length=1.5, pad=1, width=0.5)
    for sp in ins.spines.values():
        sp.set_linewidth(0.5)
    ins.text(0.95, 0.07, r"$J$ (cm$^{-1}$)", transform=ins.transAxes, fontsize=5.5, ha="right", va="bottom")
    if inline_label:  # "shots" between the tick labels, on their line (Werner 2026-12-21); outer tick labels pushed outwards
        tl = ins.get_xticklabels()
        tl[0].set_ha("right")
        tl[-1].set_ha("left")
        ins.text(0.5, 0, "shots", transform=ins.transAxes + matplotlib.transforms.ScaledTranslation(0, -3.0 / 72,
                 ax.figure.dpi_scale_trans), fontsize=5.5, ha="center", va="top")
    else:
        ins.set_xlabel("shots", fontsize=5.5, labelpad=0)
    return ins


def shots_tex(n):
    """1000500 -> 10^6, 150000 -> 1.5 x 10^5 (one decimal)."""
    k = int(np.floor(np.log10(n)))
    m = round(n / 10 ** k, 1)
    return f"$10^{{{k}}}$" if m == 1.0 else f"${m:g}\\times10^{{{k}}}$"


def fig_levels(panels, labels="abc", cas_xy=(0.04, 0.97, "left", "top"), row2=1.0, c_ratio=1.0, exact_ref=False,
               insets=False, label_a=False, vs_s=False, hw_box=(0.16, -0.03, 0.78, 0.37), c22_box=(0.68, 0.12, 0.30, 0.24)):
    """E(S) - E(0) against S(S+1) (a Heisenberg ladder is a straight line of slope J): exact ladder and SKQD samples
    at 1e3, 1e4, 1e5 shots, for the Fe2S2 CAS(22e,16o) split-localized basis also the ibm_chicago shots; three panels
    in a 2 x 2 grid, legend in the fourth cell; row2: relative height of the second row, c_ratio: width of panel (c)
    relative to the legend cell; y ranges fitted to all plotted points."""
    h_cm = 4.0 * (1 + row2) + (0.35 if label_a else 0.0)
    fig = plt.figure(figsize=(8.5 * P.CM, h_cm * P.CM))
    outer = fig.add_gridspec(2, 1, hspace=(0.85 if label_a else 0.6) / (1 + row2), left=0.15, right=0.985, top=1 - 0.4 / h_cm,
                             bottom=0.95 / h_cm, height_ratios=[1, row2])
    top = outer[0].subgridspec(1, 2, wspace=0.36)
    bottom = outer[1].subgridspec(1, 2, wspace=0.08, width_ratios=[c_ratio, 1])
    axes = np.empty((2, 2), dtype=object)
    axes[0, 0] = fig.add_subplot(top[0])
    axes[0, 1] = fig.add_subplot(top[1], sharex=axes[0, 0])
    axes[1, 0] = fig.add_subplot(bottom[0], sharex=axes[0, 0])
    axes[1, 1] = fig.add_subplot(bottom[1])
    x = np.arange(6) if vs_s else np.array([S * (S + 1) for S in range(6)])  # vs_s: draft against S (Werner 2026-12-21)
    xlab = r"$S$" if vs_s else r"$S(S+1)$"
    hw_label = None
    for ax, lab, panel in zip([axes[0, 0], axes[0, 1], axes[1, 0]], labels, panels):
        title, cas = (panel[2], panel[3]) if panel[0] == "C22" else (panel[2], panel[5])
        ref, skqd, hw = panel_curves(panel)
        if len(ref) < 6:
            print(f"[{lab}] {cas} {title}: exact ladder incomplete ({sorted(ref)})")
            continue
        y = np.array([(ref[S] - ref[0]) * 1e3 for S in range(6)])
        lo, hi = 0.0, y.max()
        ax.plot(x, y, color="black", lw=1.1, ls="-", marker="o", ms=3.5, mfc="black", mec="black", mew=0.5, zorder=4)
        curves = [(e, LEVEL_SHOTS[s]) for s, e in skqd if e is not None]
        if hw is not None:
            curves.append((hw[1], HW_STYLE))

            hw_label = f"ibm_chicago,\n{shots_tex(hw[0])} shots"
        for i, (e, (c, ls, mk)) in enumerate(curves):
            hw_curve = hw is not None and i == len(curves) - 1
            ys = np.array([(e[S] - (ref[0] if exact_ref else e[0])) * 1e3 for S in range(6)])  # exact_ref: relative to the
            # exact singlet, so that the error of the sampled singlet shows at S = 0 (Werner 2026-12-17)
            lo, hi = min(lo, ys.min()), max(hi, ys.max())
            ax.plot(x, ys, color=c, ls=ls, lw=HW_LW if hw_curve else 1.1, marker=mk, ms=HW_MS if hw_curve else 3.5,
                    mfc=c, mec="black", mew=0.5, zorder=3 if hw_curve else 2)
        print(f"[{lab}] {cas} {title}: exact " + " ".join(f"{v:.2f}" for v in y))
        for s, e in skqd:
            print(f"      SKQD {s}: " + ("incomplete" if e is None else " ".join(f"{(e[S] - e[0]) * 1e3:.2f}" for S in range(6))))
        if hw is not None:
            print(f"      hw {hw[0]}: " + " ".join(f"{(hw[1][S] - hw[1][0]) * 1e3:.2f}" for S in range(6)))
        pad = 0.06 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        if vs_s:
            ax.set_xticks(range(6))
            ax.set_xlim(-0.3, 5.3)
        else:
            ax.set_xticks([0, 10, 20, 30])
            ax.set_xlim(-1.5, 31.5)
        ax.set_title(title, loc="left", pad=1.5, fontsize=7.5)
        ax.text(cas_xy[0], cas_xy[1], cas, transform=ax.transAxes, ha=cas_xy[2], va=cas_xy[3], fontsize=7)
        ax.text(-0.02, 1.02, f"({lab})", transform=ax.transAxes, fontweight="bold", ha="right", va="bottom", fontsize=9)
        if insets:  # against S the curves rise steeply at high S: insets further right and down
            j_inset(ax, panel, box=(c22_box if panel[0] == "C22" else (0.64, 0.13, 0.30, 0.25)) if vs_s else None,
                    inline_label=vs_s)
    axes[1, 0].set_xlabel(xlab, labelpad=1)
    axes[0, 1].set_xlabel(xlab, labelpad=1)
    if label_a:  # draft (Hampus/Werner 2026-12-21): tick labels and axis label also in (a), as in (b)
        axes[0, 0].set_xlabel(xlab, labelpad=1)
    else:
        axes[0, 0].tick_params(labelbottom=False)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$E(S)-E_\mathrm{exact}(0)$ (mH)" if exact_ref else r"$E(S)-E(0)$ (mH)", labelpad=1)
    h = [Line2D([], [], color="black", marker="o", ms=3.5, mfc="black", mec="black", mew=0.5, lw=1.1, label="exact")]
    h += [Line2D([], [], color=c, ls=ls, marker=mk, ms=3.5, mfc=c, mec="black", mew=0.5, lw=1.1,
                 label=f"SKQD, $10^{int(np.log10(s))}$ shots") for s, (c, ls, mk) in LEVEL_SHOTS.items()]
    if hw_label:
        c, ls, mk = HW_STYLE
        h.append(Line2D([], [], color=c, ls=ls, marker=mk, ms=HW_MS, mfc=c, mec="black", mew=0.5, lw=HW_LW,
                        label=hw_label))
    axes[1, 1].axis("off")
    if hw_label:  # legend at the top of the cell, the 32-qubit region of the hardware run below it
        leg = axes[1, 1].legend(handles=h, loc="upper right", bbox_to_anchor=(1.0, 1.0), fontsize=7,
                                handlelength=1.9, handletextpad=0.5, borderpad=0.35, labelspacing=0.3, **LEGEND_BOX)
        sys.path.insert(0, str(ORB.parent / "qpu" / "sqdrift_hw"))
        import hw_layout  # noqa: E402  (as the layout insets of Fig. 6, hw_plot_ref.py)
        ins = axes[1, 1].inset_axes(list(hw_box))
        hw_layout.draw(ins, "Fe2S2_22_split_N50_s0_k500", small=True, rows=(4, 11), single="0.2")
    else:
        leg = axes[1, 1].legend(handles=h, loc="center right", bbox_to_anchor=(1.0, 0.5), fontsize=7,
                                handlelength=1.9, handletextpad=0.5, borderpad=0.4, labelspacing=0.45, **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    return fig


if __name__ == "__main__":
    A = [p_[:4] for p_ in PANELS]
    LOC = [("A", *A[0][:1], "ROHF, localized", *A[0][2:], "CAS(10e,10o)"),
           ("A", *A[2][:1], "CASSCF, localized", *A[2][2:], "CAS(10e,10o)"),
           ("C22", "split", "ROHF, split-localized", "CAS(22e,16o)")]      # main text (Werner 2026-12-15)
    SI = [("A", *A[1][:1], "ROHF, canonical", *A[1][2:], "CAS(10e,10o)"),
          ("A", *A[3][:1], "CASSCF, natural", *A[3][2:], "CAS(10e,10o)"),
          ("C22", "can", "ROHF, canonical", "CAS(22e,16o)")]               # SI
    if "--j-insets" in sys.argv:  # draft: insets J against shots (Werner 2026-12-17)
        f = fig_levels(LOC, row2=1.4, c_ratio=1.45, exact_ref=True, insets=True)
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"ladder_levels_jinset.{ext}", dpi=300)
        print(HERE / "ladder_levels_jinset.png")
        sys.exit()
    if "--draft-hampus-inset" in sys.argv:  # draft 2026-12-28: J inset of (c) at Hampus's position (Overleaf 12-22)
        f = fig_levels(LOC, row2=1.4, c_ratio=1.45, exact_ref=True, insets=True, label_a=True, vs_s=True,
                       hw_box=(0.2, -0.08, 0.7, 0.33), c22_box=(0.74, 0.09, 0.30, 0.24))
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"ladder_levels_draft_hampus_inset.{ext}", dpi=200)
        print(HERE / "ladder_levels_draft_hampus_inset.png")
        sys.exit()
    if "--drafts-1221" in sys.argv:  # drafts for Werner 2026-12-21, not copied into the paper (other file names)
        for name, kw in (("ladder_levels_draft_a", dict(label_a=True)), ("ladder_levels_draft_vsS", dict(label_a=True, vs_s=True)),
                         ("ladder_levels_draft_gap", dict(label_a=True, vs_s=True, hw_box=(0.2, -0.08, 0.7, 0.33)))):
            f = fig_levels(LOC, row2=1.4, c_ratio=1.45, exact_ref=True, insets=True, **kw)
            for ext in ("png", "pdf"):
                f.savefig(HERE / f"{name}.{ext}", dpi=200)
            plt.close(f)
            print(HERE / f"{name}.png")
        sys.exit()
    if "--exact-ref" in sys.argv:  # draft: energies relative to the exact singlet
        f = fig_levels(LOC, row2=1.4, c_ratio=1.45, exact_ref=True)
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"ladder_levels_exactref.{ext}", dpi=200)
        print(HERE / "ladder_levels_exactref.png")
        sys.exit()
    # Fig. 8 and the SM figure relative to the exact singlet since 2026-12-17 (Werner)
    for name, make in (("ladder_J", fig_J), ("ladder_levels", lambda: fig_levels(LOC, row2=1.4, c_ratio=1.45, exact_ref=True, insets=True, label_a=True, vs_s=True, hw_box=(0.2, -0.08, 0.7, 0.33), c22_box=(0.74, 0.09, 0.30, 0.24))),  # against S since 2026-12-21 (Werner); inset of (c) at Hampus's position since 2026-12-28
                       ("ladder_levels_si", lambda: fig_levels(SI, cas_xy=(0.96, 0.96, "right", "top"), exact_ref=True, label_a=True, vs_s=True))):
        f = make()
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"{name}.{ext}", dpi=200)
        plt.close(f)
        print(HERE / f"{name}.png")
