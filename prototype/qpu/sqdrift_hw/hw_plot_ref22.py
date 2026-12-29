#!/usr/bin/env python3
"""Draft (2026-12-15): Fig. 6 with a fourth panel for the hardware run of the Fe2S2 CAS(22e,16o) in split-localized
ROHF orbitals (ibm_chicago, 15 Dec, SqDRIFT N = 50, 500 circuits per k, 32-qubit block), in the style of panels (a)-(c)
of hw_plot_ref.py:

  SqDRIFT, HW:          the 10^6 hardware shots, first n shots per circuit (hw/Fe2S2_22_split_N50_s0_k500/analysis.json,
                        10^6 point from analysis_full_only.json)
  SqDRIFT, noiseless:   NOT the hardware circuits (never simulated) but the same setting, median of the three simulated
                        seeds of study_c (scans/C_Fe2S2_rohf_split_sqdrift_g50); drawn with open markers to mark this
  SKQD, noiseless:      K = 16 from the open-shell determinant, median over the seeds (study_c, up to 10^7 shots)
  no recovery curve:    configuration recovery was not run on these shots

Usage: python hw_plot_ref22.py -> hw/fig_hw_ref22.{png,pdf} and the paper's Fig. 6 (notes/figures/study_a_hardware),
2 x 2 in one column since 2026-12-16; (d) shows the recovery steps of hw/recover_22.log until recovery.json exists
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
DRAFT = "--draft" in sys.argv  # Fig. 6 only as hw/fig_hw_large_insets_draft.{png,pdf}, the paper figure stays
sys.argv = [sys.argv[0]]  # hw_plot_ref reads its flags from argv: defaults (layout insets, no draws)

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import hw_plot as W  # noqa: E402
import hw_plot_ref as R  # noqa: E402
import hw_layout  # noqa: E402

STUDY_C = W.R / "prototype" / "study_c"
sys.path.insert(0, str(STUDY_C))
import plot_study_c as PC  # noqa: E402

LABEL22 = "Fe2S2_22_split_N50_s0_k500"
TITLE22 = "Fe$_2$S$_2$ (22e,16o), split-localized, $N=50$"
P = W.P
# y range of the 2 x 2 layout: room for the titles inside the panels (upper right)
INS_H = {"10": 0.6, "22": 0.7}  # inset heights (axes fraction), smaller in the full-width Fig. 6
BIG = {}  # label -> (box of the layout inset in axes fractions, marker areas), set in main_csf_all for Fig. 6b, c
INS_W = 0.36  # inset width (axes fraction; the drawing keeps its aspect), larger since 2026-12-16
# x range of (b) extended to the left: room for the larger inset
XLIM = {**R.XLIM, "Fe2S2_rohf_loc_N50_s0_k500": (2.5e2, 1.3e4)}
TICKS = {**R.TICKS, "Fe2S2_rohf_loc_N50_s0_k500": {**R.TICKS["Fe2S2_rohf_loc_N50_s0_k500"],
                                                  "x": ([1e3, 1e4], [r"$10^3$", r"$10^4$"])}}
YLIM = {**R.YLIM, "Fe2S2_rohf_loc_N50_s0_k500": (0.15, 15), "Fe2S2_rohf_N20_s0_k100": (3e-3, 2e4)}
# N2 since 2026-12-17: the run with the new draw (seed 1, 16 Dec, same region) replaces seed 0 in Fig. 5
N2NEW, N2OLD = "N2_rhf_N50_s1_k500", "N2_rhf_N50_s0_k500"
for _d in (R.REF, R.INSET, XLIM, TICKS):
    _d[N2NEW] = _d[N2OLD]
YLIM[N2NEW] = (0.15, 80)
TICKS[N2NEW] = {**TICKS.get(N2OLD, {}), "y": ([0.2, 0.5, 1, 2, 5, 10, 20, 50], ["0.2", "0.5", "1", "2", "5", "10", "20", "50"])}
RUNS_FIG = [(N2NEW, W.RUNS[0][1]), W.RUNS[1]]


def title_in(ax, title):
    """Title in the upper right inside the panel, system and active space on the first line."""
    head, tail = title.split(", ", 1)
    ax.text(0.97, 0.96, f"{head}\n{tail}", transform=ax.transAxes, ha="right", va="top", fontsize=6.5, linespacing=1.1)


def panel_10(ax, label, title, lab):
    """Panels (a)-(c) exactly as hw_plot_ref.main."""
    xlo, xhi = XLIM[label]
    rec = HERE / "hw" / label / "recovery.json"
    if rec.exists():
        r = json.loads(rec.read_text())["scan"]
        v = np.array([(x["shots"], 1e3 * x["err"]) for x in r])
        c, ls, mk, _ = R.STYLE["recovery"]
        ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3, **W.EDGE)
    for kind in ("hardware", "ideal"):
        c, ls, mk, _ = R.STYLE[kind]
        v = W.series(label, kind)
        ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3 if kind == "hardware" else 2,
                **W.EDGE)
    _, (fk, sk) = R.REF[label]
    k = R.scan(fk, sk)
    k = k[(k[:, 0] >= xlo) & (k[:, 0] <= xhi)]
    c, ls, mk, _ = R.STYLE["skqd"]
    ax.plot(k[:, 0], k[:, 1], color=c, ls=ls, marker=mk, ms=4, zorder=2, **W.EDGE)
    P.axes_style(ax, lab)
    title_in(ax, title)
    x0, y0 = R.INSET[label]
    box, dots = BIG.get(label, ([x0, y0, INS_W, INS_H["10"]], (7, 1.2)))
    ins = ax.inset_axes(box)
    hw_layout.draw(ins, label, small=True, rows=(6, 11), single="0.2", dots=dots)  # one colour in every inset (Werner 2026-12-16): the assignment is in the SM layout figure
    ins.set_anchor("SW")
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(*YLIM[label])
    for axis, (ticks, labels) in TICKS.get(label, {}).items():
        a = ax.yaxis if axis == "y" else ax.xaxis
        a.set_minor_formatter(W.NullFormatter())
        a.set_ticks(ticks, labels)


def panel_22(ax, lab):
    a = json.loads((HERE / "hw" / LABEL22 / "analysis.json").read_text())
    hw = np.array([(r["shots"], 1e3 * r["err"]) for r in a["scan"] if r.get("err") is not None])
    c, ls, mk, _ = R.STYLE["hardware"]
    ax.plot(hw[:, 0], hw[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3, **W.EDGE)
    print("[22] HW " + " ".join(f"{int(s)}:{e:.3g}" for s, e in hw))
    v = recovery22()
    if len(v):
        c, ls, mk, _ = R.STYLE["recovery"]
        ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3, **W.EDGE)
        print("[22] recovery " + " ".join(f"{int(s)}:{e:.3g}" for s, e in v))
    ideal = W.series(LABEL22, "ideal")  # None until the noiseless simulation of these circuits has finished
    if ideal is not None:
        c, ls, mk, _ = R.STYLE["ideal"]
        ax.plot(ideal[:, 0], ideal[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=2, **W.EDGE)
    base = "C_Fe2S2_rohf_split"
    s = PC.series(PC.records(f"{base}_skqd", f"{base}_skqd_large"), "csf")  # "other circuits" removed (Werner 2026-12-16)
    c, ls, mk, _ = R.STYLE["skqd"]
    ax.plot(s[:, 0], s[:, 2], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=2, **W.EDGE)
    P.axes_style(ax, lab)
    title_in(ax, TITLE22)
    box, dots = BIG.get(LABEL22, ([0.015, 0.03, INS_W, INS_H["22"]], (7, 1.2)))
    ins = ax.inset_axes(box)
    hw_layout.draw(ins, LABEL22, small=True, rows=(4, 11), single="0.2", dots=dots)
    ins.set_anchor("SW")
    ax.set_xlim(2e2, 1.4e7)
    ax.set_ylim(0.2, 300)
    ax.yaxis.set_minor_formatter(W.NullFormatter())
    ax.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100], ["0.5", "1", "2", "5", "10", "20", "50", "100"])


def recovery22():
    """Recovery points of (d): recovery.json once hw_recover.py has finished, before that the finished shot steps of its
    log (last of the five iterations)."""
    f = HERE / "hw" / LABEL22 / "recovery.json"
    if f.exists():
        return np.array([(x["shots"], 1e3 * x["err"]) for x in json.loads(f.read_text())["scan"]])
    rows = []
    for line in (HERE / "hw" / "recover_22.log").read_text().splitlines():
        w = line.split()
        if len(w) >= 4 and w[0] == LABEL22 and "/" in w[-1]:
            rows.append((int(w[2]), float(w[-1].split("/")[0])))  # mH
    return np.array(rows)


def legend_entries(with_22=True):
    keys = ("hardware", "recovery", "ideal", "skqd")
    h = [Line2D([], [], color=R.STYLE[k][0], ls=R.STYLE[k][1], marker=R.STYLE[k][2], ms=4, **W.EDGE) for k in keys]
    labels = [R.STYLE[k][3] for k in keys]
    return h, labels


def main():
    """Fig. 6: 2 x 2 in one column (Werner 2026-12-16), titles inside the panels as in Fig. 5; since 2026-12-16 without
    the canonical CAS(10e,10o) run (SM, canonical_si), so (a) N2, (b) Fe2S2 localized, (c) CAS(22e,16o), legend in the
    fourth place."""
    fig, axes = plt.subplots(2, 2, figsize=(8.5 * P.CM, 7.6 * P.CM))
    axes = axes.ravel()
    for ax, (label, title), lab in zip(axes[:2], W.RUNS[:2], "ab"):
        panel_10(ax, label, title, lab)
    panel_22(axes[2], "c")
    for ax in axes[::2][:2]:
        ax.set_ylabel(r"$\Delta E$ (mH)")
    for ax in axes[1:3]:
        ax.set_xlabel("shots")
    slot = axes[3]
    slot.axis("off")
    h, labels = legend_entries()
    leg = slot.legend(h, labels, loc="center", fontsize=6.4, handlelength=2.2, handletextpad=0.4, borderpad=0.4,
                      labelspacing=0.45, **W.LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(h_pad=0.5, w_pad=0.3)
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "hw" / f"fig_hw_ref22.{ext}", dpi=300)
        fig.savefig(W.R / "notes" / "figures" / f"study_a_hardware.{ext}", dpi=300)  # Fig. 6 since 2026-12-16
    print(HERE / "hw" / "fig_hw_ref22.png")


def canonical_si():
    """SM figure (2026-12-16): the hardware run of Fe2S2 CAS(10e,10o) in canonical ROHF orbitals (N = 20), as Fig. 6;
    legend above the panel, smaller layout inset."""
    global INS_W
    label, title = W.RUNS[2]
    fig, ax = plt.subplots(figsize=(8.5 * P.CM, 6.0 * P.CM))
    w0, INS_W = INS_W, 0.28
    panel_10(ax, label, title, "")
    INS_W = w0
    for t in list(ax.texts):
        if t.get_text() == "()":
            t.remove()
    ax.set_ylabel(r"$\Delta E$ (mH)")
    ax.set_xlabel("shots")
    h, labels = legend_entries(with_22=False)
    leg = fig.legend(h, labels, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.995), fontsize=6.4,
                     handlelength=2.2, columnspacing=0.8, handletextpad=0.4, borderpad=0.35, labelspacing=0.3,
                     **W.LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(rect=(0, 0, 1, 0.84))
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "hw" / f"fig_hw_canonical_si.{ext}", dpi=300)
        fig.savefig(W.R / "notes" / "figures" / f"study_a_hardware_canonical_si.{ext}", dpi=300)
    print(HERE / "hw" / "fig_hw_canonical_si.png")




def recovery22_csf():
    """(CSFs, error in mH) of the recovery of the CAS(22e,16o): recovery.json once finished, before that its log."""
    f = HERE / "hw" / LABEL22 / "recovery.json"
    if f.exists():
        return np.array([(x["n_csf"], 1e3 * x["err"]) for x in json.loads(f.read_text())["scan"]])
    rows = []
    for line in (HERE / "hw" / "recover_22.log").read_text().splitlines():
        w = line.split()
        if len(w) >= 4 and w[0] == LABEL22 and "/" in w[-1]:
            e, n = w[-1].split("/")
            rows.append((int(n), float(e)))
    return np.array(sorted(set(rows)))


def panel_22_csf(ax, lab):
    """Draft (Werner 2026-12-16: the text compares subspace sizes that no figure shows): the CAS(22e,16o) of (c)
    against the number of singlet CSFs of the subspace."""
    a = json.loads((HERE / "hw" / LABEL22 / "analysis.json").read_text())
    hw = np.array([(r["n_csf"], 1e3 * r["err"]) for r in a["scan"] if r.get("err") is not None])
    c, ls, mk, _ = R.STYLE["hardware"]
    ax.plot(hw[:, 0], hw[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3, **W.EDGE)
    v = recovery22_csf()
    if len(v):
        c, ls, mk, _ = R.STYLE["recovery"]
        ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3, **W.EDGE)
    base = "C_Fe2S2_rohf_split"
    for src, kind, filled in (("sqdrift_g50", "ideal", False), ("skqd", "skqd", True)):
        s = PC.series(PC.records(f"{base}_{src}", f"{base}_{src}_large"), "csf")
        c, ls, mk, _ = R.STYLE[kind]
        kw = dict(W.EDGE) if filled else dict(mfc="white", mec=c, mew=1.0)
        ax.plot(s[:, 1], s[:, 2], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=2, **kw)
    P.axes_style(ax, lab)
    title_in(ax, TITLE22)
    ax.set_xscale("log")
    ax.set_xlim(1e3, 5e5)
    ax.set_ylim(0.2, 300)
    ax.yaxis.set_minor_formatter(W.NullFormatter())
    ax.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100], ["0.5", "1", "2", "5", "10", "20", "50", "100"])
    ax.set_xlabel("CSFs in the subspace")
    ax.tick_params(labelleft=False)  # same y range as (c)


def main_csf():
    """Draft of Fig. 6 with (d): the CAS(22e,16o) against the subspace dimension, legend below the panels."""
    fig = plt.figure(figsize=(8.5 * P.CM, 9.4 * P.CM))
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.36])
    axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
    for ax, (label, title), lab in zip(axes[:2], W.RUNS[:2], "ab"):
        panel_10(ax, label, title, lab)
    panel_22(axes[2], "c")
    panel_22_csf(axes[3], "d")
    for ax in axes[2:]:  # bottom row: no ticks above 20 mH, room for the two-line title
        ax.set_ylim(0.2, 500)
        ax.set_yticks([0.5, 1, 2, 5, 10, 20], ["0.5", "1", "2", "5", "10", "20"] if ax is axes[2] else [])
    axes[0].set_ylabel(r"$\Delta E$ (mH)")
    axes[2].set_ylabel(r"$\Delta E$ (mH)")
    for ax in axes[1:3]:
        ax.set_xlabel("shots")
    slot = fig.add_subplot(gs[2, :])
    slot.axis("off")
    h, labels = legend_entries()
    labels = [lab.replace("\n", " ") for lab in labels]
    leg = slot.legend(h, labels, loc="center", ncol=2, fontsize=6.4, handlelength=2.2, handletextpad=0.4, borderpad=0.4,
                      labelspacing=0.45, columnspacing=1.0, **W.LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(h_pad=0.4, w_pad=0.3)
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "hw" / f"fig_hw_ref22_csf.{ext}", dpi=300)
    print(HERE / "hw" / "fig_hw_ref22_csf.png")


def csf_series_10(label):
    """(kind -> array of (CSFs, error mH)) for a CAS(10e,10o) run: hardware, recovery, the same circuits without noise
    (median over the three sets of samples), SKQD (median over the seeds, shots in the range of the shots panel)."""
    d = HERE / "hw" / label
    out = {}
    a = json.loads((d / "analysis.json").read_text())["scan"]
    out["hardware"] = np.array([(r["n_csf"], 1e3 * r["err"]) for r in a if r.get("err") is not None])
    if (d / "recovery.json").exists():
        out["recovery"] = np.array([(r["n_csf"], 1e3 * r["err"]) for r in json.loads((d / "recovery.json").read_text())["scan"]])
    s = json.loads((d / "noisefree_ideal.json").read_text())["scan"]
    out["ideal"] = np.array([(np.median(r["n_csf"]), 1e3 * np.median(r["err"])) for r in s])
    folder, stem = R.REF[label][1]
    rows = [r for f in sorted((R.ORB / folder / "results").glob(f"{stem}.jsonl")) for r in map(json.loads, open(f))
            if r.get("kind") == "scan" and r.get("csf_err_0") is not None]
    xlo, xhi = XLIM[label]
    by = {}
    for r in rows:
        if xlo <= r["shots"] <= xhi:
            by.setdefault(r["shots"], []).append((r["csf_n_0"], 1e3 * r["csf_err_0"]))
    out["skqd"] = np.array([(np.median([v[0] for v in vs]), np.median([v[1] for v in vs])) for _, vs in sorted(by.items())])
    return out


def panel_csf(ax, ser, lab, title, open_ideal=False):
    for kind in ("recovery", "hardware", "ideal", "skqd"):
        if kind not in ser or ser[kind] is None or not len(ser[kind]):
            continue
        v = ser[kind]
        c, ls, mk, _ = R.STYLE[kind]
        kw = dict(mfc="white", mec=c, mew=1.0) if (kind == "ideal" and open_ideal) else dict(W.EDGE)
        ax.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=4, clip_on=False, zorder=3 if kind == "hardware" else 2,
                **kw)
    P.axes_style(ax, lab)
    if title:  # the bottom row of main_csf_all has the systems of the column above
        title_in(ax, title)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.yaxis.set_minor_formatter(W.NullFormatter())
    ax.set_xlabel("CSFs in the subspace")


def zoom(ax, ser, box, xlim, ylim):
    """Zoom inset of the SqDRIFT curves of a CSF panel, with the zoomed region marked in the panel."""
    ins = ax.inset_axes(box)
    for kind in ("recovery", "hardware", "ideal"):
        if kind in ser and ser[kind] is not None and len(ser[kind]):
            v = ser[kind]
            c, ls, mk, _ = R.STYLE[kind]
            ins.plot(v[:, 0], v[:, 1], color=c, ls=ls, marker=mk, ms=3.5, zorder=3 if kind == "hardware" else 2, **W.EDGE)
    ins.set_xscale("log")
    ins.set_yscale("log")
    ins.set_xlim(*xlim)
    ins.set_ylim(*ylim)
    ins.set_xticks([1e3, 3e3], ["1000", "3000"])
    ins.set_yticks([0.2, 0.3, 0.5, 0.8], ["0.2", "0.3", "0.5", "0.8"])
    ins.xaxis.set_minor_formatter(W.NullFormatter())
    ins.yaxis.set_minor_formatter(W.NullFormatter())
    ins.tick_params(labelsize=5.5, length=2, pad=1)
    for sp in ins.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.6)
    ax.indicate_inset_zoom(ins, edgecolor="0.4", lw=0.6)


def main_csf_all():
    """Fig. 6 (Werner 2026-12-16: subspace sizes for all runs, not only the CAS(22e,16o)): full width, top row error
    against shots, bottom row error against the number of singlet CSFs, legend on top."""
    global INS_W
    INS_W = 0.2
    INS_H.update({"10": 0.36, "22": 0.42})
    # larger layouts in (b) and (c), where the panels have room (Werner 2026-12-29)
    BIG.update({W.RUNS[1][0]: ([0.015, 0.03, 0.39, 0.5], (17, 2.2)), LABEL22: ([0.015, 0.03, 0.34, 0.52], (11, 1.8))})
    fig = plt.figure(figsize=(17 * P.CM, 8.4 * P.CM))
    gs = fig.add_gridspec(2, 3)
    top = [fig.add_subplot(gs[0, j]) for j in range(3)]
    bot = [fig.add_subplot(gs[1, j]) for j in range(3)]
    for ax, (label, title), lab in zip(top[:2], RUNS_FIG, "ab"):
        panel_10(ax, label, title, lab)
    panel_22(top[2], "c")
    for j, (label, title) in enumerate(RUNS_FIG):
        panel_csf(bot[j], csf_series_10(label), "de"[j], None)
        # (e) without the zoom inset since 2026-12-21 (Werner, after Hampus: the inset lay over the data)
        bot[j].set_ylim(*top[j].get_ylim())
        bot[j].set_yticks(top[j].get_yticks(), [t.get_text() for t in top[j].get_yticklabels()])
        bot[j].set_ylim(*top[j].get_ylim())
    a = json.loads((HERE / "hw" / LABEL22 / "analysis.json").read_text())
    ser = {"hardware": np.array([(r["n_csf"], 1e3 * r["err"]) for r in a["scan"] if r.get("err") is not None]),
           "recovery": recovery22_csf()}
    f = HERE / "hw" / LABEL22 / "noisefree_ideal.json"
    if f.exists():
        s = json.loads(f.read_text())["scan"]
        ser["ideal"] = np.array([(np.median(r["n_csf"]), 1e3 * np.median(r["err"])) for r in s])
    base = "C_Fe2S2_rohf_split"
    s = PC.series(PC.records(f"{base}_skqd", f"{base}_skqd_large"), "csf")
    ser["skqd"] = s[:, 1:3]
    panel_csf(bot[2], ser, "f", None)
    for ax in (top[2], bot[2]):
        ax.set_ylim(0.15, 120)  # 0.15: the full recovery curve reaches 0.21 mH at 10^6 shots (2026-12-18)
        ax.set_yticks([0.2, 0.5, 1, 2, 5, 10, 20, 50], ["0.2", "0.5", "1", "2", "5", "10", "20", "50"])
    for ax in top:
        ax.set_xlabel("shots")
    top[0].set_ylabel(r"$\Delta E$ (mH)")
    bot[0].set_ylabel(r"$\Delta E$ (mH)")
    for ax in bot + top:
        ax.axhline(1.6, color="0.6", lw=0.6, ls=":", zorder=0)
    h, labels = legend_entries()
    leg = fig.legend(h, labels, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=4, fontsize=6.6, handlelength=2.4,
                     handletextpad=0.4, borderpad=0.4, columnspacing=1.4, **W.LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(h_pad=0.3, w_pad=0.4, rect=(0, 0, 1, 0.92))
    if DRAFT:
        for ext in ("png", "pdf"):
            fig.savefig(HERE / "hw" / f"fig_hw_large_insets_draft.{ext}", dpi=300)
        return
    for ext in ("png", "pdf"):
        fig.savefig(HERE / "hw" / f"fig_hw_ref22_csf_all.{ext}", dpi=300)
        fig.savefig(W.R / "notes" / "figures" / f"study_a_hardware.{ext}", dpi=300)  # Fig. 6 since 2026-12-16 (evening)
    print(HERE / "hw" / "fig_hw_ref22_csf_all.png")


if __name__ == "__main__":
    main_csf_all()
    if not DRAFT:
        canonical_si()
