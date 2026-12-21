"""Draft figures for Sec. III F (spin-adapted solvers in the CASSCF procedure), 2026-12-14, from the runs of Table III
(full, full_b3mr, full_rerun; SqDRIFT rows from full_sqdrift50, which replaces the earlier SqDRIFT setting, as
table_study_b.py):

loops_convergence  top: error of the CASSCF energy against the conventional result per macroiteration (iterations.csv),
                   bottom: number of CSFs of the solver per macroiteration (solver.jsonl); for a few settings the best
                   seed (lowest final error among the seeds whose energy never rises by more than 0.5 mH in one
                   macroiteration, else the seed with the smallest such rise; fresh samples: lowest final error) in
                   three columns (N2 D2h, Fe2S2 localized, Fe2S2 C2h from high-spin ROHF orbitals); one colour, line style
                   and marker per setting (the same in every panel where it occurs), markers every 20th (a), 10th (b)
                   or 5th (c) macroiteration, one legend for the figure
loops_summary      final error against the final share of the CSF space, one marker per calculation (all seeds),
                   colour = sample source, marker = system; open markers: not converged within 200 macroiterations

Usage: python drafts/plot_loops_figs.py [--summary] -> drafts/loops_convergence.{png,pdf}, drafts/loops_c2h_si.{png,pdf}
(and drafts/loops_summary.{png,pdf} with --summary)
"""

import csv
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
B = HERE.parent
sys.path.insert(0, str(B))
sys.path.insert(0, str(B.parent / "study_a"))
import plot_study_a_paper as P  # noqa: E402  (rcParams, CM)
import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("summarize_b", B / "summarize.py")  # study_a has a summarize.py too
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)

DIRS = ["full", "full_b3mr", "full_rerun", "full_sqdrift50", "full_sqdrift50_n2", "full_c2h_rohf", "full_n2_given"]  # later folders replace
# earlier runs; full_c2h_rohf (2026-12-16): C2h from high-spin ROHF orbitals instead of UHF natural orbitals
DEEP = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]
LEGEND_BOX = dict(frameon=True, fancybox=True, shadow=True, edgecolor="black", framealpha=1.0)


def run_dirs():
    """task name -> run folder (the last of DIRS that has it)."""
    out = {}
    for d in DIRS:
        if not (B / d / "results").is_dir():
            continue
        for r in sorted((B / d / "results").iterdir()):
            if (r / "summary.txt").exists():  # finished runs only
                out[r.name.split("_socket_")[1]] = r
    return out


def trace(run):
    stem = run.name.split("_socket_")[0]
    ref = S.REF[stem][1][0]
    it = [(int(r["iter"]), float(r["energy"])) for r in csv.DictReader(open(run / "iterations.csv"))]
    off = round((ref - it[0][1]) / 1000) * 1000  # iterations.csv drops the leading thousands of large energies (Fe2S2)
    it = [(i, e + off) for i, e in it]
    calls = [json.loads(line) for line in open(run / "solver.jsonl")]
    return (np.array([i for i, _ in it]), 1e3 * (np.array([e for _, e in it]) - ref),
            np.arange(1, len(calls) + 1), np.array([c["n_csfs"] for c in calls]), S.FULL[stem])


STYLE = {  # one colour, line style and marker per setting, the same in every panel where the setting occurs
    "exact_fresh": (DEEP[7], ":", "v", True, "exact samples, not accumulated"),
    "exact": (DEEP[0], "-", "o", False, "exact samples"),
    "skqd_casscf": (DEEP[3], "--", "s", False, "SKQD, without the natural-orbital working basis"),
    "skqd": (DEEP[1], "-", "D", False, "SKQD"),
    "sqdrift": (DEEP[2], "-.", "^", False, "SqDRIFT"),
}
COLUMNS = [  # title, last macroiteration shown (None: all), marker spacing (macroiterations), [(task, style)]; working basis: natural orbitals in (a)
    # and (c) unless stated, the localized orbitals in (b); (c): subspace frozen at 2 uH
    ("N$_2$, $D_{2h}$", 100, 10, [  # x axis shortened (Werner 2026-12-15)
        ("B7_N2_gugaexact_fresh_natorb", "exact_fresh"),
        ("B7_N2_gugaexact_natorb", "exact"),
        ("B1_N2_skqd_given", "skqd_casscf"),
        ("B1_N2_skqd_natorb", "skqd"),
        ("B4_N2_sqdrift_natorb", "sqdrift"),
    ]),
    ("Fe$_2$S$_2$ (10e,10o), localized orbitals", 65, 10, [
        ("B4_Fe2S2keep_gugaexact", "exact"),
        ("B2_Fe2S2keep_skqd_bs_1000", "skqd"),
        ("B4_Fe2S2keep_sqdrift_bs", "sqdrift"),
    ]),  # pruning and freeze rows left out of the paper (Werner 2026-12-15)
    ("Fe$_2$S$_2$ (10e,10o), $C_{2h}$", None, 5, [
        ("B5_Fe2S2c2h_skqd_bsloc_given", "skqd_casscf"),
        ("B5_Fe2S2c2h_skqd_bsloc_nofreezebasis", "skqd"),
        ("B5_Fe2S2c2h_sqdrift_bsloc", "sqdrift"),
    ]),
]


COLUMNS_V2 = [  # draft 2026-12-16 (Werner: panels compare different things, titles mix point groups and orbitals): titles
    # name system, active space and the orbitals of the solver; (a) and (b) the sample sources, (a) also without
    # accumulation, (c) the orbitals of the solver; N2 without the natural-orbital working basis only in the SM table
    ("N$_2$ (10e,10o), natural orbitals", 100, 10, [
        ("B7_N2_gugaexact_fresh_natorb", "exact_fresh"),
        ("B7_N2_gugaexact_natorb", "exact"),
        ("B1_N2_skqd_natorb", "skqd"),
        ("B4_N2_sqdrift_natorb", "sqdrift"),
    ]),
    ("Fe$_2$S$_2$ (10e,10o), localized orbitals", 65, 10, [
        ("B4_Fe2S2keep_gugaexact", "exact"),
        ("B2_Fe2S2keep_skqd_bs_1000", "skqd"),
        ("B4_Fe2S2keep_sqdrift_bs", "sqdrift"),
    ]),
    ("Fe$_2$S$_2$ (10e,10o), natural orbitals", None, 5, [
        ("B5_Fe2S2c2h_skqd_bsloc_given", "skqd_casscf"),
        ("B5_Fe2S2c2h_skqd_bsloc_nofreezebasis", "skqd"),
        ("B5_Fe2S2c2h_sqdrift_bsloc", "sqdrift"),
    ]),
]


COLUMNS_V3 = [  # draft 2026-12-16 (Werner: main text shows accumulation and the sample sources; working basis, freezing
    # and the C2h runs to the SM): the same three sample sources in both columns, N2 also without accumulation
    ("N$_2$ (10e,10o)", 100, 20, [  # without the natural-orbital working basis since 2026-12-21 (Werner)
        ("B7_N2_gugaexact_fresh_given", "exact_fresh"),
        ("B7_N2_gugaexact_given", "exact"),
        ("B1_N2_skqd_given", "skqd"),
        ("B4_N2_sqdrift_given", "sqdrift"),
    ]),
    ("Fe$_2$S$_2$ (10e,10o)\nlocalized orbitals", 65, 10, [
        ("B4_Fe2S2keep_gugaexact", "exact"),
        ("B2_Fe2S2keep_skqd_bs_1000", "skqd"),
        ("B4_Fe2S2keep_sqdrift_bs", "sqdrift"),
    ]),
]


def fig_convergence_v3(gap=False):
    """Two columns in one column width (8.5 cm), energy error above, CSFs below, legend on top with the four settings."""
    runs = run_dirs()
    fig, axes = plt.subplots(2, 2, figsize=(8.5 * P.CM, (8.3 if gap else 8.0) * P.CM), sharex="col",  # gap: draft 2026-12-21
                             gridspec_kw=dict(wspace=0.12, hspace=0.06, left=0.15, right=0.99, top=0.83 if gap else 0.85, bottom=0.11))
    used = []
    for j, (title, corner, delta, items) in enumerate(COLUMNS_V3):
        ax_e, ax_n = axes[:, j]
        for task, key in items:
            run = best(runs, task, fresh=key == "exact_fresh")
            c, ls, mk, open_, lab = STYLE[key]
            it, err, calls, ncsf, full = trace(run)
            curve(ax_e, it, np.maximum(err, 1e-4), c, ls, mk, open_, delta)
            curve(ax_n, calls, ncsf, c, ls, mk, open_, delta)
            if key not in used:
                used.append(key)
        ax_e.set_yscale("log")
        ax_e.set_ylim(1e-2, 1e3)
        ax_e.axhline(1.6, color="0.6", lw=0.6, ls=":")
        ax_n.set_yscale("log")
        ax_n.set_ylim(20, 3e4)
        ax_n.axhline(full, color="0.6", lw=0.6, ls=":")
        ax_e.set_xlim(-0.03 * corner, 1.03 * corner)
        ax_e.text(0.97, 0.96, title, transform=ax_e.transAxes, ha="right", va="top", fontsize=6.5, linespacing=1.1)
        ax_e.text(-0.02 if j == 0 else 0.0, 1.02, f"({'ab'[j]})", transform=ax_e.transAxes, fontweight="bold",
                  ha="right" if j == 0 else "left", va="bottom", fontsize=9)  # (b) over its panel (Werner 2026-12-16)
        ax_n.set_xlabel("macroiteration", labelpad=1)
        if j:
            ax_e.tick_params(labelleft=False)
            ax_n.tick_params(labelleft=False)
    axes[0, 0].set_ylabel(r"$E-E_\mathrm{CASSCF}$ (mH)", labelpad=1)
    axes[1, 0].set_ylabel("CSFs", labelpad=1)
    h = [Line2D([], [], color=c, ls=ls, lw=1.1, marker=mk, ms=4, mfc="white" if o else c, mec=c if o else "black",
                mew=1.0 if o else 0.5, label=lab) for c, ls, mk, o, lab in (STYLE[k] for k in used)]
    leg = fig.legend(handles=h, loc="upper center", ncol=2, fontsize=6.5, columnspacing=1.2, handlelength=2.6,
                     borderpad=0.35, labelspacing=0.25, bbox_to_anchor=(0.55, 1.0), **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    return fig


C2H_SI = ("Fe$_2$S$_2$ (10e,10o), $C_{2h}$", None, 5, [  # SM figure (2026-12-16): natural-orbital working basis
    ("B5_Fe2S2c2h_skqd_bsloc_given", "skqd_casscf"),
    ("B5_Fe2S2c2h_skqd_bsloc_nofreezebasis", "skqd"),
    ("B5_Fe2S2c2h_sqdrift_bsloc", "sqdrift"),
])


def fig_c2h_si():
    """SM: Fe2S2 in C2h from high-spin ROHF orbitals, SKQD with and without the natural-orbital working basis and
    SqDRIFT with it; one column, legend on top."""
    runs = run_dirs()
    fig, (ax_e, ax_n) = plt.subplots(2, 1, figsize=(8.5 * P.CM, 7.0 * P.CM), sharex=True,
                                     gridspec_kw=dict(hspace=0.06, left=0.15, right=0.98, top=0.84, bottom=0.12))
    title, corner, delta, items = C2H_SI
    used = []
    for task, key in items:
        c, ls, mk, open_, lab = STYLE[key]
        it, err, calls, ncsf, full = trace(best(runs, task))
        curve(ax_e, it, np.maximum(err, 1e-4), c, ls, mk, open_, delta)
        curve(ax_n, calls, ncsf, c, ls, mk, open_, delta)
        used.append(key)
    ax_e.set_yscale("log")
    ax_e.set_ylim(1e-2, 1e3)
    ax_e.axhline(1.6, color="0.6", lw=0.6, ls=":")
    ax_n.set_yscale("log")
    ax_n.set_ylim(20, 3e4)
    ax_n.axhline(full, color="0.6", lw=0.6, ls=":")
    ax_e.text(0.97, 0.96, title, transform=ax_e.transAxes, ha="right", va="top", fontsize=6.5)
    ax_e.set_ylabel(r"$E-E_\mathrm{CASSCF}$ (mH)", labelpad=1)
    ax_n.set_ylabel("CSFs", labelpad=1)
    ax_n.set_xlabel("macroiteration", labelpad=1)
    h = [Line2D([], [], color=c, ls=ls, lw=1.1, marker=mk, ms=4, mfc="white" if o else c, mec=c if o else "black",
                mew=1.0 if o else 0.5, label=lab) for c, ls, mk, o, lab in (STYLE[k] for k in used)]
    leg = fig.legend(handles=h, loc="upper center", ncol=2, fontsize=6.3, columnspacing=1.0, handlelength=2.4,
                     borderpad=0.35, labelspacing=0.25, bbox_to_anchor=(0.5, 1.0), **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    return fig


SMOOTH = 0.5  # mH: seeds whose energy never rises by more than this in one macroiteration count as smooth


def best(runs, task, fresh=False):
    """the smooth seed (largest rise in one macroiteration below SMOOTH) with the lowest final error; if no seed is
    smooth, the one with the smallest largest rise; fresh samples fluctuate by construction: lowest final error"""
    cand = []
    for seed in range(3):
        run = runs.get(f"{task}_s{seed}")
        if run is None:
            continue
        _, err, _, _, _ = trace(run)
        rise = float(np.diff(err).max()) if len(err) > 1 else 0.0
        cand.append((rise, err[-1], seed, run))
    if not cand:
        return None
    smooth = [c for c in cand if c[0] < SMOOTH]
    if fresh:
        pick = min(cand, key=lambda c: c[1])
    elif smooth:
        pick = min(smooth, key=lambda c: c[1])
    else:
        pick = min(cand, key=lambda c: c[0])
    print(f"{task}: seed {pick[2]}, largest rise {pick[0]:.1f} mH, final {pick[1]:.3f} mH" + ("" if fresh or smooth else
                                                                                              " (no smooth seed)"))
    return pick[3]


def curve(ax, x, y, c, ls, mk, open_, delta):
    """line with markers on a common grid of the panel (every delta-th macroiteration, the same for all curves)"""
    marks = [m for m in range(delta, int(x[-1]) + 1, delta)]
    idx = sorted(set(int(np.argmin(np.abs(x - m))) for m in marks))
    ax.plot(x, y, color=c, ls=ls, lw=1.1)
    ax.plot(x[idx], y[idx], ls="none", marker=mk, ms=4, color=c, mfc="white" if open_ else c,
            mec=c if open_ else "black", mew=1.0 if open_ else 0.5)


def fig_convergence(columns=None):
    columns = columns or COLUMNS
    runs = run_dirs()
    fig, axes = plt.subplots(2, 3, figsize=(17 * P.CM, 7.6 * P.CM), sharex="col",
                             gridspec_kw=dict(wspace=0.18, hspace=0.06, left=0.075, right=0.99, top=0.82, bottom=0.12))
    for j, (title, corner, delta, items) in enumerate(columns):
        ax_e, ax_n = axes[:, j]
        for task, key in items:
            run = best(runs, task, fresh=key == "exact_fresh")
            if run is None:
                print("missing", task)
                continue
            c, ls, mk, open_, lab = STYLE[key]
            it, err, calls, ncsf, full = trace(run)
            curve(ax_e, it, np.maximum(err, 1e-4), c, ls, mk, open_, delta)
            curve(ax_n, calls, ncsf, c, ls, mk, open_, delta)
        ax_e.set_yscale("log")
        ax_e.set_ylim(1e-2, 1e3)  # fitted to the data (Werner 2026-12-15: less white space)
        ax_e.axhline(1.6, color="0.6", lw=0.6, ls=":")
        ax_n.set_yscale("log")
        ax_n.set_ylim(20, 3e4)
        ax_n.axhline(full, color="0.6", lw=0.6, ls=":")
        if corner:
            ax_e.set_xlim(-0.03 * corner, 1.03 * corner)
        ax_e.set_title(title, loc="left", pad=1.5)
        ax_e.text(-0.02, 1.02, f"({'abc'[j]})", transform=ax_e.transAxes, fontweight="bold", ha="right", va="bottom",
                  fontsize=9)
        ax_n.set_xlabel("macroiteration", labelpad=1)
    axes[0, 0].set_ylabel(r"$E-E_\mathrm{CASSCF}$ (mH)", labelpad=1)
    axes[1, 0].set_ylabel("CSFs", labelpad=1)
    h = [Line2D([], [], color=c, ls=ls, lw=1.1, marker=mk, ms=4, mfc="white" if o else c, mec=c if o else "black",
                mew=1.0 if o else 0.5, label=lab) for c, ls, mk, o, lab in STYLE.values()]
    leg = fig.legend(handles=h, loc="upper center", ncol=3, fontsize=7, columnspacing=1.5, handlelength=2.8,
                     borderpad=0.35, labelspacing=0.25, bbox_to_anchor=(0.53, 1.0), **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    return fig


def fig_summary():
    rows = {}
    for d in DIRS:  # later folders replace earlier runs of the same task; folders still running are skipped
        res = B / d / "results"
        if not (B / d / "status.tsv").exists() or any(not (x / "summary.txt").exists() for x in res.iterdir()):
            print("skipped (not finished):", d)
            continue
        for r in S.loops(str(B / d)):
            rows[r["task"]] = r
    import table_study_b  # only the calculations of the paper's table (no freeze/pruning rows of the localized Fe2S2)
    keep = {t for t, _, _ in table_study_b.ROWS if t}
    rows = {k: r for k, r in rows.items() if k.rsplit("_s", 1)[0] in keep}
    src = {"gugaexact": ("exact ground state", DEEP[0]), "skqd": ("SKQD", DEEP[1]), "sqdrift": ("SqDRIFT", DEEP[2])}
    sysm = {"n2_cas10_10": ("o", "N$_2$, $D_{2h}$"), "n2_c1_cas10_10": ("^", "N$_2$, no symmetry, SA-4"),
            "fe2s2_cas10_10": ("s", "Fe$_2$S$_2$, localized"), "step3_c2h_ext": ("D", "Fe$_2$S$_2$, $C_{2h}$")}
    fig, ax = plt.subplots(figsize=(8.5 * P.CM, 7.6 * P.CM))
    for r in rows.values():
        key = next(k for k in src if k in r["task"])
        c = src[key][1]
        mk = sysm[r["stem"]][0]
        share = 100 * r["csf"] / r["full"]
        ax.plot(share, max(r["err_avg"], 1e-3), marker=mk, ms=4.5, ls="none", color=c,
                mfc=c if r["converged"] else "white", mec="black" if r["converged"] else c, mew=0.5 if r["converged"] else 1.0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.axhline(1.6, color="0.6", lw=0.6, ls=":")
    ax.set_xlabel("final share of the CSF space (%)", labelpad=1)
    ax.set_ylabel(r"$E-E_\mathrm{CASSCF}$ (mH)", labelpad=1)
    h = [Line2D([], [], color=c, lw=5, solid_capstyle="butt", label=l) for l, c in src.values()]
    h += [Line2D([], [], color="0.3", marker=m, ls="none", ms=4.5, mec="black", mew=0.5, label=l) for m, l in sysm.values()]
    h = h[:3] + [Line2D([], [], ls="none", label=" ")] + h[3:]  # samplers in the left column, systems in the right
    leg = fig.legend(handles=h, loc="upper center", fontsize=6.5, ncol=2, handlelength=1.6, borderpad=0.3,
                     labelspacing=0.2, columnspacing=1.0, bbox_to_anchor=(0.55, 1.0), **LEGEND_BOX)
    leg.get_frame().set_linewidth(0.6)
    fig.tight_layout(rect=(0, 0, 1, 0.8))
    print(f"{len(rows)} calculations")
    return fig


if __name__ == "__main__":
    if "--draft-gap" in sys.argv:  # draft 2026-12-21: more room between legend and panel labels, not copied into the paper
        f = fig_convergence_v3(gap=True)
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"loops_convergence_draft_gap.{ext}", dpi=300)
        print(HERE / "loops_convergence_draft_gap.png")
        sys.exit()
    if "--v3" in sys.argv:  # two-column draft, not copied into the paper
        f = fig_convergence_v3()
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"loops_convergence_v3.{ext}", dpi=300)
        print(HERE / "loops_convergence_v3.png")
        sys.exit()
    if "--v2" in sys.argv:  # draft with COLUMNS_V2, not copied into the paper
        f = fig_convergence(COLUMNS_V2)
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"loops_convergence_v2.{ext}", dpi=200)
        print(HERE / "loops_convergence_v2.png")
        sys.exit()
    # Fig. 7 since 2026-12-16: the two-column version (COLUMNS_V3); the C2h panel is an SM figure; the draft
    # loops_summary (not in the paper) only with --summary, it reads the OpenMolcas outputs (not in the data repository)
    figs = [("loops_convergence", lambda: fig_convergence_v3(gap=True)), ("loops_c2h_si", fig_c2h_si)]  # gap since 2026-12-21
    if "--summary" in sys.argv:
        figs.append(("loops_summary", fig_summary))
    for name, make in figs:
        f = make()
        for ext in ("png", "pdf"):
            f.savefig(HERE / f"{name}.{ext}", dpi=300)
        plt.close(f)
        print(HERE / f"{name}.png")
