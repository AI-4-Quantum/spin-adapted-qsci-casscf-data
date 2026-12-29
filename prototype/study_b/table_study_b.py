"""Study B table for the paper: the per-setting medians of summary_all.md as LaTeX
(notes/paper/overleaf/apl/table_loops.tex). No numbers are typed by hand.

Usage: python summarize.py full full_b3mr full_rerun > summary_all.md; python table_study_b.py [--draft]
(--draft: write table_loops_draft.tex here instead of the paper's table)
"""

import json
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "notes" / "paper" / "overleaf" / "apl" / "table_loops.tex"

ROWS = [  # setting, system column, samples column (None: section heading); freeze and pruning rows of the localized
    # Fe2S2 block (B6_*) left out (Werner 2026-12-15; pruning only mentioned in the Methods); state-averaged and
    # state-specific rows (B3_N2SA2, B10_*, B8_N2SS2, B3_N2C1SA4*) left out with their SM section (Werner 2026-12-19)
    (None, r"N$_2$, CAS(10e,10o), $D_{2h}$ (2\,640 $A_g$ CSFs)", None),
    # natural-orbital working basis (B*_natorb) and the C2h block from high-spin ROHF orbitals (B5_Fe2S2c2h_*) left out
    # with their SM section (Werner 2026-12-21); setting column only for the rows that differ from the default
    ("B1_N2_skqd_given", "", "SKQD, RHF"),
    ("B4_N2_sqdrift_given", "", "SqDRIFT, RHF"),
    ("B7_N2_gugaexact_given", "", "exact ground state"),
    ("B7_N2_gugaexact_fresh_given", "not accumulated", "exact ground state"),
    (None, r"Fe$_2$S$_2$, CAS(10e,10o), localized orbitals (19\,404 CSFs)", None),
    ("B4_Fe2S2keep_gugaexact", "", "exact ground state"),
    ("B2_Fe2S2keep_skqd_bs_1000", "", "SKQD, open-shell"),
    ("B2_Fe2S2keep_skqd_bs_3000", r"$3\times10^3$ shots", "SKQD, open-shell"),
    ("B4_Fe2S2keep_sqdrift_bs", "", "SqDRIFT, open-shell"),
]


def settings():
    out = {}
    for f in (HERE / "summary_all.md", HERE / "summary_sqdrift50.md", HERE / "summary_c2h_rohf.md",
              HERE / "summary_excited.md", HERE / "summary_n2_given.md"):
        # summary_n2_given.md (2026-12-21, python summarize.py full_n2_given): N2 exact samples and SqDRIFT without the
        # natural-orbital working basis
        # summary_excited.md (2026-12-17, python summarize.py full_ss full_sa_final): N2 SA-2 with a second SKQD start
        # determinant and state-specific CASSCF of root 2 (error of root 2 against conventional state-specific CASSCF)
        # summary_c2h_rohf.md (2026-12-16, python summarize.py full_c2h_rohf): the C2h calculations started from high-spin
        # ROHF orbitals (prototype/c2h_rohf) replace those from UHF natural orbitals  # the SqDRIFT reruns (diagonal terms kept, N = 50,
        # k = 1-3, 100 circuits per k; 2026-12-02; N2 in natural orbitals 2026-12-14) replace the SqDRIFT rows of the
        # earlier setting (python summarize.py full_sqdrift50 full_sqdrift50_n2 > summary_sqdrift50.md)
        text = f.read_text().split("## Per setting", 1)[1].split("##", 1)[0]
        for line in text.splitlines():
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) == 9 and cells[0].startswith("B"):
                out[cells[0]] = dict(n=cells[1], conv=cells[2], err=cells[3], it=cells[4], csf=cells[5],
                                     share=cells[6])
    return out


# setting -> stem of its runs in full_ladder (final CASSCF calculations repeated with --extra-spins, same seeds)
LADDER = {"B4_Fe2S2keep_gugaexact": "B4_Fe2S2keep_gugaexact", "B2_Fe2S2keep_skqd_bs_1000": "B2_Fe2S2keep_skqd_bs_1000",
          "B4_Fe2S2keep_sqdrift_bs": "B4_Fe2S2keep_sqdrift_bs"}


def exchange(stem):
    """J (cm^-1) of the ladder of the last solver call, slope of E(S) - E(0) against S(S+1) with free intercept, one
    value per seed (Sec. III D of the main text)."""
    out = []
    for f in sorted((HERE / "full_ladder" / "results").glob(f"*_{stem}_s[0-9]/solver.jsonl")):
        rec = json.loads(f.read_text().strip().splitlines()[-1])
        e = np.array([rec["energies"][0]] + [rec["spin_ladder"][str(2 * s)]["energy"] for s in range(1, 6)])
        ss = np.arange(6)
        out.append(np.polyfit(ss * (ss + 1), (e - e[0]) * 219474.6313632, 1)[0])
    return out


def rng(text, fmt):
    """median [min, max]; fmt(x) formats a number, or fmt(median) returns that formatter (same digits in a cell)."""
    m = re.match(r"([-\d.]+)(?: \[([-\d.]+), ([-\d.]+)\])?", text)
    x = [float(x) for x in m.groups() if x is not None]
    f = fmt(x[0])
    v = [f(y) for y in x] if callable(f) else [fmt(y) for y in x]
    return v[0] if len(v) == 1 else f"{v[0]} [{v[1]}, {v[2]}]"


def main():
    s = settings()
    num = lambda x: f"{int(round(x)):,}".replace(",", "\\,")
    err = lambda ref: (lambda x: f"{x:.3f}") if ref < 1 else (lambda x: f"{x:.2f}") if ref < 10 else (lambda x: f"{x:.1f}")
    lines = [r"\begin{tabular}{llrrrr}", r"\hline\hline",
             r"setting & samples & $\Delta E$ (mH) & iterations & CSFs & $J$ (cm$^{-1}$) \\", r"\hline"]
    for key, system, samples in ROWS:
        if key is None:
            lines.append(rf"\multicolumn{{6}}{{l}}{{\emph{{{system}}}}} \\")
            continue
        r = s[key]
        share = r["share"].split()[0]
        it = rng(r["it"], lambda x: str(int(x))) + ("$^a$" if r["conv"] == "0" else "$^c$" if r["conv"] != r["n"] else "")
        j = exchange(LADDER[key]) if key in LADDER else []
        jt = f"{np.median(j):.1f} [{min(j):.1f}, {max(j):.1f}]" if j else ""
        lines.append(f"{system} & {samples} & {rng(r['err'], err)} & {it} & "
                     f"{rng(r['csf'], num)} ({share}\\,\\%) & {jt} \\\\")
    lines += [r"\hline\hline", r"\end{tabular}", ""]
    out = HERE / "table_loops_draft.tex" if "--draft" in sys.argv else OUT
    out.write_text("\n".join(lines))
    print(out)


if __name__ == "__main__":
    main()
