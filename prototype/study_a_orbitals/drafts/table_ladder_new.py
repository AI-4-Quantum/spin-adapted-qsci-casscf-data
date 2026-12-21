"""Table II (exchange coupling J from one S = 0 sample set), Fe2S2 CAS(10e,10o) in the ROHF bases of the paper (localized and
canonical) and, to show the effect of the orbital optimization, in the CASSCF bases of the earlier version (localized and
natural orbitals; study_a/full/results, SqDRIFT with diagonal terms kept from study_a/sqdrift_diag_ladder). J from
the median energies E(S) of the CSF subspaces of S = 0 ... 5 on the configurations of the same samples, linear fit of
E(S) - E(0) against S(S+1) (as plot_study_a_paper.ladder_table); "--" if a state of the ladder is more than 10 mH above
the exact one. Exact J from the exact ladder of each basis (reference records).
Usage: python table_ladder_new.py -> notes/paper/overleaf/apl/table_ladder.tex and drafts/table_ladder_new.tex (printed)"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ORB = HERE.parent
HARTREE_CM = 219474.6313632
CASSCF_RES = ORB.parent / "study_a" / "full"
CAS_LADDER = ORB.parent / "study_a" / "sqdrift_diag_ladder"
TAB = ORB.parents[1] / "notes" / "paper" / "overleaf" / "apl" / "table_ladder.tex"
# Slim table (Werner 2026-12-19): only SKQD (K=16) and SqDRIFT (N=50) from the open-shell determinant; no canonical ROHF
# block, no exact-sample, LUCJ-UHF or SqDRIFT N=5 rows (sources: X5_*_exact, X5_*_lucj-uhf, runs_orb5 X6_*_N5).
SRC = {  # label -> (folder, glob), ROHF bases
    "SKQD": ("runs", "X1_{s}_K16"),
    "SqDRIFT": ("runs_orb8", "X6_{s}_N50_s[0-9]"),
}
SRC_CASSCF = {  # CASSCF bases (as the earlier Table II); SqDRIFT with diagonal terms kept (sqdrift_diag_ladder, 2026-12-14)
    "SKQD": (CASSCF_RES, "A4_{s}_bs_K16"),
    "SqDRIFT": (CAS_LADDER, "A6d_{s}_N50_s[0-9]"),
}


def load(folder, stem):
    return [r for f in sorted((ORB / folder / "results").glob(f"{stem}.jsonl")) for r in map(json.loads, open(f))]


def fit(e):
    s = np.array(sorted(e))
    return np.polyfit(s * (s + 1), np.array([e[k] for k in s]) - e[0], 1)[0] * HARTREE_CM


SHOTS = (1000, 3000, 10000, 30000, 100000)
lines = [r"\begin{tabular}{llrrrrr}", r"\hline\hline",
         r"orbitals & samples & $10^3$ & $3\times10^3$ & $10^4$ & $3\times10^4$ & $10^5$ \\", r"\hline"]
BLOCKS = [("Fe2S2_rohf_loc", "ROHF, localized", SRC, "runs", "X5_{s}_exact"),
          ("Fe2S2_loc", "CASSCF, localized", SRC_CASSCF, CASSCF_RES, "A5_{s}_exact"),
          ("Fe2S2_NO", "CASSCF, natural", SRC_CASSCF, CASSCF_RES, "A5_{s}_exact")]
for s, label, src, ref_folder, ref_stem in BLOCKS:
    ref = {}
    for r in load(ref_folder, ref_stem.format(s=s)):
        if r.get("kind") == "reference":
            ref[r["stot"] // 2] = r["energy"]
    assert len(ref) == 6, ref
    for name, (folder, stem) in src.items():
        rows = [r for r in load(folder, stem.format(s=s)) if r.get("kind") == "scan"]
        seeds = len({r["seed"] for r in rows})
        cells = []
        for shots in SHOTS:
            v = [r for r in rows if r["shots"] == shots]
            e, worst = {}, 0.0
            for S in range(6):
                es = [r.get(f"csf_E_{2 * S}") for r in v]
                if es and all(x is not None for x in es):
                    e[S] = float(np.median(es))
                    worst = max(worst, float(np.median([r[f"csf_err_{2 * S}"] for r in v])))
            cells.append(f"{fit(e):.1f}" if len(e) == 6 and worst < 0.010 else "--")
        lines.append(f"{label} & {name} & " + " & ".join(cells) + r" \\")  # no comments in the paper sources
        print(f"{label}, {name}: {seeds} seeds")
    ref_name = ("CASCI (" + label + ")") if label.startswith("ROHF") else ("conventional CASSCF (" + label.split(", ")[1] + ")")  # not "exact" (Werner 2026-12-17)
    lines.append(rf"\multicolumn{{2}}{{l}}{{{ref_name}}} & \multicolumn{{5}}{{c}}{{{fit(ref):.1f}}} \\")
lines += [r"\hline\hline", r"\end{tabular}", ""]
(HERE / "table_ladder_new.tex").write_text("\n".join(lines))
TAB.write_text("\n".join(lines))
print("\n".join(lines))
