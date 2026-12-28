"""Table of the OpenMolcas 2027 example loops (energies from the RASSCF logs, subspace data from the server logs).
The size of the full determinant space is RASSCF's "Number of determinants" (target irrep: 8152 in D2h for the
CAS(10,10), 400 for the CAS(6,6) without symmetry). <S^2> is printed but not tabulated (Werner, 2026-10-20).
Usage: python make_table.py  ->  prints a summary and writes notes/paper/overleaf/om2027/table_n2.tex
       python make_table.py --apl  ->  the same with the SqDRIFT reruns (runs_sqdrift50: diagonal terms kept, N = 50,
       k = 1-3, 100 circuits per k, 2026-12-04) -> notes/paper/overleaf/apl/table_n2.tex (APL supplement; the
       OpenMolcas 2027 draft keeps the original runs)"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).parent
APL = "--apl" in sys.argv
ROWS = [("sqd", "SQD, LUCJ samples (2 layers)"), ("sqdrift", "SqDRIFT"), ("skqd", "SKQD"), ("vqe", "VQE, UCCSD"),
        ("varqite", "VarQITE, UCCSD")]  # exact-sample SQD left out (Werner, 2026-10-20); runs stay in results/
TITLE = {"cas66": "CAS(6e,6o), %d determinants", "cas1010": "CAS(10e,10o) in $D_{2h}$, %d determinants"}


def rasscf(run):
    log = next(p for p in run.glob("*.log") if p.name != "server.log").read_text()
    e = float([l for l in log.splitlines() if "RASSCF root number  1 Total energy" in l][-1].split()[-1])
    it = re.findall(r"Convergence after\s*(\d+)\s+iterations", log)[-1]  # RASSCF (SCF: "Iterations"); "after127" from 100 on
    return e, int(it)


def n_determinants(run):
    log = next(p for p in run.glob("*.log") if p.name != "server.log").read_text()
    return int([l for l in log.splitlines() if "Number of determinants" in l][0].split()[-1])


def last_info(run):
    lines = [l for l in (run / "server.log").read_text().splitlines() if "[omq-socket] info" in l]
    return json.loads(lines[-1].split("info ", 1)[1]) if lines else {}


def main():
    lines = [r"\begin{tabular}{lrrr}", r"\toprule", r"solver & $\Delta E$ (mH) & iterations & subspace \\", r"\midrule"]
    for system in ("cas66", "cas1010"):
        native = HERE / "results" / f"n2_{system}_native_native"
        eref, itref = rasscf(native)
        full = n_determinants(native)
        print(f"{system}: native {eref:.8f} Eh, {itref} iterations, {full} determinants")
        lines.append(r"\multicolumn{4}{l}{\emph{" + TITLE[system] % full + r"}} \\")
        lines.append(f"conventional CASSCF & 0 & {itref} & \\\\")
        for tag, label in ROWS:
            if APL:  # the APL paper says QSCI (Werner 2026-12-15)
                label = label.replace("SQD", "QSCI")
            run = HERE / "results" / f"n2_{system}_socket_{tag}"
            if APL and tag == "sqdrift":
                run = HERE / "runs_sqdrift50" / "results" / f"n2_{system}_socket_E_{system}_sqdrift50"
            if not (run / "server.log").exists():
                continue
            e, it = rasscf(run)
            info = last_info(run)
            dim = info.get("n_determinants", info.get("n_det_product"))
            size = f"{dim} ({100 * dim / full:.0f}\\,\\%)" if dim else f"{info.get('n_params')} parameters"
            de = 1e3 * (e - eref)
            s2 = info.get("spin_square")
            print(f"  {tag:10s} dE = {de:8.3f} mH  it {it:3d}  {size:24s} <S2> {s2:.1e}")
            lines.append(f"{label} & {'0.00' if abs(de) < 0.005 else f'{de:.2f}'} & {it} & {size} \\\\")
        if system == "cas66":
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    target = HERE / "../../notes/paper/overleaf" / ("apl" if APL else "om2027") / "table_n2.tex"
    target.write_text("\n".join(lines) + "\n")  # no comments in the paper sources (written by this script)
    print("wrote", target.resolve())


if __name__ == "__main__":
    main()
