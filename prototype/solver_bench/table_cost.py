"""Cost table of the GUGA subspace solver (supplementary material, tab:si_cost) from the retiming of run_bench_v1.sh
with the released standalone solver v1.0.0, one set at a time on an otherwise idle machine (2026-12-21):
runs_v1/<set>/result (sizes, Davidson iterations, times of the steps) and runs_v1/<set>/time.txt (wall time, peak
memory). The earlier results of the version within NECI (run_bench.sh, 8 sets at a time on a shared machine) remain in
inputs/<set>/; --old reads those.

Usage: python table_cost.py   (writes notes/paper/overleaf/apl/si_cost.tex and prints the numbers used in the text)
"""

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "notes" / "paper" / "overleaf" / "apl" / "si_cost.tex"
GROUPS = [("n2_18", r"N$_2$, CAS(10e,18o), canonical RHF orbitals, $A_g$"),
          ("fe_rohf_split", r"[Fe$_2$S$_2$(SCH$_3$)$_4$]$^{2-}$, CAS(22e,16o), split-localized ROHF orbitals, no symmetry"),
          ("fe_rohf_can", r"[Fe$_2$S$_2$(SCH$_3$)$_4$]$^{2-}$, CAS(22e,16o), canonical ROHF orbitals, no symmetry")]
# 2026-12-17: the ROHF bases of the paper instead of the earlier natural-orbital (fe_no) and split (fe_split) sets


RUNS = HERE / ("inputs" if "--old" in sys.argv else "runs_v1")


def read(name):
    d = RUNS / name
    r = (d / "result").read_text()
    t = (d / "time.txt").read_text()
    g = lambda key: re.search(rf"# {key} (\S+)", r).group(1)  # noqa: E731
    wall = [float(x) for x in re.search(r"Elapsed.*: (\S+)", t).group(1).split(":")]
    return dict(n_conf=int(g("n_configurations")), n_csf=int(g("n_csfs")), nnz=int(g("n_nonzero")),
                it=int(g("davidson_iterations")), gen=float(g("time_csf_generation")),
                h=float(g("time_hamiltonian")), dav=float(g("time_davidson")), rdm=float(g("time_rdms")),
                wall=sum(v * 60 ** i for i, v in enumerate(reversed(wall))),
                rss=int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1)) * 1024)


def thin(n):
    return f"{n:,}".replace(",", r"\,")


def sci(x):
    m, e = f"{x:.1e}".split("e")
    return rf"${m}\times10^{{{int(e)}}}$"


def sec(x):
    if x < 0.05:
        return r"$<0.1$"
    return f"{x:.1f}" if x < 10 else thin(round(x))


def gb(b):
    x = b / 1e9
    return f"{x:.2f}" if x < 1 else (f"{x:.1f}" if x < 10 else f"{x:.0f}")


def main():
    meta = json.loads((HERE / "inputs" / "sets.json").read_text())
    rows, allr = [], []
    for sysname, title in GROUPS:
        rows.append(rf"\multicolumn{{9}}{{l}}{{\emph{{{title}}}}} \\")
        sets = sorted((k for k, m in meta.items() if m["system"] == sysname),
                      key=lambda k: ("product" in k, meta[k]["shots"]))
        for k in sets:
            r = read(k)
            assert r["n_csf"] == meta[k]["n_csfs_expected"], k
            allr.append((k, r))
            shots = sci(meta[k]["shots"]).replace("1.0\\times", "")
            label = (rf"$\alpha\times\beta$ product, {shots}" if "product" in k else shots)
            rows.append(" & ".join([label, thin(r["n_conf"]), thin(r["n_csf"]), sci(r["nnz"]), str(r["it"]),
                                    sec(r["h"]), sec(r["rdm"]), sec(r["wall"]), gb(r["rss"])])
                        + r" \\")
    body = "\n".join(rows)
    OUT.write_text(rf"""\begin{{tabular}}{{lrrrrrrrr}}
\toprule
shots & configurations & CSFs & nonzero elements & iterations & $t_H$ (s) & $t_\mathrm{{RDM}}$ (s) & total (s) & memory (GB) \\
\midrule
{body}
\bottomrule
\end{{tabular}}
""")
    print(OUT)
    big = [(k, r) for k, r in allr if r["n_csf"] > 1e4]
    print("max CSF generation time:", max(r["gen"] for _, r in allr), "s")
    print("t_RDM / t_H for sets with > 1e4 CSFs:", min(r["rdm"] / r["h"] for _, r in big), max(r["rdm"] / r["h"] for _, r in big))
    for sysname, _ in GROUPS:
        rs = [r for k, r in allr if meta[k]["system"] == sysname]
        print(f"{sysname}: nonzero per CSF {min(r['nnz'] / r['n_csf'] for r in rs):.0f} to {max(r['nnz'] / r['n_csf'] for r in rs):.0f}, "
              f"Davidson iterations {min(r['it'] for r in rs)} to {max(r['it'] for r in rs)}")
    k, r = max(allr, key=lambda kr: kr[1]["n_csf"])
    print(f"largest set {k}: {r['n_csf']} CSFs, {r['nnz']:.2e} nonzeros, {r['rss'] / 1e9:.1f} GB, {r['wall'] / 3600:.2f} h")
    print("bytes per nonzero (sets with > 1e8 nonzeros):", [round(r["rss"] / r["nnz"], 1) for _, r in allr if r["nnz"] > 1e8])
    print("nonzeros per CSF:", {k: round(r["nnz"] / r["n_csf"]) for k, r in allr})
    print("t_D / t_H fe_no:", {k: round(r["dav"] / r["h"], 2) for k, r in allr if k.startswith("fe_no")})


if __name__ == "__main__":
    main()
