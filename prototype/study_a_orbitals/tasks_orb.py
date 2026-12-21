"""Task list of the fixed-orbital study in the new orbitals (study A protocol, kit/studies/scan.py, one task = one core):
N2 CAS(10e,10o) canonical RHF; Fe2S2 CAS(10e,10o): high-spin ROHF (canonical and localised) and RHF (AVAS 5+5, demonstration).
Sampler set per system (10 seeds, 10 ... 1e5 shots): exact, SKQD K = 16 (exact evolution) from the local determinant (N2:
RHF, Fe2S2 RHF basis: RHF determinant) and, for the ROHF bases, also from the CSF of the two S = 5/2 sites, SqDRIFT N = 20
(k = 1..3, 500 circuits, plain draws, diagonal terms kept) from the same starts (one task per seed), LUCJ (RHF/CCSD) and
LUCJ-UHF for Fe2S2.

Usage: python tasks_orb.py full|dry > tasks_orb.json
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
R = HERE.parents[1]
F = {"N2_rhf": HERE / "n2/n2_rhf.FciDmp", "Fe2S2_rohf": HERE / "fe2s2/fe2s2_rohf.FciDmp",
     "Fe2S2_rohf_loc": HERE / "fe2s2/fe2s2_rohf_loc.FciDmp", "Fe2S2_rhf": HERE / "fe2s2/fe2s2_rhf.FciDmp"}
SHOTS = "10,30,100,300,1000,3000,10000,30000,100000"
LADDER = ["--ladder", "2,4,6,8,10"]
LOC = "11111000000000011111"       # alpha on site A (orbitals 0-4), beta on site B (5-9) of the localised basis
CLOSED = "11111000001111100000"    # RHF basis: the five occupied orbitals (0-4) doubly occupied
U = str(HERE / "fe2s2/rohf_to_loc.npy")
CSF = {"Fe2S2_rohf": str(HERE / "fe2s2/csf_rohf.npy"), "Fe2S2_rohf_loc": str(HERE / "fe2s2/csf_rohf_loc.npy")}
SQD = ["--sqdrift-k", "3", "--sqdrift-randomizations", "500", "--sqdrift-groups", "20", "--sqdrift-no-filter",
       "--sqdrift-keep-diagonal"]


def ref(system, prefix):
    """Start options per system and sampler prefix (skqd, sqdrift)."""
    if system == "Fe2S2_rohf":
        return [f"--{prefix}-reference", LOC, f"--{prefix}-rotation", U]
    if system == "Fe2S2_rohf_loc":
        return [f"--{prefix}-reference", LOC]
    if system == "Fe2S2_rhf":
        return [f"--{prefix}-reference", CLOSED]
    return []


def tasks():
    out = []

    def add(name, system, args, seeds="all", est=10.0):
        out.append(dict(name=name, set=name.split("_")[0], system=system, extra=False, est_min=est, seeds=seeds,
                        shots=SHOTS, fcidump=str(F[system]),
                        args=args + (LADDER if system.startswith("Fe2S2") else []) + ["--det-list", "--no-product"]))

    skqd = ["--samplers", "skqd", "--skqd-krylov-dim", "16", "--skqd-evolution", "exact"]
    for s in F:
        add(f"X5_{s}_exact", s, ["--samplers", "exact"], est=10)
        add(f"X1_{s}_K16", s, skqd + ref(s, "skqd"), est=20)
        add(f"X5_{s}_lucj", s, ["--samplers", "lucj"], est=10)
        if s.startswith("Fe2S2_rohf"):
            add(f"X1_{s}_K16_csf", s, skqd + ["--skqd-reference-vector", CSF[s]], est=20)
            add(f"X5_{s}_lucj-uhf", s, ["--samplers", "lucj-uhf", "--lucj-uhf-guess", LOC]
                + (["--lucj-uhf-rotation", U] if s == "Fe2S2_rohf" else []), est=10)
        for seed in range(10):
            add(f"X6_{s}_N20_s{seed}", s, ["--samplers", "sqdrift"] + SQD + ref(s, "sqdrift"), seeds=[seed], est=40)
            if s in CSF:
                add(f"X6_{s}_N20_csf_s{seed}", s, ["--samplers", "sqdrift"] + SQD + ref(s, "sqdrift")
                    + ["--sqdrift-reference-vector", CSF[s]], seeds=[seed], est=40)
    return out


if __name__ == "__main__":
    t = tasks()
    if sys.argv[1] == "dry":  # every kind once, seed 0, 1000 shots, few circuits
        seen, out = set(), []
        for x in t:
            key = x["name"].rsplit("_s", 1)[0]
            if key in seen:
                continue
            seen.add(key)
            args = list(x["args"])
            if "--sqdrift-randomizations" in args:
                args[args.index("--sqdrift-randomizations") + 1] = "5"
            out.append({**x, "name": key, "seeds": [0], "shots": "100,1000", "args": args, "est_min": 1.0})
        t = out
    json.dump(t, sys.stdout, indent=1)
