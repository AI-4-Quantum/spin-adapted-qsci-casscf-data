"""SqDRIFT with N = 50 (k = 1..3, 500 circuits per k, plain draws, diagonal terms kept) for the three panels of the
Fig. 3 / Fig. 4 drafts (N2 RHF, Fe2S2 localised ROHF, Fe2S2 canonical ROHF), ten seeds (Werner's go 2026-12-04, after
pilot D): X6_{s}_N50_s{seed} as X6_{s}_N20 of tasks_orb.py (CSF subspace, product with spin penalty) and
P_{s}_N50_s{seed} as P_{s}_N20 of runs_nopen (product without spin penalty, samples saved). Seeds 0-2 of X6 for N2_rhf
and Fe2S2_rohf_loc are the pilot-D runs (runs_pilotD/results/D_{s}_N50_k3_c500_s{seed}.jsonl, same arguments); they
are linked into runs_orb8/results by link_pilot().

Usage: python tasks_orb8.py full|dry > tasks_orb8[_dry].json;  python tasks_orb8.py link   (after the run)
"""
import json
import sys

from tasks_orb import F, HERE, LADDER, SHOTS, ref

SYSTEMS = ["N2_rhf", "Fe2S2_rohf_loc", "Fe2S2_rohf"]
SQD = ["--samplers", "sqdrift", "--sqdrift-k", "3", "--sqdrift-randomizations", "500", "--sqdrift-groups", "50",
       "--sqdrift-no-filter", "--sqdrift-keep-diagonal"]
PILOT = {("N2_rhf", s) for s in range(3)} | {("Fe2S2_rohf_loc", s) for s in range(3)}


def tasks(out="runs_orb8"):
    t = []
    for s in SYSTEMS:
        lad = LADDER if s.startswith("Fe2S2") else []
        est = 80.0 if s == "Fe2S2_rohf" else 65.0
        for seed in range(10):
            base = dict(system=s, extra=False, est_min=est, seeds=[seed], shots=SHOTS, fcidump=str(F[s]))
            if (s, seed) not in PILOT:
                t.append(dict(name=f"X6_{s}_N50_s{seed}", set="X6", **base,
                              args=SQD + ref(s, "sqdrift") + lad + ["--det-list", "--no-product"]))
            name = f"P_{s}_N50_s{seed}"
            t.append(dict(name=name, set="P", **base,
                          args=SQD + ref(s, "sqdrift") + ["--product-only", "--product-spin-penalty", "off",
                                                          "--save-samples", str(HERE / out / "samples" / name)] + lad))
    return t


def link_pilot():
    res = HERE / "runs_orb8" / "results"
    for s, seed in sorted(PILOT):
        dst = res / f"X6_{s}_N50_s{seed}.jsonl"
        if not dst.exists():
            dst.symlink_to(HERE / "runs_pilotD" / "results" / f"D_{s}_N50_k3_c500_s{seed}.jsonl")
        print(dst, "->", dst.resolve())


if __name__ == "__main__":
    if sys.argv[1] == "link":
        link_pilot()
        sys.exit()
    if sys.argv[1] == "dry":
        out = []
        for x in tasks("dry8"):
            if x["seeds"] != [3]:
                continue
            a = list(x["args"])
            a[a.index("--sqdrift-randomizations") + 1] = "5"
            out.append({**x, "name": x["name"].replace("_s3", "_dry"), "shots": "100,1000", "args": a, "est_min": 1.0})
        json.dump(out, sys.stdout, indent=1)
    else:
        json.dump(tasks(), sys.stdout, indent=1)
