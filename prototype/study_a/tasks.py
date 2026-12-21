"""Study A of cluster/STUDY_PLAN.md on ai4q: the task list for kit/studies/scan.py (one task = one process, one core).

Usage: python tasks.py full|dry > tasks.json

full: the plan (A1-A6) plus the extras proposed on 2026-11-05: tasks marked "extra" (the 768 000-sample N2 run for
      N = 5 and 50, A6 with the redraw filter at N = 20), and --sector reference on every Fe2S2 NO run from the
      broken-symmetry start (the plan asks for it in A6 only; it adds sec_* records, the csf_* numbers are unchanged).
dry : every distinct command once: seed 0, 1000 shots (768 000-sample runs: 1000 and 768000), A6 with 5 instead of 500
      circuits per k. Checks options, paths and the code paths, not the timings of A6.
"""

import json
import sys
from pathlib import Path

R = Path(__file__).resolve().parents[2]
FCI = R / "cluster/agent_kit/studies/fcidump"
SYS = {"N2": "n2_cas10_d2h.FciDmp", "Fe2S2_NO": "fe2s2_no.FciDmp", "Fe2S2_loc": "fe2s2_loc.FciDmp"}
LADDER = ["--ladder", "2,4,6,8,10"]
BS = "11111000000000011111"  # alpha on Fe1 orbitals 1-5, beta on Fe2 orbitals 6-10 of the localised basis
ROT = str(FCI / "fe2s2_no_to_loc_rotation.npy")
SHOTS = "1000,3000,10000,30000,100000"
SHOTS_768K = SHOTS + ",300000,768000"
SEEDS = list(range(10))
SECTOR = ["--sector", "reference"]


def bs(system, prefix, occ_opt=None):
    """Broken-symmetry start for a sampler option prefix (skqd, sqdrift, lucj-uhf)."""
    occ_opt = occ_opt or f"--{prefix}-reference"
    return [occ_opt, BS] + ([f"--{prefix}-rotation", ROT] if system == "Fe2S2_NO" else [])


def tasks():
    out = []

    def add(name, set_, system, args, seeds="all", est=10.0, extra=False, shots=SHOTS):
        out.append(dict(name=name, set=set_, system=system, extra=extra, est_min=est, seeds=seeds, shots=shots,
                        fcidump=str(FCI / SYS[system]),
                        args=args + (LADDER if system.startswith("Fe2S2") else []) + ["--det-list", "--no-product"]))

    def skqd(k=16, dt_scale=None, evolution="exact"):
        a = ["--samplers", "skqd", "--skqd-krylov-dim", str(k), "--skqd-evolution", evolution]
        if evolution == "trotter":
            a += ["--skqd-trotter-order", "1"]  # ffsim order 1 = second order, 1 step per dt (SKQDSampler default)
        if dt_scale is not None:
            a += ["--skqd-dt-scale", str(dt_scale)]
        return a

    settings = [(f"K{k}", dict(k=k)) for k in (4, 8, 16, 32)] + \
               [(f"dt{s:g}", dict(dt_scale=s)) for s in (0.5, 2)] + [("trotter", dict(evolution="trotter"))]
    set_of = lambda tag: "A1" if tag.startswith("K") else "A2" if tag.startswith("dt") else "A3"  # noqa: E731
    est_skqd = lambda s, tag: (4 if s == "N2" else 20) * (2 if tag == "K32" else 1)  # noqa: E731
    for s in SYS:  # A1-A3: RHF start
        for tag, kw in settings:
            add(f"{set_of(tag)}_{s}_{tag}", set_of(tag), s, skqd(**kw), est=est_skqd(s, tag))
    for s in SYS:  # A4: UHF start (default starts) at K = 16
        add(f"A4_{s}_uhf_K16", "A4", s, skqd() + ["--skqd-reference", "uhf"], est=est_skqd(s, "K16"))
    for s in ("Fe2S2_NO", "Fe2S2_loc"):  # A4: broken-symmetry start, A1-A3 settings
        for tag, kw in settings:
            add(f"A4_{s}_bs_{tag}", "A4", s, skqd(**kw) + bs(s, "skqd") + (SECTOR if s == "Fe2S2_NO" else []),
                est=est_skqd(s, tag))
    for s in SYS:  # A5: samplers at the same shots (SqDRIFT at our earlier setting; Fe2S2 loc from the BS determinant)
        add(f"A5_{s}_exact", "A5", s, ["--samplers", "exact"], est=10)
        add(f"A5_{s}_lucj", "A5", s, ["--samplers", "lucj"], est=10)
        add(f"A5_{s}_sqdrift", "A5", s, ["--samplers", "sqdrift"] + (bs(s, "sqdrift") if s == "Fe2S2_loc" else []),
            est=20)
        if s != "N2":
            add(f"A5_{s}_lucj-uhf_bs", "A5", s, ["--samplers", "lucj-uhf"] + bs(s, "lucj-uhf", "--lucj-uhf-guess")
                + (SECTOR if s == "Fe2S2_NO" else []), est=10)
    sq_min = {"N2": {5: 5, 20: 19, 50: 47}, "Fe2S2_NO": {5: 4, 20: 15, 50: 38}, "Fe2S2_loc": {5: 4, 20: 15, 50: 38}}

    def sqdrift(s, n, no_filter=True):
        a = ["--samplers", "sqdrift", "--sqdrift-k", "3", "--sqdrift-randomizations", "500", "--sqdrift-groups", str(n)]
        a += ["--sqdrift-no-filter"] if no_filter else []
        return a + ([] if s == "N2" else bs(s, "sqdrift")) + (SECTOR if s == "Fe2S2_NO" else [])

    for s in SYS:  # A6: SqDRIFT at the published settings, one task per seed
        for n in (5, 20, 50):
            for seed in SEEDS:
                add(f"A6_{s}_N{n}_s{seed}", "A6", s, sqdrift(s, n), seeds=[seed], est=sq_min[s][n] + 2)
    for n in (5, 20, 50):  # A6: N2 at the published total of 768 000 samples (plan: one N; N = 5 and 50 extra)
        add(f"A6_N2_N{n}_768k", "A6", "N2", sqdrift("N2", n), seeds=[0], est=sq_min["N2"][n] + 5, extra=n != 20,
            shots=SHOTS_768K)
    for s in SYS:  # A6 extra: N = 20 with our redraw filter
        for seed in SEEDS:
            add(f"A6f_{s}_N20_s{seed}", "A6", s, sqdrift(s, 20, no_filter=False), seeds=[seed], est=sq_min[s][20] + 2,
                extra=True)
    return out


def dry(full):
    seen, out = set(), []
    for t in full:
        last = t["name"].split("_")[-1]
        key = t["name"].rsplit("_", 1)[0] if last[0] == "s" and last[1:].isdigit() else t["name"]  # drop the seed
        if key in seen:
            continue
        seen.add(key)
        args = list(t["args"])
        if "--sqdrift-randomizations" in args:
            args[args.index("--sqdrift-randomizations") + 1] = "5"
        out.append({**t, "name": key, "seeds": [0], "args": args, "est_min": 1.0,
                    "shots": "1000,768000" if t["shots"] == SHOTS_768K else "1000"})
    return out


if __name__ == "__main__":
    full = tasks()
    json.dump(full if sys.argv[1] == "full" else dry(full), sys.stdout, indent=1)
