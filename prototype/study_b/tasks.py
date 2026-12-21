"""Study B of cluster/STUDY_PLAN.md on ai4q: SQD-CSF in the CASSCF loop (socket transport, run_case.sh), one task per
loop, one core per loop. Runner: prototype/study_a/run_tasks.py (tasks with "cmd").

Usage: python tasks.py full > tasks_full.json
       python tasks.py dry DIR > tasks_dry.json   (every loop with 3 RASSCF iterations; inputs written to DIR/inputs/)
       python tasks.py rerun > tasks_rerun.json   (reruns of 2026-11-18, see rerun(); "rerun dry DIR" as dry)
       python tasks.py sqdrift50 > tasks_sqdrift50.json   (SqDRIFT loops with N = 50, k = 1..3, diagonal kept; "sqdrift50 dry DIR")
       python tasks.py ladder > tasks_ladder.json   (Fe2S2 localized loops with the spin ladder, see ladder(); "ladder dry DIR")

Reading of the plan (proposed to Werner 2026-11-06; the open points are marked "choice"):
  B1  N2 CAS(10,10) D2h: SKQD K = 10, 1000 shots, accumulated, --natural-orbitals, seeds 0-2; seed 0 once without.
  B2  Fe2S2 CAS(10,10) KEEPactive (Fe2S2.SortOrb): SKQD K = 10 from the broken-symmetry determinant, 1000 and 3000
      shots, seeds 0-2 (the determinant is the one of the local KEEPactive SqDRIFT loops, 0.014 mEh).
  B3  N2 SA-2 (D2h, CIRoot 2 2 1) and N2 C1 SA-4 (CIRoot 4 4 1, NOQUne, as prototype/sa/c1), as B1, seeds 0-2;
      C1 SA-4 also with seven SKQD references (MR7 below; 3 more loops, run separately in full_b3mr/).
  B4  Fe2S2 KEEPactive: exact-state sampler (guga-exact) and SqDRIFT from the broken-symmetry determinant at the
      sampler's default (choice: the earlier setting k = 1, 20 circuits x 10 terms, as the local loops; the published
      setting would cost ~15 min of sampling per iteration), seeds 0-2.
  B5  Fe2S2 C2h from the UHF natural orbitals (prototype/c2h_route2/step3_c2h_ext.inp; choice: route 2, not the
      converged fe_full_guga.RasOrb), --natural-orbitals, freeze 2e-6 after 3, SKQD and SqDRIFT `bs-localized`, seeds 0-2.
  B6  Fe2S2 KEEPactive SqDRIFT from the broken-symmetry determinant, 1000 shots: {no pruning, prune 1e-6 patience 3} x
      freeze_tol {1e-5, 2e-6} (after 3) x seeds 0-2 = 12 (choice: the plan's count says 9).
SKQD in the loop uses the sampler default: second-order Trotter, one step per dt (what a device runs).
"""

import json
import re
import shutil
import sys
from pathlib import Path

R = Path(__file__).resolve().parents[2]
KIT = R / "cluster/agent_kit"
RUN_CASE = str(KIT / "scripts/run_case.sh")
INP = {"n2": KIT / "inputs/n2_cas10_10.inp", "n2c1": R / "prototype/sa/c1/n2_c1_cas10_10.inp",
       "fe_keep": KIT / "inputs/fe2s2_cas10_10.inp", "fe_c2h": R / "prototype/c2h_route2/step3_c2h_ext.inp",
       "fe_c2h_rohf": R / "prototype/c2h_rohf/step3_c2h_ext.inp"}  # C2h from high-spin ROHF orbitals (tasks_c2h_rohf.json, 2026-12-16)
BS = "11111000000000011111"
SA2, SA4 = r"CIRoot\n 2 2 1", r"CIRoot\n 4 4 1\nNOQUne"
SEEDS = (0, 1, 2)
# C1 SA-4 with several SKQD references (decision 2026-11-06, option b): the RHF determinant and the six single beta
# excitations from active orbitals 3-5 into 6-7. They cover the hidden-symmetry sectors of all four target states
# (leading configurations in the native SA-4 log: closed shell; sigma -> pi* into 6 or 7 for the pair; pi -> pi* for
# root 4) without relying on the order of orbitals 3-5. Test (3 iterations, seed 0): roots -109.0716 / -108.7549 /
# -108.7530 / -108.7523 against exact -109.1079 / -108.7827 (x2) / -108.7748; with RHF alone -108.56 / -108.47 / -108.42.
MR7 = ",".join("1111100000" + b for b in ("1111100000", "1101110000", "1101101000", "1110110000", "1110101000",
                                          "1111010000", "1111001000"))


def task(name, set_, inp, opts, est, extra=None, accumulate=True):
    t = dict(name=name, set=set_, input=inp, est_min=est,
             cmd=[RUN_CASE, str(INP[inp]), "socket", "--solver", "sqd-csf", *(["--accumulate"] if accumulate else []),
                  *opts])
    if extra:
        t["env"] = {"OMQ_RASSCF_EXTRA": extra}
    return t


def tasks():
    out = []

    def add(*args, **kwargs):
        out.append(task(*args, **kwargs))

    skqd = ["--sampler", "skqd", "--skqd-krylov-dim", "10"]
    for s in SEEDS:
        add(f"B1_N2_skqd_natorb_s{s}", "B1", "n2", skqd + ["--natural-orbitals", "--shots", "1000", "--seed", str(s)], 20)
    add("B1_N2_skqd_given_s0", "B1", "n2", skqd + ["--shots", "1000", "--seed", "0"], 20)
    for shots in (1000, 3000):
        for s in SEEDS:
            add(f"B2_Fe2S2keep_skqd_bs_{shots}_s{s}", "B2", "fe_keep",
                skqd + ["--skqd-reference", BS, "--shots", str(shots), "--seed", str(s)], 120)
    for tag, inp, extra in (("SA2", "n2", SA2), ("C1SA4", "n2c1", SA4)):
        for s in SEEDS:
            add(f"B3_N2{tag}_skqd_natorb_s{s}", "B3", inp,
                skqd + ["--natural-orbitals", "--shots", "1000", "--seed", str(s)], 40, extra)
    for s in SEEDS:  # Werner 2026-11-06: C1 SA-4 also with one start determinant per target state (option b)
        add(f"B3_N2C1SA4mr7_skqd_natorb_s{s}", "B3", "n2c1",
            skqd + ["--skqd-reference", MR7, "--natural-orbitals", "--shots", "1000", "--seed", str(s)], 180, SA4)
    for s in SEEDS:
        add(f"B4_Fe2S2keep_gugaexact_s{s}", "B4", "fe_keep",
            ["--sampler", "guga-exact", "--shots", "1000", "--seed", str(s)], 120)
        add(f"B4_Fe2S2keep_sqdrift_bs_s{s}", "B4", "fe_keep",
            ["--sampler", "sqdrift", "--sqdrift-reference", BS, "--shots", "1000", "--seed", str(s)], 120)
    freeze = ["--natural-orbitals", "--freeze-tol", "2e-6", "--freeze-after", "3", "--shots", "1000"]
    for s in SEEDS:
        add(f"B5_Fe2S2c2h_skqd_bsloc_s{s}", "B5", "fe_c2h",
            skqd + ["--skqd-reference", "bs-localized", *freeze, "--seed", str(s)], 90)
        add(f"B5_Fe2S2c2h_sqdrift_bsloc_s{s}", "B5", "fe_c2h",
            ["--sampler", "sqdrift", "--sqdrift-reference", "bs-localized", *freeze, "--seed", str(s)], 90)
    for prune in ("noprune", "p3"):
        for ftol in ("1e-5", "2e-6"):
            for s in SEEDS:
                p = ["--prune", "1e-6", "--prune-patience", "3"] if prune == "p3" else []
                add(f"B6_Fe2S2keep_sqdrift_bs_{prune}_f{ftol}_s{s}", "B6", "fe_keep",
                    ["--sampler", "sqdrift", "--sqdrift-reference", BS, *p, "--freeze-tol", ftol, "--freeze-after", "3",
                     "--shots", "1000", "--seed", str(s)], 60)
    return out


def dry(full, folder):
    """One task per distinct command (seed 0), each input with 3 RASSCF iterations, written with its orbital files."""
    folder = Path(folder).resolve() / "inputs"
    made = {}
    for key, src in INP.items():
        d = folder / key
        d.mkdir(parents=True, exist_ok=True)
        text = re.sub(r"(ITERation\s*=?\s*\n?\s*)200 100", r"\g<1>3 100", src.read_text())
        assert "3 100" in text, key
        (d / src.name).write_text(text)
        for f in list(src.parent.glob("*.xyz")) + list(src.parent.glob("*Orb")):
            shutil.copy(f, d / f.name)
        made[str(src)] = str(d / src.name)
    seen, out = set(), []
    for t in full:
        key = re.sub(r"_s\d+$", "", t["name"])
        if key in seen:
            continue
        seen.add(key)
        cmd = [made.get(c, c) for c in t["cmd"]]
        cmd = [("0" if i > 0 and cmd[i - 1] == "--seed" else c) for i, c in enumerate(cmd)]
        out.append({**t, "name": key, "cmd": cmd, "est_min": 5.0})
    return out


def rerun():
    """Reruns of 2026-11-18 (Werner's go): results the paper draft quoted from single local test runs, now with the
    study B setup and three seeds, plus the two missing seeds of B1_N2_skqd_given (one seed in tasks()).
      B7  N2, exact ground-state samples (guga-exact), natural-orbital working basis, 1000 shots: fresh samples in
          every call (no --accumulate) against accumulated configurations (local test of 2026-10-08, notes §3c:
          fresh 300/1000/3000 shots +65/+33/+17 mEh, no convergence in 200 iterations; accumulated +2.8 mEh, 66).
      B5  C2h SKQD as B5_Fe2S2c2h_skqd_bsloc, (i) in the orbitals OpenMolcas passes (no --natural-orbitals; local test
          of 2026-10-18: 131 iterations, 1.30 mEh, 3 157 CSFs, without freeze) and (ii) with --no-freeze-basis (the
          working basis keeps following the natural orbitals after the subspace is frozen; local test: 59 instead of
          37 iterations).
    """
    skqd = ["--sampler", "skqd", "--skqd-krylov-dim", "10"]
    freeze = ["--freeze-tol", "2e-6", "--freeze-after", "3", "--shots", "1000"]
    out = [task(f"B1_N2_skqd_given_s{s}", "B1", "n2", skqd + ["--shots", "1000", "--seed", str(s)], 20) for s in (1, 2)]
    for s in SEEDS:
        exact = ["--sampler", "guga-exact", "--natural-orbitals", "--shots", "1000", "--seed", str(s)]
        out.append(task(f"B7_N2_gugaexact_fresh_natorb_s{s}", "B7", "n2", exact, 60, accumulate=False))
        out.append(task(f"B7_N2_gugaexact_natorb_s{s}", "B7", "n2", exact, 30))
        out.append(task(f"B5_Fe2S2c2h_skqd_bsloc_given_s{s}", "B5", "fe_c2h",
                        skqd + ["--skqd-reference", "bs-localized", *freeze, "--seed", str(s)], 90))
        out.append(task(f"B5_Fe2S2c2h_skqd_bsloc_nofreezebasis_s{s}", "B5", "fe_c2h",
                        skqd + ["--skqd-reference", "bs-localized", "--natural-orbitals", "--no-freeze-basis", *freeze,
                                "--seed", str(s)], 60))
    return out


SQ50 = ["--sqdrift-groups", "50", "--sqdrift-k", "3", "--sqdrift-randomizations", "100", "--sqdrift-no-filter",
        "--sqdrift-keep-diagonal"]


def sqdrift50():
    """Reruns of the 18 SqDRIFT loops of Table III (B4, B5, B6) with the diagonal terms kept and plain draws, N = 50,
    k = 1..3, 100 circuits per k (Werner's go 2026-12-02 after pilot D, prototype/study_a_orbitals/collect_pilotD.out;
    about 10 min of sampling per macroiteration on one core in CAS(10,10)). Same names, output in full_sqdrift50/."""
    out = []
    for t in tasks():
        if "_sqdrift_" in t["name"]:
            out.append({**t, "cmd": t["cmd"] + SQ50, "est_min": 10.0 * {"B4": 100, "B5": 30, "B6": 35}[t["set"]]})
    return out


LADDER_POOLS = R / "prototype/study_b/full_ladder/pools"


def ladder():
    """Reruns of the three Fe2S2 settings in localized orbitals without spatial symmetry (B2 SKQD with 1000 shots, B4
    exact-state samples, B4 SqDRIFT in the N = 50 setting of sqdrift50()), seeds 0-2, with the spin ladder S = 1..5 on
    the configurations of every macroiteration (--extra-spins; solver.jsonl "spin_ladder"), the final configuration
    pool (--pool-file, overwritten every macroiteration) and the final orbitals (run_case.sh copies NAME.RasOrb):
    J from the sample-based CASSCF itself (Werner 2026-12-15). The S = 0 path is unchanged (the ladder solves do not
    enter the RDMs), so the runs repeat those of Table S8. Output in full_ladder/."""
    keep = {"B2_Fe2S2keep_skqd_bs_1000", "B4_Fe2S2keep_gugaexact", "B4_Fe2S2keep_sqdrift_bs"}
    out = []
    for t in tasks():
        base = t["name"].rsplit("_s", 1)[0]
        if base not in keep:
            continue
        sq = "_sqdrift_" in base
        cmd = t["cmd"] + (SQ50 if sq else []) + ["--extra-spins", "2,4,6,8,10",
                                                 "--pool-file", str(LADDER_POOLS / f"{t['name']}.npz")]
        out.append({**t, "cmd": cmd, "est_min": 900.0 if sq else 45.0})
    return out


if __name__ == "__main__":
    if sys.argv[1] == "ladder":
        LADDER_POOLS.mkdir(parents=True, exist_ok=True)
        lst = ladder()
        json.dump(dry(lst, sys.argv[3]) if sys.argv[2:3] == ["dry"] else lst, sys.stdout, indent=1)
    elif sys.argv[1] == "sqdrift50":
        lst = sqdrift50()
        json.dump(dry(lst, sys.argv[3]) if sys.argv[2:3] == ["dry"] else lst, sys.stdout, indent=1)
    elif sys.argv[1] == "rerun":
        lst = rerun()
        json.dump(dry(lst, sys.argv[3]) if sys.argv[2:3] == ["dry"] else lst, sys.stdout, indent=1)
    else:
        full = tasks()
        json.dump(full if sys.argv[1] == "full" else dry(full, sys.argv[2]), sys.stdout, indent=1)
