"""Remaining fixed-orbital runs (2026-11-29, all in the bases kept for the paper: N2 RHF, Fe2S2 canonical ROHF, localized ROHF):
  nopencas : alpha x beta product without spin penalty for the SqDRIFT draws of the CASSCF-orbital study (N = 20, diagonal terms kept,
             ten seeds, samples redrawn with the same seeds), same arguments as study_a/sqdrift_diag
  n5       : SqDRIFT N = 5 (k = 1..3, 500 circuits, plain draws, diagonal terms kept), ten seeds, protocol of X6_*_N20
  rhfstart : SKQD K = 16 from the closed-shell RHF determinant of the active space, Fe2S2 ROHF bases (dashed line of Fig. 4)
  uhfstart : SKQD K = 16 from the UHF determinant of the default starts (RHF, pairing guess), as study A4 *_uhf_K16
  settings : SKQD K = 4, 8, 32; dt x 0.5 and x 2; one second-order Trotter step per time step (K = 16 and others at the default)
Usage: python tasks_orb5.py all|dry > FILE.json
"""
import json
import sys

import tasks_orb2 as T
from tasks_orb import HERE, SHOTS, SQD, ref

R = HERE.parent / "study_a"
T.F.pop("Fe2S2_rhf3d")
EXTRA = ["--det-list", "--no-product"]
SYS = ("N2_rhf", "Fe2S2_rohf", "Fe2S2_rohf_loc")


def task(name, system, args, seeds, est, cls):
    t = T.task(name, system, args, seeds, est)
    t["set"] = cls
    return t


def nopencas():
    out = []
    for x in json.load(open(R / "tasks_sqdrift_diag.json")) + json.load(open(R / "tasks_sqdrift_diag10.json")):
        a = [v for v in x["args"] if v not in ("--det-list", "--no-product")]
        out.append({**x, "set": "nopencas", "name": x["name"].replace("A6_", "Q_"),
                    "args": a + ["--product-only", "--product-spin-penalty", "off",
                                 "--save-samples", str(HERE / "runs_nopencas/samples" / x["name"].replace("A6_", "Q_"))]})
    return out


def n5():
    a = ["--samplers", "sqdrift"] + [v for v in SQD]
    a[a.index("--sqdrift-groups") + 1] = "5"
    return [task(f"X6_{s}_N5_s{k}", s, a + ref(s, "sqdrift") + EXTRA, [k], 45, "n5") for s in SYS for k in range(10)]


def rhfstart():
    return [task(f"X1_{s}_K16_rhfstart", s, T.SKQD + EXTRA, "all", 20, "rhfstart") for s in SYS[1:]]


def uhfstart():
    return [task(f"X1_{s}_K16_uhfstart", s, T.SKQD + ["--skqd-reference", "uhf"] + EXTRA, "all", 20, "uhfstart") for s in SYS]


def settings():
    out = []
    for s in SYS:
        for tag, args in ([("K%d" % k, ["--samplers", "skqd", "--skqd-krylov-dim", str(k), "--skqd-evolution", "exact"]) for k in (4, 8, 32)]
                          + [("dt%g" % d, T.SKQD + ["--skqd-dt-scale", str(d)]) for d in (0.5, 2)]
                          + [("trotter", ["--samplers", "skqd", "--skqd-krylov-dim", "16", "--skqd-evolution", "trotter", "--skqd-trotter-order", "1"])]):
            out.append(task(f"X7_{s}_{tag}", s, args + ref(s, "skqd") + EXTRA, "all", 40 if tag == "K32" else 20, "settings"))
    return out


if __name__ == "__main__":
    t = nopencas() + n5() + rhfstart() + uhfstart() + settings()
    if sys.argv[1] == "dry":
        seen, out = set(), []
        for x in t:
            key = x["name"].rsplit("_s", 1)[0] if "_s" in x["name"][-4:] else x["name"]
            if key in seen:
                continue
            seen.add(key)
            args = [str(a) for a in x["args"]]
            if "--sqdrift-randomizations" in args:
                args[args.index("--sqdrift-randomizations") + 1] = "5"
            out.append({**x, "name": key, "seeds": [0], "shots": "100,1000", "args": args, "est_min": 1.0})
        t = out
    json.dump(t, sys.stdout, indent=1)
