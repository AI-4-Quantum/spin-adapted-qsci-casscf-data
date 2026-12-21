"""Summary of the study B loops: per loop and per setting (median [min, max] over the seeds).

Usage: python summarize.py OUTDIR [OUTDIR ...] > summary.md   (e.g. full full_b3mr)

Energies are the final RASSCF root energies of the log (the "::  RASSCF root number" lines); for state averaging the
error is given for the average and for each root. CSFs are the final subspace of the last solver call, as a share of the
full singlet space of the input's symmetry. Wall time and peak memory come from the runner's status.tsv.
"""

import json
import re
import statistics
import sys
from pathlib import Path

# exact references (notes/PROJECT_NOTES.md): native CASSCF, or HUMMR FCI SA-4 / exact SA-2 for state averaging; SS2:
# conventional state-specific CASSCF of the second A_g singlet (full_ss B8_N2SS2_native), Fe2S2 SA-2: full_fe_sa_native
REF = {
    "n2_cas10_10": {1: [-109.11925111], 2: [-109.10698875, -108.57342605], "SS2": [-108.57722746]},
    "n2_c1_cas10_10": {4: [-109.10788236, -108.78273447, -108.78273447, -108.77477508]},
    "fe2s2_cas10_10": {1: [-5092.73444835], 2: [-5092.72874678, -5092.51583446]},
    "step3_c2h_ext": {1: [-5092.73444836]},
}
FULL = {"n2_cas10_10": 2640, "n2_c1_cas10_10": 19404, "fe2s2_cas10_10": 19404, "step3_c2h_ext": 4936}
ROOT = re.compile(r"^::\s+RASSCF root number\s+(\d+) Total energy:\s+(-?\d+\.\d+)", re.M)


def loops(outdir):
    out = Path(outdir)
    status = {}
    for line in (out / "status.tsv").read_text().splitlines():
        name, rc, wall, rss = line.split("\t")
        status[name] = (int(rc), float(wall), int(rss))
    for d in sorted((out / "results").iterdir()):
        if "_socket_" not in d.name or not (d / "summary.txt").exists():  # native references, stopped runs
            continue
        stem, task = d.name.split("_socket_")
        summary = dict(re.findall(r"^(final energy|rasscf iterations|convergence) (.*)$", (d / "summary.txt").read_text(), re.M))
        roots = {int(k): float(v) for k, v in ROOT.findall((d / f"{d.name}.log").read_text())}
        roots = [roots[k] for k in sorted(roots)]
        calls = [json.loads(line) for line in open(d / "solver.jsonl")]
        ss = re.search(r"SS(\d)", task)  # state-specific CASSCF of root n: only that root, against conventional SS CASSCF
        if ss:
            roots = [roots[int(ss.group(1)) - 1]]
        ref = REF[stem]["SS" + ss.group(1) if ss else len(roots)]
        rc, wall, rss = status.get(task, (None, float("nan"), -1))
        yield dict(task=task, set=task.split("_")[0], stem=stem, rc=rc, wall=wall, rss=rss,
                   converged=summary.get("convergence", "").startswith("Convergence"),
                   iterations=int(summary["rasscf iterations"]), roots=roots,
                   err_avg=1e3 * (sum(roots) - sum(ref)) / len(roots),
                   err_roots=[1e3 * (e - r) for e, r in zip(roots, ref)],
                   conf=calls[-1].get("n_configurations", -1), csf=calls[-1].get("n_csfs", FULL[stem]), full=FULL[stem],
                   call_s=statistics.mean(c["seconds"] for c in calls))


def mmm(xs, fmt):
    xs = sorted(xs)
    return fmt.format(statistics.median(xs)) if len(xs) == 1 else \
        f"{fmt.format(statistics.median(xs))} [{fmt.format(xs[0])}, {fmt.format(xs[-1])}]"


def main():
    rows = sorted((r for o in sys.argv[1:] for r in loops(o)), key=lambda r: (r["set"], r["task"]))
    print("# Study B: SQD-CSF in the CASSCF loop (ai4q, 2026-11-06)\n")
    print("Error = final energy minus the exact reference, in mEh (state averaging: the average; per root in the "
          "second table). CSFs = final subspace, share of the full singlet space of the input's symmetry.\n")
    print("## Per setting (median [min, max] over the seeds)\n")
    print("| setting | loops | converged | error mEh | iterations | CSFs | share | s per call | wall min |")
    print("|---|---|---|---|---|---|---|---|---|")
    groups = {}
    for r in rows:
        groups.setdefault(re.sub(r"_s\d+$", "", r["task"]), []).append(r)
    for key, g in groups.items():
        print(f"| {key} | {len(g)} | {sum(r['converged'] for r in g)} | {mmm([r['err_avg'] for r in g], '{:.3f}')} | "
              f"{mmm([r['iterations'] for r in g], '{:.0f}')} | {mmm([r['csf'] for r in g], '{:.0f}')} | "
              f"{mmm([100 * r['csf'] / r['full'] for r in g], '{:.0f}')} % | {mmm([r['call_s'] for r in g], '{:.0f}')} | "
              f"{mmm([r['wall'] / 60 for r in g], '{:.0f}')} |")
    print("\n## State averaging: error per root (mEh)\n")
    print("| loop | average | roots |")
    print("|---|---|---|")
    for r in rows:
        if len(r["roots"]) > 1:
            print(f"| {r['task']} | {r['err_avg']:.2f} | {' / '.join(f'{e:.2f}' for e in r['err_roots'])} |")
    print("\n## Per loop\n")
    print("| loop | rc | converged | energy | error mEh | iterations | configurations | CSFs | s per call | wall min | "
          "peak MB |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['task']} | {r['rc']} | {'yes' if r['converged'] else 'NO'} | {r['roots'][0]:.8f} | "
              f"{r['err_avg']:.3f} | {r['iterations']} | {r['conf']} | {r['csf']} | {r['call_s']:.1f} | "
              f"{r['wall'] / 60:.0f} | {r['rss']} |")


if __name__ == "__main__":
    main()
