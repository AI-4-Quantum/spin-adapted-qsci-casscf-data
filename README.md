# Data for "Orbital-optimized SU(2) spin-adapted quantum-selected configuration interaction for transition-metal clusters"

H. Brunander, E. Ricci and W. Dobrautz, submitted (2026). Data version 1.1.3; all versions: doi:10.5281/zenodo.25480907.

This repository contains the inputs, the processed results and the scripts behind the data figures of the main text
and behind the tables and figures of the supplementary material (SM) listed in [Figures and tables](#figures-and-tables).
All of them can be regenerated from the files here (see [Regenerating the figures](#regenerating-the-figures)).

Not included, because they can be regenerated from the inputs or are too large: the measured and simulated samples,
the quantum circuits, the Krylov and exact state vectors, and the scratch files of OpenMolcas.

## Software

| program | version | use |
|---|---|---|
| OpenMolcas with the socket connection | [AI-4-Quantum/openmolcas-socket-solver](https://github.com/AI-4-Quantum/openmolcas-socket-solver), socket-solver-v1.0.0, doi:10.5281/zenodo.25467506 | ROHF/RHF orbitals, FCIDUMPs, CASSCF |
| `omq` | [AI-4-Quantum/omq](https://github.com/AI-4-Quantum/omq), v0.1.0, doi:10.5281/zenodo.25467500 | samplers, QSCI solvers, solver server |
| guga-subspace-solver | [AI-4-Quantum/guga-subspace-solver](https://github.com/AI-4-Quantum/guga-subspace-solver), v1.0.0, doi:10.5281/zenodo.25467502 | diagonalization of the CSF subspaces |
| Python packages | `environment/requirements.txt` (Python 3.12; Qiskit 2.5.2, qiskit-addon-sqd 0.13.1, PySCF 2.14.0, ffsim 0.0.84) | |

The CSF subspaces were diagonalized with the NECI-based version of the GUGA subspace solver (NECI commit
`be182404a`), from which guga-subspace-solver was extracted. On the inputs of the paper (N2 and Fe2S2 CAS(10e,10o)
with SKQD samples, Fe2S2 CAS(22e,16o) with SqDRIFT samples, 95 subspaces, the largest with 29 700 CSFs), guga-subspace-solver
1.0.0 gives the same energies to the last digit and RDMs that differ by at most 1e-16.

## Layout

The folders keep the layout of the project repository in which the calculations were run, so that the scripts run
unchanged. The table below maps them to the paper.

| folder | contents | paper |
|---|---|---|
| `cluster/agent_kit/inputs/` | OpenMolcas inputs of the CAS(10e,10o) CASSCF calculations (N₂, Fe₂S₂), Fe₂S₂ geometry and start orbitals | Sec. III C |
| `cluster/agent_kit/scripts/` | `run_case.sh`: one CASSCF run with OpenMolcas and an `omq` solver server; `reduce_case.py`: extraction of the iterations | Sec. III C |
| `cluster/agent_kit/studies/` | `scan.py`: sampling and subspace diagonalization of the CAS(10e,10o) CASCI comparisons; FCIDUMPs in the orbitals of conventional CASSCF | Secs. III A, III D |
| `prototype/study_a_orbitals/` | CAS(10e,10o) orbitals and FCIDUMPs (N₂ RHF, Fe₂S₂ ROHF and localized ROHF), task lists and results of the CASCI scans, spin ladder | Secs. III A, III B, III D |
| `prototype/study_a/` | task runner (`run_tasks.py`), plot style, SqDRIFT ladder runs | Sec. III D |
| `prototype/study_c/` | larger active spaces: N₂ CAS(10e,18o), Fe₂S₂ CAS(22e,16o) in canonical and split-localized ROHF orbitals; FCIDUMPs, reference energies, scan scripts and results | Sec. III A |
| `prototype/qpu/sqdrift_hw/` | SqDRIFT circuits on `ibm_chicago`: construction, submission, analysis, job records and analysed results | Sec. III B |
| `prototype/study_b/` | CASSCF task lists, results (energies and subspace sizes per macroiteration, solver summaries) and summaries | Sec. III C |
| `prototype/om2027/` | CASSCF of N₂ with determinant-based QSCI (LUCJ, SKQD and SqDRIFT samples), VQE and VarQITE through the socket connection: inputs, calls, task list of the SqDRIFT runs, RASSCF and server logs | SM Sec. S3 |
| `prototype/solver_bench/` | cost of the GUGA subspace solver v1.0.0: configuration sets, run script, timings and peak memory | SM Table S1 |

## Figures and tables

| item | script | data |
|---|---|---|
| Fig. 2, removal of drawn SqDRIFT terms | `prototype/qpu/sqdrift_hw/plot_gate_removal.py` | computed in the script |
| Fig. 4, subspace dimension and error in the larger active spaces | `prototype/study_c/drafts/plot_fig78_rohf.py` (`fig7_two`) | `prototype/study_c/scans/` |
| Fig. 5, error against the number of shots for all sample sources | same script (`fig_samplers_col`) | `prototype/study_c/scans/` |
| Sec. III A, share of the determinants of the sampled configurations in the α×β product | `prototype/study_c/coupling_share.py` | Krylov states from `prototype/study_c/krylov_c.py`; output in `coupling_share.out` |
| Fig. 6, SqDRIFT samples from `ibm_chicago` | `prototype/qpu/sqdrift_hw/hw_plot_ref22.py` | `prototype/qpu/sqdrift_hw/hw/`, `prototype/qpu/runs/*/snapshot.json`, `prototype/study_a_orbitals/runs/results/`, `prototype/study_c/scans/` |
| Fig. 7, CASSCF convergence | `prototype/study_b/drafts/plot_loops_figs.py` | `prototype/study_b/full*/results/` |
| Fig. 8, spin ladder of Fe₂S₂ | `prototype/study_a_orbitals/drafts/plot_ladder_figs.py` | `prototype/study_a_orbitals/runs*/results/`, `prototype/study_a/*/results/`, `prototype/study_c/scans/` |
| Table S1, cost of the GUGA subspace solver | `prototype/solver_bench/table_cost.py` | `prototype/solver_bench/runs_v1/` (from `run_bench_v1.sh`) |
| Table S2 and Fig. S1, CASSCF of N₂ with determinant-based QSCI, VQE and VarQITE | `prototype/om2027/make_table.py --apl`, `prototype/om2027/plot_convergence.py --apl` | `prototype/om2027/results/`, `prototype/om2027/runs_sqdrift50/results/` |
| Table S9, final CASSCF energies, subspaces and exchange couplings | `prototype/study_b/table_study_b.py` | `prototype/study_b/summary_*.md` (from `summarize.py`), `prototype/study_b/full_ladder/results/` (spin ladders of the final subspaces) |
| Table S13, exchange couplings | `prototype/study_a_orbitals/drafts/table_ladder_new.py` | as Fig. 8 |
| CAS(10e,10o) subspace comparison (SM, Figs. S7 and S8) | `prototype/study_a_orbitals/drafts/plot_fig3_new.py` | `prototype/study_a_orbitals/runs*/results/` |

## How the results were produced

- **CASCI comparisons in the CAS(10e,10o).** `prototype/study_a/run_tasks.py TASKS.json OUTDIR` runs the tasks of a
  task list (`prototype/study_a_orbitals/tasks_*.json`), each a call of `cluster/agent_kit/studies/scan.py` on one
  FCIDUMP with the sampler, shots and seeds given in the task. The records (`results/*.jsonl`) contain the energies
  and dimensions of both subspaces for every seed and number of shots.
- **Larger active spaces.** The FCIDUMPs were written by OpenMolcas (`prototype/study_c/inputs/`,
  `prototype/study_c/fe2s2_22_16_rohf/dump_rohf22.inp`). `reference.py` gives the exact ground state, `krylov_c.py`
  the SKQD Krylov states, `sqdrift_c.py` the SqDRIFT samples, and `scan_c.py` the subspaces. The shell scripts
  `run_round2.sh`, `run_round3.sh`, `run_sqdrift_d50.sh`, `run_rohf22.sh` and `run_resolve.sh` contain the exact calls.
  `fe2s2_22_16_rohf/make_bases.py` builds the canonical and split-localized bases of the CAS(22e,16o).
- **Hardware runs.** `hw_build.py` builds and transpiles the SqDRIFT circuits, `hw_submit.py` submits them with
  qiskit-ibm-runtime (needs an IBM Quantum account), and `hw_analyse.py`, `hw_recover.py` and `hw_noisefree.py`
  analyse the measured samples. `jobs.json` lists the jobs of each run.
- **CASSCF.** `run_tasks.py` with the task lists of `prototype/study_b/` (generated by `prototype/study_b/tasks.py`)
  calls `cluster/agent_kit/scripts/run_case.sh` with an OpenMolcas input and the options of the `omq` solver server.
  The options of every run are also listed in Tables S11 and S12 of the SM.
- **Examples of SM Sec. S3.** `prototype/om2027/run_examples.sh` contains the calls (OpenMolcas input with `SOCKet` and
  one `omq` solver server per solver); the SqDRIFT rows come from the reruns of `tasks_sqdrift50.json`. The scripts read
  the energies and iteration counts from the RASSCF logs and the subspace sizes from the server logs.
- **Solver cost.** `prototype/solver_bench/run_bench_v1.sh` runs the GUGA subspace solver v1.0.0 (built from the tag)
  on the configuration sets in `inputs/` (configurations of exact ground-state samples and of α×β products), one set at
  a time on an otherwise idle machine; `<repo>` in the inputs stands for the root of this repository.

The paths in the task lists and records are relative to the root of this repository. In the copied logs, machine paths
are replaced by `<repo>` and `<tmp>` and the host name by `<host>`.

## Regenerating the figures

With the packages of `environment/requirements.txt`, from the folder of each script:

```bash
cd prototype/study_c/drafts && python plot_fig78_rohf.py
cd prototype/qpu/sqdrift_hw && python hw_plot_ref22.py
cd prototype/qpu/sqdrift_hw && python plot_gate_removal.py
cd prototype/study_b/drafts && python plot_loops_figs.py
cd prototype/study_a_orbitals/drafts && python plot_ladder_figs.py
cd prototype/study_b && python table_study_b.py --draft
cd prototype/study_a_orbitals/drafts && python table_ladder_new.py
cd prototype/om2027 && python make_table.py --apl && python plot_convergence.py --apl
cd prototype/solver_bench && python table_cost.py
```

The figures are written next to the scripts (Figs. 2, 6 and S1 into `notes/figures/`), the tables into
`notes/paper/overleaf/apl/`.

## Licence

CC BY 4.0 (see `LICENSE`).
