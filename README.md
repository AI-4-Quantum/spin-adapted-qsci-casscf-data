# Data for "Spin-adapted quantum-selected configuration interaction in complete active space self-consistent field calculations"

H. Brunander, E. Ricci and W. Dobrautz, submitted (2026). Archived on Zenodo (the DOI is listed with the GitHub release).

This repository contains the inputs, the processed results and the scripts behind the figures and tables of the
main text, and two tables of the supplementary material (SM) that use the same calculations. Every data figure and
both tables can be regenerated from the files here (see [Regenerating the figures](#regenerating-the-figures)).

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
| `prototype/study_c/` | larger active spaces: N₂ CAS(10e,18o) and CAS(10e,20o), Fe₂S₂ CAS(22e,16o) in canonical and split-localized ROHF orbitals; FCIDUMPs, reference energies, scan scripts and results | Sec. III A |
| `prototype/qpu/sqdrift_hw/` | SqDRIFT circuits on `ibm_chicago`: construction, submission, analysis, job records and analysed results | Sec. III B |
| `prototype/study_b/` | CASSCF task lists, results (energies and subspace sizes per macroiteration, solver summaries) and summaries | Sec. III C |

## Figures and tables

| item | script | data |
|---|---|---|
| Fig. 3, subspace dimension and error in the larger active spaces | `prototype/study_c/drafts/plot_fig78_rohf.py` (`fig7_rohf`) | `prototype/study_c/scans/` |
| Fig. 4, error against the number of shots for all sample sources | same script (`fig_samplers_col`) | `prototype/study_c/scans/` |
| Fig. 5, SqDRIFT samples from `ibm_chicago` | `prototype/qpu/sqdrift_hw/hw_plot_ref22.py` | `prototype/qpu/sqdrift_hw/hw/`, `prototype/qpu/runs/*/snapshot.json`, `prototype/study_a_orbitals/runs/results/`, `prototype/study_c/scans/` |
| Fig. 6, removal of drawn SqDRIFT terms | `prototype/qpu/sqdrift_hw/plot_gate_removal.py` | computed in the script |
| Fig. 7, CASSCF convergence | `prototype/study_b/drafts/plot_loops_figs.py` | `prototype/study_b/full*/results/` |
| Fig. 8, spin ladder of Fe₂S₂ | `prototype/study_a_orbitals/drafts/plot_ladder_figs.py` | `prototype/study_a_orbitals/runs*/results/`, `prototype/study_a/*/results/`, `prototype/study_c/scans/` |
| Table S5, final CASSCF energies and subspaces | `prototype/study_b/table_study_b.py` | `prototype/study_b/summary_*.md` (from `summarize.py`) |
| Table S13, exchange couplings | `prototype/study_a_orbitals/drafts/table_ladder_new.py` | as Fig. 8 |
| CAS(10e,10o) subspace comparison (SM, Figs. S8 and S9; numbers in the introduction) | `prototype/study_a_orbitals/drafts/plot_fig3_new.py` | `prototype/study_a_orbitals/runs*/results/` |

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
  The options of every run are also listed in Tables S7 and S8 of the SM.

The task lists and records contain the absolute paths of the machine on which the calculations ran. Relative to the
root of this repository, the paths after `src/openmolcas-qiskit-interface/` are the same.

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
```

The figures are written next to the scripts (Fig. 5 and Fig. 6 into `notes/figures/`).

## Licence

CC BY 4.0 (see `LICENSE`).
