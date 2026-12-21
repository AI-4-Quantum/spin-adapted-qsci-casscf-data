# Study B: SQD-CSF in the CASSCF loop (ai4q, 2026-11-06)

Error = final energy minus the exact reference, in mEh (state averaging: the average; per root in the second table). CSFs = final subspace, share of the full singlet space of the input's symmetry.

## Per setting (median [min, max] over the seeds)

| setting | loops | converged | error mEh | iterations | CSFs | share | s per call | wall min |
|---|---|---|---|---|---|---|---|---|
| B4_N2_sqdrift_given | 3 | 3 | 0.512 [0.200, 0.544] | 48 [48, 72] | 2087 [2031, 2175] | 79 [77, 82] % | 605 [599, 608] | 497 [494, 728] |
| B7_N2_gugaexact_fresh_given | 3 | 0 | 39.542 [39.101, 39.609] | 200 [200, 200] | 40 [40, 55] | 2 [2, 2] % | 2 [2, 2] | 7 [7, 7] |
| B7_N2_gugaexact_given | 3 | 3 | 3.705 [2.830, 3.731] | 60 [47, 65] | 306 [299, 350] | 12 [11, 13] % | 2 [2, 2] | 2 [2, 3] |

## State averaging: error per root (mEh)

| loop | average | roots |
|---|---|---|

## Per loop

| loop | rc | converged | energy | error mEh | iterations | configurations | CSFs | s per call | wall min | peak MB |
|---|---|---|---|---|---|---|---|---|---|---|
| B4_N2_sqdrift_given_s0 | 0 | yes | -109.11870666 | 0.544 | 48 | 894 | 2031 | 608.0 | 497 | 412 |
| B4_N2_sqdrift_given_s1 | 0 | yes | -109.11905091 | 0.200 | 72 | 988 | 2175 | 598.6 | 728 | 411 |
| B4_N2_sqdrift_given_s2 | 0 | yes | -109.11873944 | 0.512 | 48 | 919 | 2087 | 604.8 | 494 | 412 |
| B7_N2_gugaexact_fresh_given_s0 | 0 | NO | -109.08015016 | 39.101 | 200 | 23 | 40 | 2.1 | 7 | 412 |
| B7_N2_gugaexact_fresh_given_s1 | 0 | NO | -109.07964230 | 39.609 | 200 | 26 | 55 | 2.1 | 7 | 412 |
| B7_N2_gugaexact_fresh_given_s2 | 0 | NO | -109.07970877 | 39.542 | 200 | 24 | 40 | 2.1 | 7 | 413 |
| B7_N2_gugaexact_given_s0 | 0 | yes | -109.11551988 | 3.731 | 60 | 135 | 299 | 2.2 | 2 | 412 |
| B7_N2_gugaexact_given_s1 | 0 | yes | -109.11642125 | 2.830 | 65 | 156 | 350 | 2.2 | 3 | 412 |
| B7_N2_gugaexact_given_s2 | 0 | yes | -109.11554648 | 3.705 | 47 | 134 | 306 | 2.2 | 2 | 411 |
