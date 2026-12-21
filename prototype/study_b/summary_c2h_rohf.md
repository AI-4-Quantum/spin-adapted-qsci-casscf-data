# Study B: SQD-CSF in the CASSCF loop (ai4q, 2026-11-06)

Error = final energy minus the exact reference, in mEh (state averaging: the average; per root in the second table). CSFs = final subspace, share of the full singlet space of the input's symmetry.

## Per setting (median [min, max] over the seeds)

| setting | loops | converged | error mEh | iterations | CSFs | share | s per call | wall min |
|---|---|---|---|---|---|---|---|---|
| B5_Fe2S2c2h_skqd_bsloc_given | 3 | 3 | 4.078 [4.075, 4.765] | 110 [99, 112] | 2380 [2372, 2412] | 48 [48, 49] % | 40 [39, 40] | 77 [68, 78] |
| B5_Fe2S2c2h_skqd_bsloc_nofreezebasis | 3 | 2 | 0.039 [0.038, 0.046] | 100 [82, 200] | 779 [745, 813] | 16 [15, 16] % | 17 [15, 20] | 36 [27, 55] |
| B5_Fe2S2c2h_skqd_bsloc | 3 | 3 | 0.051 [0.050, 0.082] | 43 [36, 64] | 779 [745, 813] | 16 [15, 16] % | 40 [37, 42] | 32 [25, 49] |
| B5_Fe2S2c2h_sqdrift_bsloc | 3 | 3 | 0.024 [0.024, 0.025] | 16 [16, 18] | 2409 [2120, 2487] | 49 [43, 50] % | 1465 [1446, 1557] | 443 [417, 461] |

## State averaging: error per root (mEh)

| loop | average | roots |
|---|---|---|

## Per loop

| loop | rc | converged | energy | error mEh | iterations | configurations | CSFs | s per call | wall min | peak MB |
|---|---|---|---|---|---|---|---|---|---|---|
| B5_Fe2S2c2h_skqd_bsloc_given_s0 | 0 | yes | -5092.73037316 | 4.075 | 99 | 1728 | 2372 | 39.0 | 68 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_given_s1 | 0 | yes | -5092.73037011 | 4.078 | 110 | 1752 | 2412 | 39.6 | 77 | 458 |
| B5_Fe2S2c2h_skqd_bsloc_given_s2 | 0 | yes | -5092.72968291 | 4.765 | 112 | 1740 | 2380 | 39.7 | 78 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_nofreezebasis_s0 | 0 | yes | -5092.73441071 | 0.038 | 82 | 531 | 813 | 17.3 | 27 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_nofreezebasis_s1 | 0 | NO | -5092.73440224 | 0.046 | 200 | 449 | 779 | 15.1 | 55 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_nofreezebasis_s2 | 0 | yes | -5092.73440951 | 0.039 | 100 | 463 | 745 | 19.6 | 36 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_s0 | 0 | yes | -5092.73439780 | 0.051 | 36 | 531 | 813 | 37.0 | 25 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_s1 | 0 | yes | -5092.73436635 | 0.082 | 64 | 449 | 779 | 42.3 | 49 | 457 |
| B5_Fe2S2c2h_skqd_bsloc_s2 | 0 | yes | -5092.73439854 | 0.050 | 43 | 463 | 745 | 40.5 | 32 | 457 |
| B5_Fe2S2c2h_sqdrift_bsloc_s0 | 0 | yes | -5092.73442478 | 0.024 | 18 | 1448 | 2120 | 1446.3 | 461 | 457 |
| B5_Fe2S2c2h_sqdrift_bsloc_s1 | 0 | yes | -5092.73442309 | 0.025 | 16 | 1624 | 2409 | 1556.8 | 443 | 457 |
| B5_Fe2S2c2h_sqdrift_bsloc_s2 | 0 | yes | -5092.73442439 | 0.024 | 16 | 1802 | 2487 | 1464.7 | 417 | 458 |
