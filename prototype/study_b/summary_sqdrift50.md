# Study B: SQD-CSF in the CASSCF loop (ai4q, 2026-11-06)

Error = final energy minus the exact reference, in mEh (state averaging: the average; per root in the second table). CSFs = final subspace, share of the full singlet space of the input's symmetry.

## Per setting (median [min, max] over the seeds)

| setting | loops | converged | error mEh | iterations | CSFs | share | s per call | wall min |
|---|---|---|---|---|---|---|---|---|
| B4_Fe2S2keep_sqdrift_bs | 3 | 3 | 0.079 [0.032, 0.083] | 75 [63, 164] | 4909 [4527, 6195] | 25 [23, 32] % | 815 [744, 870] | 1111 [800, 2256] |
| B4_N2_sqdrift_natorb | 3 | 3 | 0.247 [0.194, 0.278] | 60 [59, 79] | 2085 [2054, 2141] | 79 [78, 81] % | 721 [710, 734] | 734 [710, 979] |
| B5_Fe2S2c2h_sqdrift_bsloc | 3 | 3 | 0.025 [0.025, 0.025] | 17 [16, 18] | 2188 [2107, 2503] | 44 [43, 51] % | 1369 [1352, 1478] | 420 [411, 429] |
| B6_Fe2S2keep_sqdrift_bs_noprune_f1e-5 | 3 | 3 | 0.226 [0.200, 0.257] | 33 [27, 37] | 3151 [2971, 3196] | 16 [15, 16] % | 740 [641, 963] | 424 [412, 455] |
| B6_Fe2S2keep_sqdrift_bs_noprune_f2e-6 | 3 | 3 | 0.113 [0.109, 0.147] | 69 [37, 84] | 3990 [3686, 4156] | 21 [19, 21] % | 542 [459, 901] | 640 [576, 658] |
| B6_Fe2S2keep_sqdrift_bs_p3_f1e-5 | 3 | 3 | 0.300 [0.262, 0.320] | 23 [23, 24] | 2117 [2007, 2165] | 11 [10, 11] % | 976 [942, 993] | 401 [381, 411] |
| B6_Fe2S2keep_sqdrift_bs_p3_f2e-6 | 3 | 3 | 0.148 [0.127, 0.169] | 67 [56, 72] | 2376 [2374, 2486] | 12 [12, 13] % | 780 [718, 817] | 934 [689, 957] |

## State averaging: error per root (mEh)

| loop | average | roots |
|---|---|---|

## Per loop

| loop | rc | converged | energy | error mEh | iterations | configurations | CSFs | s per call | wall min | peak MB |
|---|---|---|---|---|---|---|---|---|---|---|
| B4_Fe2S2keep_sqdrift_bs_s0 | 0 | yes | -5092.73436526 | 0.083 | 63 | 851 | 4527 | 743.6 | 800 | 1183 |
| B4_Fe2S2keep_sqdrift_bs_s1 | 0 | yes | -5092.73436985 | 0.079 | 75 | 948 | 4909 | 870.5 | 1111 | 1183 |
| B4_Fe2S2keep_sqdrift_bs_s2 | 0 | yes | -5092.73441643 | 0.032 | 164 | 1307 | 6195 | 815.0 | 2256 | 1183 |
| B4_N2_sqdrift_natorb_s0 | 0 | yes | -109.11905673 | 0.194 | 59 | 927 | 2085 | 710.3 | 710 | 411 |
| B4_N2_sqdrift_natorb_s1 | 0 | yes | -109.11897305 | 0.278 | 79 | 967 | 2141 | 734.1 | 979 | 412 |
| B4_N2_sqdrift_natorb_s2 | 0 | yes | -109.11900449 | 0.247 | 60 | 921 | 2054 | 721.4 | 734 | 412 |
| B5_Fe2S2c2h_sqdrift_bsloc_s0 | 0 | yes | -5092.73442337 | 0.025 | 16 | 1450 | 2188 | 1478.5 | 420 | 457 |
| B5_Fe2S2c2h_sqdrift_bsloc_s1 | 0 | yes | -5092.73442352 | 0.025 | 17 | 1727 | 2503 | 1368.7 | 411 | 458 |
| B5_Fe2S2c2h_sqdrift_bsloc_s2 | 0 | yes | -5092.73442329 | 0.025 | 18 | 1416 | 2107 | 1352.4 | 429 | 456 |
| B6_Fe2S2keep_sqdrift_bs_noprune_f1e-5_s0 | 0 | yes | -5092.73422194 | 0.226 | 33 | 514 | 3151 | 739.8 | 424 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_noprune_f1e-5_s1 | 0 | yes | -5092.73424786 | 0.200 | 27 | 522 | 3196 | 963.0 | 455 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_noprune_f1e-5_s2 | 0 | yes | -5092.73419175 | 0.257 | 37 | 456 | 2971 | 640.9 | 412 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_noprune_f2e-6_s0 | 0 | yes | -5092.73433531 | 0.113 | 69 | 710 | 3990 | 541.7 | 640 | 1183 |
| B6_Fe2S2keep_sqdrift_bs_noprune_f2e-6_s1 | 0 | yes | -5092.73430087 | 0.147 | 37 | 640 | 3686 | 900.7 | 576 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_noprune_f2e-6_s2 | 0 | yes | -5092.73433980 | 0.109 | 84 | 728 | 4156 | 458.7 | 658 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_p3_f1e-5_s0 | 0 | yes | -5092.73418599 | 0.262 | 23 | 272 | 2117 | 993.1 | 401 | 1185 |
| B6_Fe2S2keep_sqdrift_bs_p3_f1e-5_s1 | 0 | yes | -5092.73412823 | 0.320 | 24 | 265 | 2007 | 976.2 | 411 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_p3_f1e-5_s2 | 0 | yes | -5092.73414802 | 0.300 | 23 | 284 | 2165 | 941.6 | 381 | 1184 |
| B6_Fe2S2keep_sqdrift_bs_p3_f2e-6_s0 | 0 | yes | -5092.73432099 | 0.127 | 72 | 344 | 2486 | 779.9 | 957 | 1183 |
| B6_Fe2S2keep_sqdrift_bs_p3_f2e-6_s1 | 0 | yes | -5092.73430030 | 0.148 | 67 | 325 | 2376 | 817.1 | 934 | 1183 |
| B6_Fe2S2keep_sqdrift_bs_p3_f2e-6_s2 | 0 | yes | -5092.73427937 | 0.169 | 56 | 327 | 2374 | 718.0 | 689 | 1184 |
