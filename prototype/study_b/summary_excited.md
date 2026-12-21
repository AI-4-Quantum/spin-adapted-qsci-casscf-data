# Study B: SQD-CSF in the CASSCF loop (ai4q, 2026-11-06)

Error = final energy minus the exact reference, in mEh (state averaging: the average; per root in the second table). CSFs = final subspace, share of the full singlet space of the input's symmetry.

## Per setting (median [min, max] over the seeds)

| setting | loops | converged | error mEh | iterations | CSFs | share | s per call | wall min |
|---|---|---|---|---|---|---|---|---|
| B10_Fe2S2keepSA2_skqd_bs | 3 | 3 | 29.761 [29.478, 29.974] | 64 [51, 80] | 656 [651, 780] | 3 [3, 4] % | 19 [19, 19] | 28 [23, 34] |
| B10_Fe2S2keepSA2mr2_skqd_bs | 3 | 3 | 15.570 [14.631, 15.595] | 88 [54, 118] | 878 [780, 920] | 5 [4, 5] % | 24 [24, 24] | 44 [28, 58] |
| B10_N2SA2_sqdrift_natorb | 1 | 1 | 1.464 | 26 | 1690 | 64 % | 732 | 329 |
| B10_N2SA2mr2_skqd_natorb | 3 | 3 | 1.503 [1.294, 1.716] | 74 [54, 77] | 950 [851, 986] | 36 [32, 37] % | 16 [16, 16] | 20 [15, 21] |
| B10_N2SS2mr2_skqd_natorb | 3 | 3 | 0.425 [0.320, 0.637] | 45 [41, 60] | 577 [512, 610] | 22 [19, 23] % | 18 [18, 18] | 14 [13, 18] |
| B8_N2SS2_exact | 1 | 1 | 0.000 | 14 | 2640 | 100 % | 1 | 0 |
| B8_N2SS2_skqd_natorb | 3 | 3 | 2.076 [0.363, 2.295] | 61 [39, 116] | 504 [414, 630] | 19 [16, 24] % | 19 [18, 21] | 20 [14, 36] |

## State averaging: error per root (mEh)

| loop | average | roots |
|---|---|---|
| B10_Fe2S2keepSA2_skqd_bs_s0 | 29.97 | 6.45 / 53.50 |
| B10_Fe2S2keepSA2_skqd_bs_s1 | 29.48 | 7.03 / 51.93 |
| B10_Fe2S2keepSA2_skqd_bs_s2 | 29.76 | 6.91 / 52.61 |
| B10_Fe2S2keepSA2mr2_skqd_bs_s0 | 15.57 | 2.59 / 28.55 |
| B10_Fe2S2keepSA2mr2_skqd_bs_s1 | 14.63 | 2.58 / 26.69 |
| B10_Fe2S2keepSA2mr2_skqd_bs_s2 | 15.60 | 2.84 / 28.35 |
| B10_N2SA2_sqdrift_natorb_s1 | 1.46 | 1.01 / 1.92 |
| B10_N2SA2mr2_skqd_natorb_s0 | 1.50 | 0.81 / 2.19 |
| B10_N2SA2mr2_skqd_natorb_s1 | 1.72 | 1.13 / 2.30 |
| B10_N2SA2mr2_skqd_natorb_s2 | 1.29 | 0.73 / 1.86 |

## Per loop

| loop | rc | converged | energy | error mEh | iterations | configurations | CSFs | s per call | wall min | peak MB |
|---|---|---|---|---|---|---|---|---|---|---|
| B10_Fe2S2keepSA2_skqd_bs_s0 | 0 | yes | -5092.72229773 | 29.974 | 64 | 50 | 656 | 19.0 | 28 | 1184 |
| B10_Fe2S2keepSA2_skqd_bs_s1 | 0 | yes | -5092.72172154 | 29.478 | 80 | 64 | 780 | 19.2 | 34 | 1183 |
| B10_Fe2S2keepSA2_skqd_bs_s2 | 0 | yes | -5092.72183752 | 29.761 | 51 | 49 | 651 | 19.0 | 23 | 1184 |
| B10_Fe2S2keepSA2mr2_skqd_bs_s0 | 0 | yes | -5092.72615195 | 15.570 | 88 | 119 | 920 | 24.1 | 44 | 1188 |
| B10_Fe2S2keepSA2mr2_skqd_bs_s1 | 0 | yes | -5092.72617147 | 14.631 | 118 | 110 | 878 | 24.0 | 58 | 1188 |
| B10_Fe2S2keepSA2mr2_skqd_bs_s2 | 0 | yes | -5092.72591002 | 15.595 | 54 | 93 | 780 | 24.0 | 28 | 1188 |
| B10_N2SA2_sqdrift_natorb_s1 | 0 | yes | -109.10597876 | 1.464 | 26 | 705 | 1690 | 731.9 | 329 | 412 |
| B10_N2SA2mr2_skqd_natorb_s0 | 0 | yes | -109.10617458 | 1.503 | 77 | 370 | 950 | 16.0 | 21 | 411 |
| B10_N2SA2mr2_skqd_natorb_s1 | 0 | yes | -109.10585602 | 1.716 | 54 | 324 | 851 | 16.3 | 15 | 412 |
| B10_N2SA2mr2_skqd_natorb_s2 | 0 | yes | -109.10626191 | 1.294 | 74 | 381 | 986 | 15.9 | 20 | 412 |
| B10_N2SS2mr2_skqd_natorb_s0 | 0 | yes | -108.57690760 | 0.320 | 60 | 252 | 610 | 17.7 | 18 | 412 |
| B10_N2SS2mr2_skqd_natorb_s1 | 0 | yes | -108.57680212 | 0.425 | 45 | 219 | 512 | 18.1 | 14 | 411 |
| B10_N2SS2mr2_skqd_natorb_s2 | 0 | yes | -108.57659017 | 0.637 | 41 | 232 | 577 | 18.2 | 13 | 412 |
| B8_N2SS2_exact | 0 | yes | -108.57722746 | 0.000 | 14 | -1 | 2640 | 1.1 | 0 | 412 |
| B8_N2SS2_skqd_natorb_s0 | 0 | yes | -108.57515157 | 2.076 | 39 | 209 | 504 | 21.2 | 14 | 411 |
| B8_N2SS2_skqd_natorb_s1 | 0 | yes | -108.57493214 | 2.295 | 61 | 203 | 414 | 19.2 | 20 | 412 |
| B8_N2SS2_skqd_natorb_s2 | 0 | yes | -108.57686428 | 0.363 | 116 | 280 | 630 | 18.1 | 36 | 411 |
