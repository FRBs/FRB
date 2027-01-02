# Reconciliation of the FRB Hosts sheet and the FRB repo

Written by `website/reconcile_website.py` on 2027-01-01. Do not edit by hand: run the script again.

## Summary

- **Compared:** 147 FRBs that are in both the sheet (172 FRBs) and `public_hosts.csv` (148 hosts), in 18 quantities.
- **Result:** 1699 values agree, 261 differ, 173 are only in the sheet and 95 only in the repo.
- **Of the 261 differences:** 73 need a change of the repo or a check against a paper (priorities 1 and 2), and 73 of these are settled; 23 are sheet-side errors where the repo stands, and 165 need nothing.
- **Of the 173 values that only the sheet has:** 112 are settled, 25 wait for the authors of a paper, and 36 are open.
- **The causes and recommendations were made without opening a paper.** They come from the two data sets, the sheet notes and the repo history. The checks against the papers, and the decisions, are recorded in `reconcile_decisions.csv` and `reconcile_ingest_decisions.csv` (see "Checks and decisions").
- **This script changes nothing** in the repo data or in the sheet.

## Files

| File | Content | Rows |
|---|---|---|
| `reconcile_differences.csv` | One row per difference, sorted by `priority`. Rewritten by every run | 261 |
| `reconcile_ingest.csv` | Values that only one side has. Rewritten by every run | 268 |
| `reconcile_papers.csv` | Papers of the rows that are not settled. Rewritten by every run | 3 |
| `reconcile_report.md` | This report. Rewritten by every run |  |
| `reconcile_ingest_decisions.csv` | Checks and decisions for the values to ingest, filled in by hand. The script only reads it | 381 |
| `reconcile_decisions.csv` | Checks against the papers and decisions, filled in by hand. The script only reads it | 148 |

The script is `website/reconcile_website.py`, with its modules in `website/reconcile_lib/`. Do not type into the three rewritten CSVs: their `status` and the columns after it come from the two decisions files.

## Counts per quantity

| Quantity | Agree | Differ | Sheet only | Repo only |
|---|---|---|---|---|
| host_position | 99 | 48 | 0 | 0 |
| E(B-V) | 104 | 7 | 36 | 0 |
| z | 131 | 10 | 1 | 0 |
| is_zphot | 139 | 2 | 0 | 0 |
| P_host | 131 | 5 | 4 | 2 |
| offset_ang | 108 | 39 | 0 | 0 |
| Reff | 8 | 11 | 24 | 23 |
| Reff_kpc | 13 | 8 | 42 | 21 |
| lines | 146 | 22 | 30 | 23 |
| FRB_position | 131 | 16 | 0 | 0 |
| FRB_ellipse | 116 | 31 | 0 | 0 |
| DM | 135 | 12 | 0 | 0 |
| RM | 72 | 3 | 17 | 1 |
| repeater | 147 | 0 | 0 | 0 |
| logMstar | 99 | 8 | 2 | 11 |
| SFR_SED | 73 | 4 | 12 | 1 |
| SFR_nebular | 16 | 24 | 3 | 13 |
| logZ_gas | 31 | 11 | 2 | 0 |
| **Total** | **1699** | **261** | **173** | **95** |

`lines` is the sum over nine emission lines. A position is one row (the separation), and an ellipse is one row (a, b and PA).

Tolerances: positions 0.1 arcsec; E(B-V) 0.01; z 0.0001; P_host 0.01; DM 0.5 pc/cm^3; RM 0.5 rad/m^2; log M* and log Z_gas 0.05 dex; `Reff` and SFR from the SED 5%; line fluxes and nebular SFR 10%; ellipse 0.015 arcsec (or 1% or the rounding of the coarser number, for large ellipses) and 0.5 deg in PA.

## The differences

### How to read `reconcile_differences.csv`

| `priority` | `fix_where` | Meaning | Rows |
|---|---|---|---|
| 1 | repo | The repo should change (`keep sheet` or `fix repo`) | 0 |
| 2 | open | To check against a paper (`check paper`) | 73 |
| 3 | sheet | The sheet is the side that is off; the repo stands. Information for the sheet maintainers | 23 |
| 4 | none | Nothing to do: rounding, a known convention, a row that follows another, or two valid measurements | 165 |

The script sets the priority from the two data sets alone. `status` says whether a row is settled by now. Because the repo will be the source for the website, only the open rows of priorities 1 and 2 are work. `confidence` says how firm the recommendation is; `reason` gives the evidence.

| Likely cause | keep sheet | fix repo | check paper | keep repo | no action | Total |
|---|---|---|---|---|---|---|
| unknown |  |  | 25 | 45 |  | 70 |
| different paper |  |  | 39 | 16 |  | 55 |
| different measurement |  |  | 7 | 30 |  | 37 |
| follows |  |  |  |  | 30 | 30 |
| precision |  |  |  | 6 | 22 | 28 |
| convention |  |  |  | 22 | 5 | 27 |
| possible typo |  |  | 2 | 12 |  | 14 |
| **Total** | **0** | **0** | **73** | **131** | **57** | **261** |

### Priorities 1 and 2: open rows (0)

None.

### Priorities 1 and 2: settled rows (73)

| Row | Sheet (ref) | Repo | Verdict | Note |
|---|---|---|---|---|
| 20180301A:host_position | 93.226792 4.670250 (Bhandari2022) | 93.226830 4.670477 | keep repo | The repo position reproduces the published offset (10.2 kpc). The sheet has the rounded Pan-STARRS name. PS1 itself (93.226822 4.670380) is 0.35" from the repo and 0.48"… |
| 20181030A:host_position | 158.594181 73.763830 (Ibik2024a) | 158.596267 73.764978 | keep repo | NED is 1.1" from the repo and 4.2" from the sheet; the brightest part of the Legacy Survey r image is 0.7" from the repo. The sheet value is near slit zone c, not the nu… |
| 20200120E:host_position | 148.889470 69.065142 (SGA2020) | 148.888221 69.065295 | keep repo | The repo has the NED position of the nucleus (0.02"). The sheet has the SGA2020 centre, 1.7" away. The offset is 1175", so there is no effect. |
| 20220319D:host_position | 32.170040 71.036010 (Law2024) | 32.170250 71.035875 | keep repo | Both are published by the DSA team. NED (0.04") and PS1 (0.09") agree with the repo, which is from the Sharma2024 table; the sheet is 0.5-0.6" from both. Offset 9.24" (r… |
| 20221022A:host_position | 48.588750 86.865830 (McKinven2025) | 48.591917 86.866278 | neither | Centre measured on the PS1 r and i images with the star masked (+/- 0.5"); it is 0.3" from the ellipse of Fig. 1e and 1.7" from the sheet. The old repo (NED) position is… |
| 20230718A:host_position | 128.161010 -40.451510 (AllWISE) | 128.161417 -40.451297 | keep repo | The sheet value is the H I position of Glowacki2024, not AllWISE as it says. The optical centre is 0.2-0.3" from the repo in the DECaPS2 r and z images (faint galaxy); N… |
| 20220912A:E(B-V) | 0.5311 (Schlafly2011) | 0.203 | keep repo | The source of 0.5311 was not found. |
| 20221027A:E(B-V) | 0.0216 (Schlafly2011) | 0.0325 | keep repo | The source of 0.0216 was not found. |
| 20240310A:E(B-V) | 0.0622 (Schlafly2011) | 0.0093 | keep repo | IRSA gives 0.0622 at Dec +44.44: the sheet value was taken with the wrong sign of Dec. |
| 20180924B:z | 0.3214 (Bannister2019) | 0.3212 | keep repo | Both are published and agree within the error. The repo value is a JXP measurement (old_build_hosts.py), used by Heintz2020, Gordon2023 and Bhandari2022. |
| 20190102C:z | 0.2913 (Bhandari2020a) | 0.29117 | keep repo | The repo value is a fit to [OIII] 5007 in the MagE spectrum (old_build_hosts.py). It rounds to the 0.2912 of the later papers and agrees with the sheet within the error. |
| 20200120E:z | 0.00013 (Koss2022) | 0.0008 | keep repo | M81 is blueshifted; the sheet lost the minus sign of the NED value. 0.0008 gives a luminosity distance of 3.5 Mpc, which the physical offset needs. Bhardwaj2021a and Kir… |
| 20220610A:z | 1.016 (Ryder2023) | 1.017 | keep repo | Changed on 2026-12-23 to the updated redshift of Muller2026 (docs/frb_data_audit_2026-12.md). The two values agree within the error. The addition to public_hosts.csv was… |
| 20231230D:z | 0.506 (Gordon2025) | 0.505 | keep repo | Changed on 2026-12-23 to the value of Muller2026 (docs/frb_data_audit_2026-12.md), the paper that made the measurement. |
| 20240119A:z | 0.376 (Connor2025) | 0.37 | neither | Decided in QP25 and applied. Row added by hand: the two sides agreed on 0.376 before, so it was not a difference. |
| 20240312D:z | 0.0495 (Gordon2025) | 0.04986 | better value in Jahns-Schindler2026 | Table 1 and Section 4.1.4, from MUSE. Replaces 0.0495 by QI64 |
| 20240119A:is_zphot | n (Connor2025) | y | keep repo | QP25, QP26. The sheet lists it as spectroscopic. Row added by hand after prompt 7.7. |
| 20240229A:is_zphot | n (Connor2025) | y | keep repo | QP26. The sheet lists it as spectroscopic. Row added by hand after prompt 7.7. |
| 20210807D:P_host | 1.0 (Shannon2025) | 0.972 | neither | Marnoch2026 adopted (QP14). Row added by hand in prompt 2c: it was not a Priority 1 or 2 difference. |
| 20220105A:P_host | 0.998 (Muller2026) | 0.957 | neither | Marnoch2026 adopted (QP14). Row added by hand in prompt 2c: it was not a Priority 1 or 2 difference. |
| 20231230A:P_host | 0.992 (Marnoch2026) | 0.917597 | keep repo | Sheet error: 0.992 is the Marnoch2026 value of 20231230D. The line fluxes of 20231230A in the sheet are also those of 20231230D (Muller2026 Table 2). Approved in QP13. |
| 20181030A:line_Halpha | 9.076e-14 (Bhardwaj2021b) | 4.26e-14 | agrees, but corrected for the dust of the host too; the sheet error is ten times too small | Table 9: 287.0 +/- 32.2 for Hbeta = 100. In the table with the Milky Way correction only: 4.26e-14 (QI53) |
| 20181030A:line_Hbeta | 3.162e-14 (Bhardwaj2021b) | 1.08e-14 | agrees, but corrected for the dust of the host too | Table 9: 100 for Hbeta = 100. In the table with the Milky Way correction only: 1.08e-14 (QI53) |
| 20181030A:line_NII6583 | 2.549e-14 (Bhardwaj2021b) | 1.2e-14 | agrees, but corrected for the dust of the host too | Table 9: 80.6 +/- 7.0 for Hbeta = 100. In the table with the Milky Way correction only: 1.20e-14 (QI53) |
| 20181030A:line_OII | 1.383e-13 (Bhardwaj2021b) | 3.33e-14 | agrees, but corrected for the dust of the host too; the sheet error is ten times too small | Table 9: 437.0 +/- 4.5 for Hbeta = 100. In the table with the Milky Way correction only: 3.33e-14 (QI53). Sum of the doublet (QI7) |
| 20181030A:line_OIII5007 | 2.448e-14 (Bhardwaj2021b) | 8.69e-15 | agrees, but corrected for the dust of the host too | Table 9: 77.4 +/- 1.0 for Hbeta = 100. In the table with the Milky Way correction only: 8.69e-15 (QI53) |
| 20181030A:line_SII6717 | 1.916e-14 (Bhardwaj2021b) | 9.2e-15 | agrees, but corrected for the dust of the host too | Table 9: 60.6 +/- 3.7 for Hbeta = 100. In the table with the Milky Way correction only: 9.20e-15 (QI53) |
| 20181030A:line_SII6731 | 1.423e-14 (Bhardwaj2021b) | 6.84e-15 | agrees, but corrected for the dust of the host too | Table 9: 45.0 +/- 0.3 for Hbeta = 100. In the table with the Milky Way correction only: 6.84e-15 (QI53) |
| 20201124A:line_Halpha | 7.4e-15 (Bhandari2022) | 5.69e-15 | keep repo | The sheet value is from Piro2021, not Bhandari2022. Piro2021 has no Hbeta or [OIII]. Fong2021 has all the lines from one spectrum, scaled to the photometry. |
| 20201124A:line_NII6583 | 3.9e-15 (Bhandari2022) | 2.53e-15 | keep repo | The sheet value is from Piro2021, not Bhandari2022. Piro2021 has no Hbeta or [OIII]. Fong2021 has all the lines from one spectrum, scaled to the photometry. |
| 20201124A:line_SII6717 | 2.9e-15 (Bhandari2022) | 1.08e-15 | keep repo | The sheet value is from Piro2021, not Bhandari2022. Piro2021 has no Hbeta or [OIII]. Fong2021 has all the lines from one spectrum, scaled to the photometry. |
| 20201124A:line_SII6731 | 2.2e-15 (Bhandari2022) | 8.4e-16 | keep repo | The sheet value is from Piro2021, not Bhandari2022. Piro2021 has no Hbeta or [OIII]. Fong2021 has all the lines from one spectrum, scaled to the photometry. |
| 20220610A:line_OIII5007 | 2e-17 (Muller2026) | 5.3e-17 | differs: wrong in the sheet; an upper limit | Table 2. Error 999. (QI30) |
| 20181220A:FRB_position | 348.7085 48.3457 (Amiri2023) | 348.716666667 48.340277778 | keep repo | Two analyses of the same baseband data, 27.6" apart, about 1 sigma. Bhardwaj2024 is the paper that identifies the host. |
| 20181223C:FRB_position | 180.9319 27.5498 (Amiri2023) | 180.929166667 27.552500000 | keep repo | As for 20181220A. The shift is 13", 0.5 sigma. |
| 20190110C:FRB_position | 249.3278 41.4434 (Amiri2023) | 249.33 41.445 | keep repo | CHIME2023 combines the baseband positions of the bursts; Amiri2023 has a single burst. The shift is 8.3", 0.4 sigma. Ibik2024 has no FRB position. |
| 20191001A:FRB_position | 323.3517500 -54.7482167 (Woodland2023) | 323.351695833 -54.748305556 | keep repo | Bhandari2020b and Day2021 applied the Dec correction (-0.81") in the wrong direction (Woodland2023). Sheet and repo are both corrected and agree within the errors (0.34"… |
| 20210117A:FRB_position | 339.979229 -16.151514 (Bhandari2023) | 339.979195833 -16.151445278 | keep repo | Shannon2025 is the later reduction. The 0.27" is inside the error of Shannon2025 (0.42"). |
| 20210807D:FRB_position | 299.2214167 -0.7623611 (Woodland2023) | 299.221125000 -0.762250000 | keep repo | Shannon2025 replaces the earlier position. The shift, 1.12", is larger than either error. |
| 20210912A:FRB_position | 350.7935000 -30.4055833 (Shannon2025) | 350.793416667 -30.405458333 | keep repo | Deller2026 uses the revised RACS-Mid1 positions and checks them with the VLA. |
| 20230718A:FRB_position | 128.1616833 -40.4517583 (Glowacki2024) | 128.161929167 -40.451931944 | keep repo | Shannon2025 is the later reduction. The shift is 0.92". |
| 20181220A:FRB_ellipse | 27 18 90.0 (Amiri2023) | 28 20 90 | keep repo | Same paper as the position. |
| 20190110C:FRB_ellipse | 26 25 0.0 (Amiri2023) | 21.9 19.7 90 | keep repo | 36 x 32.4" divided by 1.645 = 21.9 x 19.7". The paper does not say whether the RA error is on the sky; if not, it would be 16.4". Same paper as the position. |
| 20190208A:FRB_ellipse | 0.265 0.127 77.6 (Hewitt2024b) | 0.13 0.13 0 | keep repo | The Repo has 260/2 = 130 mas. The sheet has the axes of the fit, which the paper says are not a confidence ellipse, and its PA (77.6) is not the angle of the long axis f… |
| 20190608B:FRB_ellipse | 0.4 0.38 0.0 (Day2021) | 0.3808 0.3499 90 | keep repo | The repo has stat 0.19 x 0.18 and sys 0.33 x 0.30, total 0.381 x 0.350, PA 90 (long axis along RA). The sheet used the rounded Dec error, so its axes are exchanged. Shan… |
| 20190714A:FRB_ellipse | 0.4 0.3 90.0 (Heintz2020) | 0.5462 0.3891 90 | keep repo | Day2021 scales the systematic part by 1.79 and replaces Heintz2020. Shannon2025 lists the systematic part only. |
| 20191001A:FRB_ellipse | 0.27 0.19 79.0 (Woodland2023) | 0.46 0.43 81.9 | keep repo | Must come from the same paper as the position. |
| 20200223B:FRB_ellipse | 30 30 0.0 (Chime2023) | 17.5 15.3 90 | keep repo | 28.8 x 25.2" divided by 1.645 = 17.5 x 15.3". The sheet has the 90% error, rounded. |
| 20210117A:FRB_ellipse | 0.13 0.12 90.0 (Bhandari2023) | 0.418 0.417 73.05 | keep repo | Must come from the same paper as the position. |
| 20210807D:FRB_ellipse | 0.4 0.4 0.0 (Woodland2023) | 0.6 0.6 0 | neither | The position is from Shannon2025, but the 0.5 is not in any paper read. The sheet has 0.4 of Woodland2023. Applied in prompt 5b. |
| 20210912A:FRB_ellipse | 0.44 0.43 66.2 (Shannon2025) | 0.31 0.3 66 | keep repo | Same paper as the position. |
| 20220529A:FRB_ellipse | 1.39 0.64 -12.6 (Dong2026) | 0.3 0.3 90 | keep repo | Two telescopes. The VLA position is the more precise one and the two agree (0.4"). |
| 20230718A:FRB_ellipse | 0.39 0.37 -2.3 (Glowacki2024) | 0.61 0.596 -20.36 | keep repo | Must come from the same paper as the position. |
| 20231025B:FRB_ellipse | 25.62 1.98 9.2 (CHIME2025) | 25.61 2.002 9.952713 | keep repo | The sheet has the PA of 20231025C and vice versa. |
| 20231025C:FRB_ellipse | 15.48 1.98 10.0 (CHIME2025) | 15.46 2.002 9.228786 | keep repo | The sheet has the PA of 20231025B, rounded, and vice versa. |
| 20231226A:FRB_ellipse | 0.53 0.49 -13.2 (Shannon2025) | 0.511 0.479 -13.19 | keep repo | The sheet value, 0.53 x 0.49, is in no version of the paper. |
| 20240209A:FRB_ellipse | 2.13 1.9 9.5 (Shah2025) | 2.12 1.08 9.54 | keep repo | The 1.9 of the sheet is not in the paper. |
| 20180924B:DM | 361.42 (Bannister2019) | 362.16 | keep repo | Four analyses of the same burst. Day2020 fits DM and scattering together at high time resolution. The errors are statistical; the methods differ by up to 1. |
| 20190711A:DM | 594.6 (Shannon2025) | 587.74 | neither | QP45. Not a difference before: sheet and repo had the same value. Applied in prompt 7b. Row added by hand in prompt 7b. |
| 20191001A:DM | 506.92 (Bhandari2020b) | 507.90 | neither | QP47. Not a difference before: sheet and repo agreed within the tolerance. Applied in prompt 7c. Row added by hand in prompt 7c. |
| 20201124A:DM | 413.52 (Ravi2022) | 412.0 | neither | 411 +/- 1 is in none of the papers read. Nimmo2022 maximises the burst structure and is the paper of the position. The CHIME value of the sheet is not a measurement of R… |
| 20210912A:DM | 1234.5 (Shannon2025) | 1233.696 | neither | QP47. Not a difference before: sheet and repo agreed within the tolerance. Applied in prompt 7c. Row added by hand in prompt 7c. |
| 20220717A:DM | 637.34 (Rajwade2024) | 634.69 | keep repo | Two DMs of one burst in the same paper. The burst is scattered, so the S/N-maximising DM is too high. |
| 20230124A:DM | 590.6 (Connor2025) | 590 | keep repo | The Connor2025 value is the DM of the real-time search, rounded. The repo has the value of Verdi2026. |
| 20230307A:DM | 608.9 (Connor2025) | 610.15 | keep repo | The Connor2025 value is the DM of the real-time search, rounded. The repo has the value of Verdi2026. Ocker2026 has 610.577 +/- 0.005, which supports the repo. |
| 20230501A:DM | 532.5 (Connor2025) | 533.7 | keep repo | The Connor2025 value is the DM of the real-time search, rounded. The repo has the value of Verdi2026. |
| 20230521B:DM | 1342.9 (Connor2025) | 1345.65 | keep repo | The Connor2025 value is the DM of the real-time search, rounded. The repo has the value of Verdi2026. |
| 20241027B:DM | 320 (TNS) | 323.0 | keep repo | The sheet has 320 from TNS, which I could not open. The two agree within the error. Applied in prompt 7b. |
| 20180301A:RM | -3163 (Kumar2023) | -98 | differs: the sheet value is not measured in this paper | Table 3, burst B39 of 2022-06-27: the latest. -3163 +/- 20 is from Price et al. (2019), for the burst of 2018. -98 +/- 7 in the table (QI66) |
| 20190520B:RM | 20000 (AnnaThomas2023) | -16358 | differs: the sheet value is the maximum in the source frame | Table S2 of the supplement, burst P8 of 2022-01-09: the latest. Observed RM, with the larger error (QI67, QI41). The sheet has the maximum (burst P1, +12956) in the sour… |
| 20220610A:RM | 215 (Ryder2023) | 217 | keep repo | One burst analysed twice; the two agree. Scott2025 is the later analysis, and the repo uses it for the other ASKAP RMs. |
| 20180301A:SFR_nebular | 1.930 (Bhandari2022) | 1.028 | neither | The published 1.93 uses the fluxes that are too bright and a negative A_V (-0.78). 1.03 is closer to the SED value, 1.91 (+0.64, -0.55). Applied in prompt 8b (needs a re… |
| 20191228A:SFR_nebular | 0.500 (Bhandari2022) | 0.02845 | keep repo | The published value rests on an Hbeta that is not detected. The repo value has no dust correction, so it is a lower limit. Applied in prompt 8b (needs a rebuild). |

### Priority 3: sheet-side errors, for the sheet maintainers (23)

| Row | Sheet | Repo | Cause | Evidence |
|---|---|---|---|---|
| 20210410D:host_position | 326.085830 -79.318140 | 326.086200 -79.318000 | possible typo | sheet RAJ2000s (21:44:19.4), RA_deg and GalID disagree with each other; GalID J214420.69-791904.8 equals the repo position; sheet RA_deg/Dec_deg is within 0.35" of the FRB position; sep 0.56"; sheet… |
| 20210912A:host_position | 350.793500 -30.403333 | 350.793458 -30.405417 | possible typo | sheet Dec_deg (-30.403333) disagrees with its DEJ2000s (-30:24:20.1 = -30.405583); the sexagesimal is the FRB position copied and is 0.6" from the repo host; sep 7.50"; sheet sexagesimal is 8.10" fro… |
| 20220204A:host_position | 274.226250 69.722503 | 274.227792 69.722200 | possible typo | sheet host position is identical to the FRB position on both sides, so the FRB position was entered as the host; repo = Sharma2024 table; sep 2.21"; GalID position is 0.00" from the sheet and 2.21" f… |
| 20220208A:host_position | 322.572000 70.050670 | 322.572000 70.042000 | possible typo | sheet Dec_deg (70.05067) disagrees with its DEJ2000s (+70:02:31.20 = 70.042); the sexagesimal equals the repo; sep 31.21"; sheet sexagesimal is 31.21" from its own degrees and 0.00" from the repo; Ga… |
| 20240318A:host_position | 150.393582 37.616454 | 150.393542 37.616306 | possible typo | sheet RA_deg/Dec_deg disagree with its sexagesimal, which equals the repo; both cite Gordon2025; sep 0.55"; sheet sexagesimal is 0.55" from its own degrees and 0.00" from the repo; GalID position is… |
| 20230730A:E(B-V) | 0.626 | 0.537 | convention | ratio sheet/repo 1.166 = 1/0.86, the SFD98 to Schlafly & Finkbeiner 2011 factor: the sheet looks like SFD98. The repo uses Schlafly & Finkbeiner (2011) throughout. |
| 20181112A:offset_ang | 5.63 | 0.2964 | possible typo | plain separations: sheet 0.32", repo 0.30"; the sheet offset (5.63") follows its sexagesimal columns (5.63"), which disagree with its degrees. The website shows the repo offset. |
| 20220105A:offset_ang | 1.8 | 2.0796 | possible typo | plain separations: sheet 2.06", repo 2.08"; the sheet offset (1.80") follows its sexagesimal columns (1.80"), which disagree with its degrees. The website shows the repo offset. |
| 20230814F:offset_ang | 0.0 | 1.3745 | possible typo | plain separations: sheet 1.37", repo 1.37"; the sheet offset (0.00") follows its sexagesimal columns (0.00"), which disagree with its degrees. The website shows the repo offset. |
| 20190417A:FRB_position | 294.7666667 59.3319444 | 294.7745496 59.3268967 | different paper | Sheet cites Michilli2023, not the paper of the repo value; sep 23.23" = 1.45 x the larger semi-major axis; repo ellipse 0.0052 x 0.0049", sheet ellipse 16 x 15". The repo has the EVN (milliarcsecond)… |
| 20201124A:FRB_position | 77.014583 26.060475 | 77.01461417 26.06069589 | different paper | Sheet cites Ravi2022, not the paper of the repo value; sep 0.80" = 0.01 x the larger semi-major axis; repo ellipse 0.0027 x 0.0026", sheet ellipse 55 x 50". The repo has the EVN (milliarcsecond) posi… |
| 20220529A:FRB_position | 19.104208 20.632508 | 19.104225000 20.632388889 | possible typo | Sheet decimal degrees disagree with the sheet's own 01:16:25.01 20:37:56.6 by 0.43"; that sexagesimal position matches the repo to 0.06"; repo ellipse 0.3 x 0.3", sheet ellipse 1.39 x 0.64". The shee… |
| 20240114A:FRB_position | 321.9160833 4.3291694 | 321.9159792 4.3293522 | possible typo | Sheet decimal degrees disagree with the sheet's own 21:27:39.835 04:19:45.668 by 0.76"; that sexagesimal position matches the repo to 0.00"; repo ellipse 0.093 x 0.028", sheet ellipse 0.093 x 0.028".… |
| 20240209A:FRB_position | 289.891667 86.065833 | 289.8875000 86.0644444 | possible typo | Sheet decimal degrees disagree with the sheet's own 19:19:33 86:03:52 by 5.10"; that sexagesimal position matches the repo to 0.00"; repo ellipse 2.12 x 1.08", sheet ellipse 2.13 x 1.9". The sheet co… |
| 20180814A:FRB_ellipse | 20 18 90.0 | 20 18 0 | convention | a, b agree; PA differs by 90 deg (sheet 20 18 90.0; repo 20 18 0). prompts/add_frbs.md: Michilli2023 Table 1 has sigma_RA 18", sigma_Dec 20", so PA = 0 (the repo) follows. Same ellipse under another… |
| 20181030A:FRB_ellipse | 460 47 90.0 | 78.1 28.6 90 | convention | Sheet a x cos(Dec) / 1.645 = 78.2 and b / 1.645 = 28.6 = repo: the sheet holds the 90% errors with a in RA coordinate (no cos Dec), the repo 1-sigma on the sky (sheet 460 47 90.0; repo 78.1 28.6 90).… |
| 20190417A:FRB_ellipse | 16 15 0.0 | 0.0052 0.0049 0 | different paper | Sheet cites Michilli2023, not the paper of the repo value; sheet/repo = 3.08e+03, 3.06e+03 (sheet 16 15 0.0; repo 0.0052 0.0049 0). Follows the position: EVN localisation in the repo, CHIME baseband… |
| 20200120E:FRB_ellipse | 0.0012 0.0013 90.0 | 0.0013 0.0012 0 | convention | Same ellipse: a and b are swapped and PA differs by 90 deg (sheet 0.0012 0.0013 90.0; repo 0.0013 0.0012 0). Same ellipse under another convention. |
| 20200906A:FRB_ellipse | 0.51 0.47 -39.0 | 0.51 0.47 39 | convention | a, b agree; PA has the opposite sign (sheet 0.51 0.47 -39.0; repo 0.51 0.47 39). The sheet note says Shannon2025 puts the negative sign on b, not on PA. Same ellipse under another convention. |
| 20201124A:FRB_ellipse | 55 50 -2.0 | 0.0027 0.0026 90 | different paper | Sheet cites Ravi2022, not the paper of the repo value; sheet/repo = 2.04e+04, 1.92e+04 (sheet 55 50 -2.0; repo 0.0027 0.0026 90). 55 x 50 arcsec does not fit a position quoted to 0.01s; mas entered a… |
| 20220222C:FRB_ellipse | 0.54 0.55 90.0 | 0.55 0.54 0 | convention | Same ellipse: a and b are swapped and PA differs by 90 deg (sheet 0.54 0.55 90.0; repo 0.55 0.54 0). Same ellipse under another convention. |
| 20220726A:FRB_ellipse | 0.8 0.6 0.0 | 0.8 0.6 90 | convention | a, b agree; PA differs by 90 deg (sheet 0.8 0.6 0.0; repo 0.8 0.6 90). Sheet PA = 0 with a != b may mean "not filled". Same ellipse under another convention. |
| 20190102C:DM | 346.5 | 364.545 | possible typo | Two digits look swapped in the sheet (346.5 vs 364.5): sheet 346.5 +/- 0.3 (Bhandari2020a); repo 364.545 +/- 0.004. |

### Priority 4: nothing to do (165)

| Quantity | Cause | Rows |
|---|---|---|
| host_position | different measurement | 26 |
| host_position | precision | 11 |
| E(B-V) | unknown | 3 |
| z | precision | 3 |
| P_host | convention | 2 |
| offset_ang | follows | 30 |
| offset_ang | precision | 6 |
| Reff | unknown | 9 |
| Reff | different measurement | 2 |
| Reff_kpc | unknown | 6 |
| Reff_kpc | different measurement | 2 |
| lines | convention | 10 |
| FRB_position | precision | 3 |
| FRB_ellipse | convention | 5 |
| FRB_ellipse | precision | 2 |
| logMstar | different paper | 4 |
| logMstar | unknown | 3 |
| logMstar | precision | 1 |
| SFR_SED | different paper | 3 |
| SFR_SED | precision | 1 |
| SFR_nebular | unknown | 14 |
| SFR_nebular | different paper | 4 |
| SFR_nebular | convention | 3 |
| SFR_nebular | precision | 1 |
| logZ_gas | unknown | 10 |
| logZ_gas | different paper | 1 |

## Checks and decisions

`reconcile_decisions.csv` has 148 rows: 148 with a paper checked, 148 with a verdict and 148 with a decision.

- **Verdicts:** keep sheet 67, keep repo 53, neither 28.
- **Decisions:** approve 148.
- **Rows of the file that are no longer a Priority 1 or 2 difference (85):** 20240203C:z (the two sides agree now); 20240525A:z (the two sides agree now); 20230718A:P_host (the two sides agree now); 20220319D:RM (the two sides agree now); 20121102A:SFR_nebular (priority 4); 20200906A:SFR_nebular (priority 4); 20171020A:host_position (the two sides agree now); 20211203C:host_position (the two sides agree now); 20220610A:host_position (priority 4); 20231229A:host_position (the two sides agree now); 20240312D:host_position (the two sides agree now); 20250613A:host_position (the two sides agree now); 20191106C:z (the two sides agree now); 20220717A:z (the two sides agree now); 20250316A:z (the two sides agree now); 20181112A:P_host (the two sides agree now); 20190102C:P_host (the two sides agree now); 20190523A:P_host (the two sides agree now); 20190611B:P_host (the two sides agree now); 20190711A:P_host (the two sides agree now); 20191228A:P_host (the two sides agree now); 20201123A:P_host (the two sides agree now); 20220501C:P_host (the two sides agree now); 20220918A:P_host (the two sides agree now); 20240117B:P_host (the two sides agree now); 20240201A:P_host (the two sides agree now); 20240210A:P_host (the two sides agree now); 20240310A:P_host (the two sides agree now); 20250613A:P_host (the two sides agree now); 20180301A:line_Halpha (the two sides agree now); 20180301A:line_NII6583 (the two sides agree now); 20180301A:line_OIII5007 (the two sides agree now); 20201123A:FRB_ellipse (the two sides agree now); 20220501C:FRB_ellipse (the two sides agree now); 20221022A:FRB_ellipse (the two sides agree now); 20221116A:FRB_ellipse (the two sides agree now); 20230814B:FRB_ellipse (the two sides agree now); 20240201A:FRB_ellipse (the two sides agree now); 20190417A:DM (the two sides agree now); 20210117A:DM (the two sides agree now); 20220529A:DM (the two sides agree now); 20240312D:DM (the two sides agree now); 20180916B:RM (the two sides agree now); 20200120E:RM (the two sides agree now); 20201124A:RM (the two sides agree now); 20221027A:SFR_SED (the two sides agree now); 20221029A:SFR_SED (the two sides agree now); 20180924B:P_host (the two sides agree now); 20190608B:P_host (the two sides agree now); 20190714A:P_host (the two sides agree now); 20191001A:P_host (the two sides agree now); 20200430A:P_host (the two sides agree now); 20200906A:P_host (the two sides agree now); 20210117A:P_host (the two sides agree now); 20210320C:P_host (the two sides agree now); 20211127I:P_host (the two sides agree now); 20211203C:P_host (the two sides agree now); 20211212A:P_host (the two sides agree now); 20220725A:P_host (the two sides agree now); 20221106A:P_host (the two sides agree now); 20230708A:P_host (the two sides agree now); 20230902A:P_host (the two sides agree now); 20231226A:P_host (the two sides agree now); 20231230D:P_host (the two sides agree now); 20240203C:P_host (the two sides agree now); 20240304A:P_host (the two sides agree now); 20240525A:P_host (the two sides agree now); 20240615B:P_host (the two sides agree now); 20230124A:FRB_position (the two sides agree now); 20221027A:FRB_position (the two sides agree now); 20230501A:FRB_position (the two sides agree now); 20221027A:FRB_ellipse (the two sides agree now); 20221029A:FRB_ellipse (the two sides agree now); 20221203A:FRB_ellipse (not compared); 20250206A:FRB_ellipse (priority 4); 20250410E:FRB_ellipse (priority 4); 20250507A:FRB_ellipse (priority 4); 20250515A:FRB_ellipse (priority 4); 20250704A:FRB_ellipse (priority 4); 20191228A:DM (the two sides agree now); 20200430A:DM (the two sides agree now); 20210320C:DM (the two sides agree now); 20211127I:DM (the two sides agree now); 20221219A:DM (the two sides agree now); 20240525A:DM (the two sides agree now).
- **Rows whose sheet or repo value changed after the file was made (10):** 20221022A:host_position, 20210807D:FRB_ellipse, 20201124A:DM, 20180301A:SFR_nebular, 20210807D:P_host, 20220105A:P_host, 20240119A:z, 20190711A:DM, 20191001A:DM, 20210912A:DM. Their checks may be out of date.

`reconcile_ingest_decisions.csv` has 381 rows: in table 238, drop 118, wait: RM sign 15, wait: dust correction 9, wait: HAWK-I Ks 1.

## Values that only one side has

`reconcile_ingest.csv` has 173 values that only the sheet has and 95 that only the repo has.

| Quantity (sheet only) | build the host: it takes E(B-V) from IRSA | none: dropped | none: in the repo | wait for the authors | Total |
|---|---|---|---|---|---|
| E(B-V) | 36 |  |  |  | 36 |
| z |  | 1 |  |  | 1 |
| P_host |  | 4 |  |  | 4 |
| Reff |  | 24 |  |  | 24 |
| Reff_kpc |  | 42 |  |  | 42 |
| lines |  | 17 | 4 | 9 | 30 |
| RM |  | 2 |  | 15 | 17 |
| logMstar |  | 1 |  | 1 | 2 |
| SFR_SED |  | 5 | 7 |  | 12 |
| SFR_nebular |  | 2 | 1 |  | 3 |
| logZ_gas |  | 2 |  |  | 2 |

| Status | Quantity | Values | FRBs |
|---|---|---|---|
| open | E(B-V) | 36 | 20171020A 20181220A 20181223C 20190418A 20190425A 20210603A 20220529A 20220717A 20220831A 20221022A 20230521B 20230814B 20231007B 20231025C 20231202A 20231220A 20231229A 20240119A 20240123A 20240203C 20240213A 20240215A 20240229A 20240312D 20240318A 20240525A 20240615B 20241027B 20250206A 20250227A 20250316A 20250410E 20250507A 20250515A 20250613A 20250704A |
| settled: dropped | z | 1 | 20231007B |
| settled: dropped | P_host | 4 | 20181030A 20190425A 20190614D 20210603A |
| settled: dropped | Reff | 24 | 20181030A 20190417A 20200223B 20220207C 20220222C 20220224C 20220307B 20220310F 20220319D 20220418A 20220506D 20220509G 20220529A 20220825A 20220914A 20220920A 20221012A 20230125D 20230503E 20230613A 20230814F 20230907D 20231020B 20240114A |
| settled: dropped | Reff_kpc | 42 | 20180814A 20181220A 20181223C 20190110C 20190303A 20190418A 20190425A 20191106C 20200223B 20220204A 20220207C 20220208A 20220307B 20220310F 20220319D 20220330D 20220418A 20220506D 20220509G 20220529A 20220726A 20220825A 20220912A 20220914A 20220920A 20221012A 20221027A 20221029A 20221101B 20221113A 20221116A 20221219A 20230124A 20230216A 20230307A 20230501A 20230626A 20230628A 20230712A 20231120A 20231123B 20240114A |
| settled: dropped | lines | 17 | 20171020A 20181112A 20191228A 20200906A 20220920A 20221012A 20250206A |
| settled: dropped | RM | 2 | 20220912A 20250613A |
| settled: dropped | logMstar | 1 | 20230718A |
| settled: dropped | SFR_SED | 5 | 20181030A 20190303A 20190523A 20191228A 20220912A |
| settled: dropped | SFR_nebular | 2 | 20220725A 20221106A |
| settled: dropped | logZ_gas | 2 | 20191228A 20240304B |
| settled: in the repo | lines | 4 | 20231230A |
| settled: in the repo | SFR_SED | 7 | 20171020A 20191106C 20200120E 20210603A 20221022A 20230718A 20240312D |
| settled: in the repo | SFR_nebular | 1 | 20240304B |
| waiting: HAWK-I Ks | logMstar | 1 | 20230526A |
| waiting: RM sign | RM | 15 | 20221113A 20221116A 20230124A 20230216A 20230307A 20230501A 20230521B 20230626A 20230628A 20230712A 20230814B 20231220A 20240213A 20240215A 20240229A |
| waiting: dust correction | lines | 9 | 20190520B |

The reason for each value is in the columns `verdict` and `decision_note` of `reconcile_ingest.csv`.

The repo-only values need no action; they go to the website as they are.

## FRBs that only one side has

**In the sheet but not in `public_hosts.csv` (25).** Candidates for the repo. "Derived" counts M*, SFR (SED), SFR (nebular) and Z_gas; "ph" marks a photometric z.

| FRB | Host in the sheet | z | P_host | In `FRBs_base.csv` | Derived | Lines | Main references |
|---|---|---|---|---|---|---|---|
| 20190303B | MCG+11-11-014 | 0.0656 | 0.650 | no | 3 | 0 | Sun2026 |
| 20190502A | DESI J165.0856+59.9151 | 0.2803 | 0.450 | no | 3 | 0 | Sun2026 |
| 20200419A | PSO J285.2463+81.7361 | 0.15 ph | 0.704 | no | 0 | 0 | Pastor-Marazuela2024 |
| 20200428A | Milky Way | 0 | 1.000 | no | 2 | 0 | Bochenek2020, Levan2018 |
| 20200723B | NGC 4602 | 0.008469 | 0.985 | no | 0 | 0 | Shin2024 |
| 20210405I | 2MASS J1701249-4932475 | 0.066 | 0.991 | yes | 2 | 0 | Driessen2024 |
| 20210407E | Hidden host | - | - | yes | 0 | 0 | Scott2025, Shannon2025 |
| 20220905A | Hidden host | - | - | yes | 0 | 0 | Rajwade2024 |
| 20230506C | J004823.91+420021.95 | 0.3896 | 0.972 | no | 2 | 4 | Anna-Thomas2025 |
| 20230731A | Hidden host | - | - | yes | 0 | 0 | Scott2025, Shannon2025 |
| 20230808F | J033312.83-515609.27_S | 0.3472 | 0.590 | yes | 0 | 0 | Hanmer2025 |
| 20230827E | Hidden host? | - | - | yes | 0 | 0 | Pastor-Marazuela2026 |
| 20230913G | CWISE J202008.33+704730.2 | 0.3024 | 0.930 | yes | 0 | 0 | Verdi2026 |
| 20230930A | WISEA J004201.69+412502.9 | 0.0925 | 0.999 | no | 2 | 1 | Anna-Thomas2025 |
| 20231010A | J005855.45-703548.50 | 0.61 ph | 0.523 | yes | 1 | 0 | Pastor-Marazuela2026 |
| 20231027A | J170018.02-071640.86 | - | 0.670 | no | 0 | 0 | Wang2025 |
| 20231210F | DES J032137.38-354543.3 | 0.5 ph | 0.810 | yes | 1 | 0 | Pastor-Marazuela2026 |
| 20240104A | J231529.76+724914.1 | 1.33 | 0.990 | yes | 0 | 0 | Verdi2026 |
| 20240203D | WISEA J205029.10+735400.5 | 0.074 | 0.990 | yes | 0 | 0 | Verdi2026 |
| 20240208A | SDSS J103654.96-005712.2 | 0.4 ph | - | yes | 0 | 0 | Scott2025, Shannon2025 |
| 20240224A | WISEA J044027.30+733047.5 | 0.3726 | 0.990 | yes | 0 | 0 | Verdi2026 |
| 20241228A | WISEA J142532.38+120121.1 | 0.1614 | 0.960 | no | 2 | 5 | Curtin2025 |
| 20251130A | DES 103353.47-275331.1 | 0.4191 | 0.995 | no | 0 | 0 | Gordon2026, Tian2025 |
| 20251229A | CWISE J204123.22+160126.1 | 0.12 ph | 0.834 | no | 2 | 0 | Kahinga2026, Zhou2026 |
| 20261031A | J011524.85-803918.5 | 0.6 ph | - | no | 0 | 0 | Uttarkar2026 |

**In `public_hosts.csv` but not in the sheet (1):** 20231020A (z none, P_Ox 0.570627, leung2025).

`FRBs_base.csv` also has 76 FRBs that are not in the sheet; 3 of them have a redshift (20240807A, 20250106B, 20260608D).

## Values passed from the sheet to the website

- `GalID`: the sheet has one for 147 of the 147 shared FRBs; the others get the name built from the coordinates.
- `RM_MW` and `RM_MW_err`: the sheet has them for 147 of the 147 shared FRBs. The repo has no such value.

## The repo against itself

- **Files:** every host in `public_hosts.csv` has a row in `FRBs_base.csv`, an FRB JSON and a host JSON. Extra folder without a host row: `Galaxies/190614`.
- **Redshift** (`public_hosts.csv`, `FRBs_base.csv`, the two JSONs): no disagreement in value. Missing in some files: 20190614D, 20230503E.
- **P(O|x):** blank in `FRBs_base.csv` for 75 hosts that have `P_Ox` in `public_hosts.csv`; blank in both for 9 (20190614D, 20181030A, 20241027B, 20210603A, 20181220A, 20181223C, 20190418A, 20190425A, 20240318A). Where both are filled they agree.
- **Host position, `public_hosts.csv` against the host JSON:** . These JSONs were built from an older `Coord`; a rebuild fixes them.
- **FRB JSONs against `FRBs_base.csv`:** DM, RM and repeater flags: all agree. Positions: all agree.
- **FRB position in the host JSONs, against `FRBs_base.csv`:** all agree.
- **Old reference codes in the JSONs:** cassanelli2023 (1 in public_hosts References). The CSVs have none.
- **Empty sections in host JSONs:** 37 hosts have no photometry and 27 have no `derived` section.

## Papers

`reconcile_papers.csv` lists the papers of the open rows and of the sheet-only values that are not settled: 3.

- `n_check_sheet_side`: open rows where the sheet cites this paper for the value.
- `n_check_repo_side`: open rows where the paper is in the repo's list for that FRB or host. The repo does not say which paper holds which number, so this count is an upper limit.
- `n_ingest`: sheet-only values that cite the paper.
- `pdf`: the file name to use in `~/Astronomy/FRB/website/papers/`; `have_pdf` says whether it is there.

The first ten:

| Sheet code | Repo code | DOI or link | Open rows (sheet side) | Open rows (repo side) | Sheet-only values |
|---|---|---|---|---|---|
| Verdi2026 | Verdi2026 | https://ui.adsabs.harvard.edu/abs/2026arXiv260930616V/abstract | 0 | 0 | 15 |
| Chen2025 | - | https://ui.adsabs.harvard.edu/abs/2025ApJ...982..203C/abstract | 0 | 0 | 9 |
| Gordon2025 | Gordon2025 | 10.3847/1538-4357/ae0298 | 0 | 0 | 1 |

## Notes from the runs of 2026-12-28 and 2027-01-01

These points come from reading the results; the script does not derive them.

### Repo

Most of the points of the first run are settled (see `prompts_differences.md` and `prompts_ingest.md`). Two notes remain:

- **Line fluxes of 20121102A.** The repo values are the published ones corrected with A_V = 2.42, a number hard-coded in `old_build_hosts.py`. The current E(B-V) of 0.68 would give a correction about 15% smaller in A_V. We kept 2.42 for all its lines (QI26).
- **`Niu2021` and `Niu2022`** are probably one paper under two codes in the repo (20190520B).

### Sheet problems, for its maintainers

- **Decimal degrees that contradict the sexagesimal columns** of the same row. Hosts: 20220208A, 20210912A, 20210410D, 20240318A, 20220726A, 20221012A. FRBs: 20240209A, 20240114A, 20220529A. `calc_ang_off` is computed from the sexagesimal columns, so it is wrong in such rows (for example 20181112A, 20220105A, 20230814F).
- **20220204A:** the host position is a copy of the FRB position.
- **20190102C:** the DM has two digits swapped (346.5 for 364.5).
- **`FRB_PA` = 0 with a different from b** (20220726A, 20221027A, 20221029A): 0 seems to mean "not filled" there, not a circle.
- **`Reff` and `Reff_kpc` disagree with each other** in many rows (up to a factor 2.6), so the two columns come from different sources.
- **`err_DM`** is 7 for 20200223B and 4 for 20210603A where the repo has 0.007 and 0.004: the notation 202.268(7) seems to have been copied without scaling.
- **Possible copy between rows:** 20230526A and 20231226A have the same nebular SFR, Z_gas and E(B-V).
- **Negative `SFR_Nebular`** for 20190303B and 20190502A (Sun2026): these look like log values.
- **`20261031A`:** the title of the sheet's own source (Uttarkar2026) says FRB 20261031B, so the name in the FRB tab may be the right one.
- **Reference codes:** `Sharma2025` and `Sharma2026` are probably drag-fill errors for `Sharma2024`; `RAGALADE` and `2MASS-XS` are misspelt; the `References` tab has three duplicate rows (Gordon2023, Bannister2019, Levan2018).

### Limits of this comparison

- **`different paper` rests on the cited codes only.** The repo lists references per FRB or per host, not per number, so "the sheet's paper is in the repo's list" does not prove that the repo number came from it.
- **Ellipses of the CHIME2025 FRBs** (20 rows) count as agreeing: the sheet values are the repo values rounded to 0.001 arcmin, which is 1.08% on the minor axis, just over the 1% rule.
- **The 0.015 arcsec ellipse tolerance is loose for very small ellipses.** Two rows that count as agreeing differ by about 12% in b: 20121102A (0.0022 against 0.0025) and 20190520B (0.08 against 0.09).
- **Hand diagnoses.** Some causes and all entries of `OVERRIDE` in the script were written for individual FRBs of this export. On a new export they apply only while the values are unchanged in kind; new differences get the generic rules.
- **Not compared, as agreed:** magnitudes, `Semiaxis_a/b`, `PosAngle`, `err_RA/Dec`, literature offsets, `DM_MW`, `DM_halo`, `err_z`, the flag columns, and all errors.

