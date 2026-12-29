# Reconciliation of the FRB Hosts sheet and the FRB repo

Written by `website/reconcile_website.py` on 2026-12-28. Do not edit by hand: run the script again.

## Summary

- **Compared:** 147 FRBs that are in both the sheet (172 FRBs) and `public_hosts.csv` (148 hosts), in 18 quantities.
- **Result:** 1448 values agree, 271 differ, 414 are only in the sheet and 31 only in the repo.
- **Of the 271 differences:** 7 mean the repo should change, 95 are open (a paper or a check is needed), 26 are sheet-side errors where the repo stands, and 143 need nothing.
- **The causes and recommendations were made without opening a paper.** They come from the two data sets, the sheet notes and the repo history. The checks against the papers, and the decisions, are recorded in `reconcile_decisions.csv` (see "Checks and decisions").
- **This script changes nothing** in the repo data or in the sheet.

## Files

| File | Content | Rows |
|---|---|---|
| `reconcile_differences.csv` | One row per difference, sorted by `priority`. Rewritten by every run | 271 |
| `reconcile_ingest.csv` | Values that only one side has. Rewritten by every run | 445 |
| `reconcile_papers.csv` | Papers needed for the open rows and for the sheet-only values. Rewritten by every run | 80 |
| `reconcile_report.md` | This report. Rewritten by every run |  |
| `reconcile_decisions.csv` | Checks against the papers and decisions, filled in by hand. The script only reads it | 102 |

The script is `website/reconcile_website.py`, with its modules in `website/reconcile_lib/`. Do not type into the three rewritten CSVs: their `verdict`, `decision`, `decided_by` and `note` columns are copied from `reconcile_decisions.csv`.

## Counts per quantity

| Quantity | Agree | Differ | Sheet only | Repo only |
|---|---|---|---|---|
| host_position | 93 | 54 | 0 | 0 |
| E(B-V) | 105 | 7 | 35 | 0 |
| z | 126 | 14 | 2 | 0 |
| is_zphot | 140 | 0 | 1 | 0 |
| P_host | 114 | 18 | 8 | 2 |
| offset_ang | 99 | 48 | 0 | 0 |
| Reff | 6 | 11 | 26 | 2 |
| Reff_kpc | 11 | 7 | 45 | 1 |
| lines | 46 | 11 | 141 | 11 |
| FRB_position | 126 | 21 | 0 | 0 |
| FRB_ellipse | 107 | 40 | 0 | 0 |
| DM | 134 | 13 | 0 | 0 |
| RM | 55 | 5 | 32 | 0 |
| repeater | 147 | 0 | 0 | 0 |
| logMstar | 42 | 7 | 60 | 11 |
| SFR_SED | 61 | 6 | 22 | 1 |
| SFR_nebular | 14 | 9 | 20 | 3 |
| logZ_gas | 22 | 0 | 22 | 0 |
| **Total** | **1448** | **271** | **414** | **31** |

`lines` is the sum over nine emission lines. A position is one row (the separation), and an ellipse is one row (a, b and PA).

Tolerances: positions 0.1 arcsec; E(B-V) 0.01; z 0.0001; P_host 0.01; DM 0.5 pc/cm^3; RM 0.5 rad/m^2; log M* and log Z_gas 0.05 dex; `Reff` and SFR from the SED 5%; line fluxes and nebular SFR 10%; ellipse 0.015 arcsec (or 1% or the rounding of the coarser number, for large ellipses) and 0.5 deg in PA.

## The differences

### How to read `reconcile_differences.csv`

| `priority` | `fix_where` | Meaning | Rows |
|---|---|---|---|
| 1 | repo | The repo should change (`keep sheet` or `fix repo`) | 7 |
| 2 | open | Undecided: `check paper` | 95 |
| 3 | sheet | The sheet is the side that is off; the repo stands. Information for the sheet maintainers | 26 |
| 4 | none | Nothing to do: rounding, a known convention, a row that follows another, or two valid measurements | 143 |

Because the repo will be the source for the website, only priorities 1 and 2 are work. `confidence` says how firm the recommendation is; `reason` gives the evidence.

| Likely cause | keep sheet | fix repo | check paper | keep repo | no action | Total |
|---|---|---|---|---|---|---|
| different paper |  | 1 | 57 | 15 |  | 73 |
| unknown |  |  | 25 | 19 |  | 44 |
| different measurement |  |  | 10 | 31 |  | 41 |
| follows |  |  |  |  | 39 | 39 |
| precision | 3 |  |  | 5 | 26 | 34 |
| convention |  | 2 |  | 17 | 5 | 24 |
| possible typo | 1 |  | 3 | 12 |  | 16 |
| **Total** | **4** | **3** | **95** | **99** | **70** | **271** |

### Priority 1: the repo should change (7)

| Row | Sheet | Repo | Recommendation | Why |
|---|---|---|---|---|
| 20240203C:z | 0.2426 | 0.243 | keep sheet | 0.2426 vs 0.243 (sheet error 0.001): equal when rounded to 3 decimals. The sheet has more digits of the same value. |
| 20240312D:z | 0.0495 | 0.049 | keep sheet | 0.0495 vs 0.049 (sheet error 0.001): equal when rounded to 3 decimals. The sheet has more digits of the same value. |
| 20240525A:z | 0.3266 | 0.327 | keep sheet | 0.3266 vs 0.327 (sheet error 0.001): equal when rounded to 3 decimals. The sheet has more digits of the same value. |
| 20230718A:P_host | 0.94 | 0.0 | fix repo | repo P_Ox is exactly 0 (looks like a "not computed" placeholder, the host is used as secure). The sheet has 0.940 (Glowacki2024). |
| 20220319D:RM | 59.9 | 59 | keep sheet | The repo value looks truncated (decimal dropped) with the same error: sheet 59.9 +/- 14.3 (Sherman2024); repo 59 +/- 14.3. |
| 20121102A:SFR_nebular | 0.230 | 0.1303 | fix repo | Sheet 0.23 = the repo's uncorrected Halpha SFR (0.147, Chabrier factor 0.63) / 0.63 = 0.233, i.e. a Salpeter IMF without dust correction; the repo value also carries a negative AV_nebular (-0.16). The repo value uses a… |
| 20200906A:SFR_nebular | 0.480 | 0.4257 | fix repo | Same Halpha flux; both values carry a dust correction with a NEGATIVE AV (repo AV_nebular=-1.80, uncorrected SFR 1.60), and the 12.7% residual follows the same dust-curve trend; both numbers are unphysically low. The re… |

### Priority 2: open rows (95)

By quantity: host_position 12, E(B-V) 3, z 8, P_host 15, lines 7, FRB_position 8, FRB_ellipse 22, DM 12, RM 4, SFR_SED 2, SFR_nebular 2.

| Row | Sheet (ref) | Repo (ref) | Cause | Evidence |
|---|---|---|---|---|
| 20171020A:host_position | 333.853125 -19.585280 (Mahony2018) | 333.852000 -19.586000 (Mahony2018) | unknown | both sides cite Mahony2018 but give different centres of ESO 601-G036; repo = mahony2018_derived.csv; sep 4.61"; sheet host is 1113.39" and repo host 1108.91" from the r… |
| 20180301A:host_position | 93.226792 4.670250 (Bhandari2022) | 93.226830 4.670477 (Bhandari2022,gordon2023) | different measurement | sheet matches the Pan-STARRS name in GalID (PSO J093.2268+04.6703), repo = the Bhandari2022 table position; sep 0.83"; sheet host is 2.90" and repo host 2.08" from the r… |
| 20181030A:host_position | 158.594181 73.763830 (Ibik2024a) | 158.596267 73.764978 (bhardwaj2021b) | different paper | extended galaxy NGC 3252; repo = Bhardwaj2021b table; sheet cites Ibik2024a; sep 4.63"; sheet host is 46.00" and repo host 50.52" from the repo FRB position |
| 20200120E:host_position | 148.889470 69.065142 (SGA2020) | 148.888221 69.065295 (Bhardwaj2021,Kirsten2022) | different paper | centre of M81 (sheet semi-major axis 811"): SGA2020 against Bhardwaj2021 table; sep 1.70"; sheet host is 1171.13" and repo host 1172.59" from the repo FRB position |
| 20211203C:host_position | 204.562625 -31.380139 (Shannon2025) | 204.562480 -31.380061 (gordon2023,shannon2025) | different paper | sheet = Shannon2025 position (0.06" from shannon2025_photom.csv), repo = gordon2023 position; sep 0.53"; GalID position is 0.43" from the sheet and 0.49" from the repo;… |
| 20220319D:host_position | 32.170040 71.036010 (Law2024) | 32.170250 71.035875 (sharma2024) | different paper | sheet cites Law2024, repo = Sharma2024 table; sep 0.54"; sheet host is 9.61" and repo host 9.24" from the repo FRB position |
| 20220610A:host_position | 351.073210 -33.513710 (Ryder2023) | 351.073465 -33.513727 (ryder2023,gordon2024,shannon2025) | different measurement | multi-component (merging) host according to the sheet note; repo = PATH centroid (0.03"); sep 0.77"; GalID position is 0.01" from the sheet and 0.77" from the repo; shee… |
| 20221022A:host_position | 48.588750 86.865830 (McKinven2025) | 48.572600 86.867490 (mckinven2025) | unknown | both sides cite McKinven2025 for MCG+14-02-011 but the positions differ in RA and Dec; sep 6.77"; sheet host is 23.41" and repo host 19.52" from the repo FRB position |
| 20230718A:host_position | 128.161010 -40.451510 (AllWISE) | 128.161417 -40.451297 (shannon2025) | different paper | sheet = AllWISE source position (its GalID), repo cites Shannon2025; sep 1.35"; GalID position is 1.01" from the sheet and 0.64" from the repo; sheet host is 2.94" and r… |
| 20231229A:host_position | 26.465874 35.110886 (CHIME2025) | 26.467750 35.107831 (leung2025) | unknown | extended galaxy UGC 1234 (sheet semi-axes 25" x 13"); both sides cite CHIME2025 = Leung2025; repo position = leung2025b_cigale_derived.csv; sep 12.31"; sheet host is 9.3… |
| 20240312D:host_position | 51.622810 -54.599201 (Legacy Survey) | 51.622625 -54.599111 (gordon2025) | different paper | sheet = Legacy Survey position, repo cites Gordon2025; sep 0.50"; sheet host is 6.48" and repo host 6.88" from the repo FRB position |
| 20250613A:host_position | 69.137567 -44.532915 (Wang2025b) | 69.137750 -44.533033 (dial2026) | different paper | sheet = DES catalogue name position, cited as Wang2025b; repo = Dial2026 table; sep 0.63"; sheet host is 0.27" and repo host 0.41" from the repo FRB position |
| 20220912A:E(B-V) | 0.5311 (Schlafly2011) | 0.203 (IRSA (SandF)) | unknown | ratio sheet/repo 2.616; positions agree to 0.48", so the position is not the reason. A factor 2.6 at the same position. No paper is needed: query IRSA again at the host… |
| 20221027A:E(B-V) | 0.0216 (Schlafly2011) | 0.0325 (IRSA (SandF)) | unknown | ratio sheet/repo 0.665; positions agree to 0.00", so the position is not the reason. A factor 1.5 at the same position. No paper is needed: query IRSA again at the host… |
| 20240310A:E(B-V) | 0.0622 (Schlafly2011) | 0.0093 (IRSA (SandF)) | unknown | ratio sheet/repo 6.688; positions agree to 0.11", so the position is not the reason. A factor 6.7 at the same position. No paper is needed: query IRSA again at the host… |
| 20180924B:z | 0.3214 (Bannister2019) | 0.3212 (Bannister2019,Heintz2020,mannings…) | different measurement | 0.3214 vs 0.32120 (sheet error 0.0002): the repo list has the sheet paper and others; not a rounding |
| 20190102C:z | 0.2913 (Bhandari2020a) | 0.29117 (Bhandari2020,Heintz2020,mannings2…) | different measurement | 0.2913 vs 0.29117 (sheet error 0.0002): the repo list has the sheet paper and others; not a rounding |
| 20191106C:z | 0.10775 (Ibik2024) | 0.1079 (leung2025) | different paper | 0.10775 vs 0.1079 (sheet error 0.00001): not a rounding |
| 20200120E:z | 0.00013 (Koss2022) | 0.0008 (Bhardwaj2021,Kirsten2022) | different paper | 0.00013 vs 0.0008 (sheet error 0.00006): M81; repo value corresponds to the 3.6 Mpc distance (the repo kpc scale uses it), sheet is a measured (peculiar-velocity dominat… |
| 20220610A:z | 1.016 (Ryder2023) | 1.017 (ryder2023,gordon2024,shannon2025) | different measurement | 1.016 vs 1.017 (sheet error 0.002): repo had 1.016 until 2026-12-23, and its reference list also has gordon2024. The repo changed from 1.016 to 1.017 on 2026-12-23 (comm… |
| 20220717A:z | 0.36295 (Rajwade2024) | 0.3633 (rajwade2024) | possible typo | 0.36295 vs 0.3633 (sheet error 0.00018): same single paper; the sheet value rounds to 0.3630, one digit from the repo 0.3633. Same paper on both sides; the sheet has one… |
| 20231230D:z | 0.506 (Gordon2025) | 0.505 (muller2026) | different paper | 0.506 vs 0.505 (sheet error 0.001): repo had 0.506 until 2026-12-23; its reference is now muller2026. The repo changed from 0.506 to 0.505 on 2026-12-23 (commit a7773e2e… |
| 20250316A:z | 0.006354 (Springbob2005) | 0.0069 (dong2026) | different paper | 0.006354 vs 0.0069 (sheet error 0.000009): not a rounding |
| 20181112A:P_host | 0.761 (Marnoch2026) | 0.9274 (Prochaska2019,Heintz2020,gordon20…) | different paper | sheet from Marnoch2026, repo refs Prochaska2019,Heintz2020,gordon2023,shannon2025 |
| 20190102C:P_host | 0.981 (Marnoch2026) | 1.0 (Bhandari2020,Heintz2020,mannings2…) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20190523A:P_host | 0.815 (Bhandari2022) | 0.8407100417 (Heintz2020,Bhandari2022) | different measurement | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is attributed to Bhandari2022 |
| 20190611B:P_host | 0.803 (Marnoch2026) | 0.9799 (Heintz2020,Bhandari2022,gordon202…) | different paper | sheet from Marnoch2026, repo refs Heintz2020,Bhandari2022,gordon2023,shannon2025 |
| 20190711A:P_host | 0.935 (Marnoch2026) | 1.0 (Heintz2020,mannings2021,gordon202…) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20191228A:P_host | 0.987 (Marnoch2026) | 0.9999999964 (Bhandari2022,shannon2025) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20201123A:P_host | 0.915 (Rajwade2022) | 0.8371108665 (rajwade2022) | different measurement | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is attributed to Rajwade2022 |
| 20220501C:P_host | 0.984 (Marnoch2026) | 1.0 (shannon2025) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20220918A:P_host | 0.973 (Marnoch2026) | 0.9999019896 (shannon2025) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20231230A:P_host | 0.992 (Marnoch2026) | 0.917597 (leung2025) | different paper | sheet from Marnoch2026, repo refs leung2025 |
| 20240117B:P_host | 0.984 (Marnoch2026) | 0.9999 (muller2026) | different paper | sheet from Marnoch2026, repo refs muller2026 |
| 20240201A:P_host | 0.989 (Marnoch2026) | 1.0 (shannon2025) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20240210A:P_host | 0.954 (Marnoch2026) | 1.0 (shannon2025) | different paper | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is from Marnoch2026 |
| 20240310A:P_host | 0.988 (Shannon2025) | 0.9993541982 (shannon2025) | different measurement | repo value is the repo's own PATH run (PATH/scale0.5.csv), sheet value is attributed to Shannon2025 |
| 20250613A:P_host | 0.999 (Dial2026) | 0.954 (dial2026) | unknown | sheet from Dial2026, repo refs dial2026 |
| 20180301A:line_Halpha | 3.49e-16 (Eftekhari2023) | 1.697e-15 (pPXF (Bhandari2022,gordon2023)) | different paper | repo/sheet 4.862; Galactic extinction would give 1.77 at E(B-V)=0.3956; ratios of all lines: OIII5007 11.28, Halpha 4.86, NII6583 7.45, no common factor |
| 20180301A:line_NII6583 | 5.8e-17 (Eftekhari2023) | 4.321e-16 (pPXF (Bhandari2022,gordon2023)) | different paper | repo/sheet 7.451; Galactic extinction would give 1.76 at E(B-V)=0.3956; ratios of all lines: OIII5007 11.28, Halpha 4.86, NII6583 7.45, no common factor |
| 20180301A:line_OIII5007 | 1.13e-16 (Eftekhari2023) | 1.275e-15 (pPXF (Bhandari2022,gordon2023)) | different paper | repo/sheet 11.281; Galactic extinction would give 2.47 at E(B-V)=0.3956; ratios of all lines: OIII5007 11.28, Halpha 4.86, NII6583 7.45, no common factor |
| 20201124A:line_Halpha | 7.4e-15 (Bhandari2022) | 5.69e-15 (Fong2021) | different paper | repo/sheet 0.769; Galactic extinction would give 3.63 at E(B-V)=0.6291; ratios of all lines: Hbeta 1.00, OIII5007 1.00, Halpha 0.77, NII6583 0.65, SII6717 0.37, SII6731… |
| 20201124A:line_NII6583 | 3.9e-15 (Bhandari2022) | 2.53e-15 (Fong2021) | different paper | repo/sheet 0.649; Galactic extinction would give 3.61 at E(B-V)=0.6291; ratios of all lines: Hbeta 1.00, OIII5007 1.00, Halpha 0.77, NII6583 0.65, SII6717 0.37, SII6731… |
| 20201124A:line_SII6717 | 2.9e-15 (Bhandari2022) | 1.08e-15 (Fong2021) | different paper | repo/sheet 0.372; Galactic extinction would give 3.46 at E(B-V)=0.6291; ratios of all lines: Hbeta 1.00, OIII5007 1.00, Halpha 0.77, NII6583 0.65, SII6717 0.37, SII6731… |
| 20201124A:line_SII6731 | 2.2e-15 (Bhandari2022) | 8.4e-16 (Fong2021) | different paper | repo/sheet 0.382; Galactic extinction would give 3.45 at E(B-V)=0.6291; ratios of all lines: Hbeta 1.00, OIII5007 1.00, Halpha 0.77, NII6583 0.65, SII6717 0.37, SII6731… |
| 20181220A:FRB_position | 348.7085 48.3457 (Amiri2023) | 348.716666667 48.340277778 (Bhardwaj2024) | different paper | Sheet cites Amiri2023, not among the repo refs; sep 27.62" = 0.99 x the larger semi-major axis; repo ellipse 28 x 20", sheet ellipse 27 x 18". |
| 20181223C:FRB_position | 180.9319 27.5498 (Amiri2023) | 180.929166667 27.552500000 (Bhardwaj2024) | different paper | Sheet cites Amiri2023, not among the repo refs; sep 13.06" = 0.50 x the larger semi-major axis; repo ellipse 26 x 23", sheet ellipse 26 x 23". |
| 20190110C:FRB_position | 249.3278 41.4434 (Amiri2023) | 249.33 41.445 (CHIME2023,Ibik2024) | different paper | Sheet cites Amiri2023, not among the repo refs; sep 8.27" = 0.32 x the larger semi-major axis; repo ellipse 21.9 x 19.7", sheet ellipse 26 x 25". |
| 20191001A:FRB_position | 323.3517500 -54.7482167 (Woodland2023) | 323.351695833 -54.748305556 (Bhandari2020b,Day2021,Shannon2023…) | different paper | Sheet cites Woodland2023, not among the repo refs; sep 0.34" = 0.74 x the larger semi-major axis; repo ellipse 0.46 x 0.43", sheet ellipse 0.27 x 0.19". |
| 20210117A:FRB_position | 339.979229 -16.151514 (Bhandari2023) | 339.979195833 -16.151445278 (Shannon2025,Gordon2023,Scott2025) | different paper | Sheet cites Bhandari2023, not among the repo refs; sep 0.27" = 0.65 x the larger semi-major axis; repo ellipse 0.418 x 0.417", sheet ellipse 0.13 x 0.12". |
| 20210807D:FRB_position | 299.2214167 -0.7623611 (Woodland2023) | 299.221125000 -0.762250000 (Shannon2025,Gordon2023) | different paper | Sheet cites Woodland2023, not among the repo refs; sep 1.12" = 2.25 x the larger semi-major axis; repo ellipse 0.5 x 0.5", sheet ellipse 0.4 x 0.4". The only shift large… |
| 20210912A:FRB_position | 350.7935000 -30.4055833 (Shannon2025) | 350.793416667 -30.405458333 (Marnoch2023,Scott2025,Deller2026) | different paper | Sheet cites Shannon2025, not among the repo refs; sep 0.52" = 1.18 x the larger semi-major axis; repo ellipse 0.31 x 0.3", sheet ellipse 0.44 x 0.43". |
| 20230718A:FRB_position | 128.1616833 -40.4517583 (Glowacki2024) | 128.161929167 -40.451931944 (Shannon2025,Scott2025) | different paper | Sheet cites Glowacki2024, not among the repo refs; sep 0.92" = 1.51 x the larger semi-major axis; repo ellipse 0.61 x 0.596", sheet ellipse 0.39 x 0.37". |
| 20181220A:FRB_ellipse | 27 18 90.0 (Amiri2023) | 28 20 90 (Bhardwaj2024) | different paper | Sheet cites Amiri2023, not among the repo refs; sheet/repo = 0.964, 0.9 (sheet 27 18 90.0; repo 28 20 90). The repo is the more likely side (QC6). |
| 20190110C:FRB_ellipse | 26 25 0.0 (Amiri2023) | 21.9 19.7 90 (CHIME2023,Ibik2024) | different paper | Sheet cites Amiri2023, not among the repo refs; sheet/repo = 1.19, 1.27 (sheet 26 25 0.0; repo 21.9 19.7 90). The repo is the more likely side (QC6). |
| 20190208A:FRB_ellipse | 0.265 0.127 77.6 (Hewitt2024b) | 0.13 0.13 0 (Hewitt2024b) | unknown | Sheet/repo = 2.04, 0.977; the sheet paper is among the repo refs (sheet 0.265 0.127 77.6; repo 0.13 0.13 0). The repo value was halved from 0.26 to 0.13 on 2026-12-23; t… |
| 20190608B:FRB_ellipse | 0.4 0.38 0.0 (Day2021) | 0.3808 0.3499 90 (Bhandari2020,Day2020,Day2021,Scot…) | unknown | Sheet/repo = 1.05, 1.09; the sheet paper is among the repo refs (sheet 0.4 0.38 0.0; repo 0.3808 0.3499 90). The repo is the more likely side (QC6). |
| 20190714A:FRB_ellipse | 0.4 0.3 90.0 (Heintz2020) | 0.5462 0.3891 90 (Heintz2020,Day2021,Shannon2025) | unknown | Sheet/repo = 0.732, 0.771; the sheet paper is among the repo refs (sheet 0.4 0.3 90.0; repo 0.5462 0.3891 90). The repo is the more likely side (QC6). |
| 20191001A:FRB_ellipse | 0.27 0.19 79.0 (Woodland2023) | 0.46 0.43 81.9 (Bhandari2020b,Day2021,Shannon2023…) | different paper | Sheet cites Woodland2023, not among the repo refs; sheet/repo = 0.587, 0.442 (sheet 0.27 0.19 79.0; repo 0.46 0.43 81.9). The repo is the more likely side (QC6). |
| 20200223B:FRB_ellipse | 30 30 0.0 (Chime2023) | 17.5 15.3 90 (CHIME2023,Ibik2024) | unknown | Sheet/repo = 1.71, 1.96; the sheet paper is among the repo refs (sheet 30 30 0.0; repo 17.5 15.3 90). The repo is the paper's 90% error (28.8 x 25.2") / 1.645 (prompts/a… |
| 20201123A:FRB_ellipse | 25 25 0.0 (Rajwade2022) | 30 30 0 (Rajwade2022) | unknown | Sheet/repo = 0.833, 0.833; the sheet paper is among the repo refs (sheet 25 25 0.0; repo 30 30 0). The repo is the more likely side (QC6). |
| 20210117A:FRB_ellipse | 0.13 0.12 90.0 (Bhandari2023) | 0.418 0.417 73.05 (Shannon2025,Gordon2023,Scott2025) | different paper | Sheet cites Bhandari2023, not among the repo refs; sheet/repo = 0.311, 0.288 (sheet 0.13 0.12 90.0; repo 0.418 0.417 73.05). The repo is the more likely side (QC6). |
| 20210807D:FRB_ellipse | 0.4 0.4 0.0 (Woodland2023) | 0.5 0.5 0 (Shannon2025,Gordon2023) | different paper | Sheet cites Woodland2023, not among the repo refs; sheet/repo = 0.8, 0.8 (sheet 0.4 0.4 0.0; repo 0.5 0.5 0). The repo is the more likely side (QC6). |
| 20210912A:FRB_ellipse | 0.44 0.43 66.2 (Shannon2025) | 0.31 0.3 66 (Marnoch2023,Scott2025,Deller2026) | different paper | Sheet cites Shannon2025, not among the repo refs; sheet/repo = 1.42, 1.43 (sheet 0.44 0.43 66.2; repo 0.31 0.3 66). The repo is the more likely side (QC6). |
| 20220501C:FRB_ellipse | 0.42 0.42 66.8 (Shannon2025) | 0.44 0.43 66.8 (Shannon2025,Scott2025) | unknown | Sheet/repo = 0.955, 0.977; the sheet paper is among the repo refs (sheet 0.42 0.42 66.8; repo 0.44 0.43 66.8). The repo is the more likely side (QC6). |
| 20220529A:FRB_ellipse | 1.39 0.64 -12.6 (Dong2026) | 0.3 0.3 90 (Li2025) | different paper | Sheet cites Dong2026, not among the repo refs; sheet/repo = 4.63, 2.13 (sheet 1.39 0.64 -12.6; repo 0.3 0.3 90). The repo is the more likely side (QC6). |
| 20221022A:FRB_ellipse | 22 14 90.0 (McKinven2025) | 18 14 90 (McKinven2025) | unknown | Sheet/repo = 1.22, 1; the sheet paper is among the repo refs (sheet 22 14 90.0; repo 18 14 90). The repo is the more likely side (QC6). |
| 20221116A:FRB_ellipse | 1 0.6 90.0 (Sharma2024) | 1 1 90 (Sharma2024,Verdi2026) | unknown | Sheet/repo = 1, 0.6; the sheet paper is among the repo refs (sheet 1 0.6 90.0; repo 1 1 90). The repo has a = b = 1 with PA 90; the repo b may be 0.6 rounded up, or a pl… |
| 20230718A:FRB_ellipse | 0.39 0.37 -2.3 (Glowacki2024) | 0.61 0.596 -20.36 (Shannon2025,Scott2025) | different paper | Sheet cites Glowacki2024, not among the repo refs; sheet/repo = 0.639, 0.621 (sheet 0.39 0.37 -2.3; repo 0.61 0.596 -20.36). The repo is the more likely side (QC6). |
| 20230814B:FRB_ellipse | 1.7 0.39 90.0 (Connor2025) | 1.7 0.5 90 (Connor2025,Verdi2026) | unknown | Sheet/repo = 1, 0.78; the sheet paper is among the repo refs (sheet 1.7 0.39 90.0; repo 1.7 0.5 90). The repo is the more likely side (QC6). |
| 20231025B:FRB_ellipse | 25.62 1.98 9.2 (CHIME2025) | 25.61 2.002 9.952713 (Leung+2025) | possible typo | Sheet PA 9.2 matches the repo PA of FRB20231025C (9.228786) and vice versa: the two sheet PAs look exchanged; a, b agree. The repo is the more likely side (QC6). |
| 20231025C:FRB_ellipse | 15.48 1.98 10.0 (CHIME2025) | 15.46 2.002 9.228786 (Leung+2025) | possible typo | Sheet PA 10.0 matches the repo PA of FRB20231025B (9.952713) and vice versa: the two sheet PAs look exchanged; a, b agree. The repo is the more likely side (QC6). |
| 20231226A:FRB_ellipse | 0.53 0.49 -13.2 (Shannon2025) | 0.511 0.479 -13.19 (Shannon2025,Scott2025) | unknown | Sheet/repo = 1.04, 1.02; the sheet paper is among the repo refs (sheet 0.53 0.49 -13.2; repo 0.511 0.479 -13.19). The repo is the more likely side (QC6). |
| 20240201A:FRB_ellipse | 0.52 0.46 -30.0 (Shannon2025) | 0.457 0.432 -30.04 (Shannon2025,Scott2025) | unknown | Sheet/repo = 1.14, 1.06; the sheet paper is among the repo refs (sheet 0.52 0.46 -30.0; repo 0.457 0.432 -30.04). The repo is the more likely side (QC6). |
| 20240209A:FRB_ellipse | 2.13 1.9 9.5 (Shah2025) | 2.12 1.08 9.54 (Shah2025,Eftekhari2025) | unknown | Sheet/repo = 1, 1.76; the sheet paper is among the repo refs (sheet 2.13 1.9 9.5; repo 2.12 1.08 9.54). The repo is the more likely side (QC6). |
| 20180924B:DM | 361.42 (Bannister2019) | 362.16 (Bannister2019,Bhandari2020,Day202…) | different measurement | The errors differ by more than x3, so these are two determinations: sheet 361.42 +/- 0.06 (Bannister2019); repo 362.16 +/- 0.01. |
| 20190417A:DM | 1378.2 (Michilli2023) | 1378.9 (Moroianu2026,Ibik2024b) | different paper | The sheet paper is not among the repo refs: sheet 1378.2 +/- 0.2 (Michilli2023); repo 1378.9 +/- 1.4. |
| 20201124A:DM | 413.52 (Ravi2022) | 411 (Nimmo2022,Kumar2021) | different paper | The sheet paper is not among the repo refs: sheet 413.52 +/- 0.05 (Ravi2022); repo 411 +/- 1. |
| 20210117A:DM | 729.1 (Bhandari2023) | 730.0 (Shannon2025,Gordon2023,Scott2025) | different paper | The sheet paper is not among the repo refs: sheet 729.1 +/- 0.3 (Bhandari2023); repo 730.0 +/- 1. |
| 20220529A:DM | 245.6 (Dong2026) | 249.4 (Li2025) | different paper | The sheet paper is not among the repo refs: sheet 245.6 +/- 0.8 (Dong2026); repo 249.4 +/- 3.5. |
| 20220717A:DM | 637.34 (Rajwade2024) | 634.69 (Rajwade2024) | different measurement | The errors differ by more than x3, so these are two determinations: sheet 637.34 +/- 3.52 (Rajwade2024); repo 634.69 +/- 0.1. |
| 20230124A:DM | 590.6 (Connor2025) | 590 (Sharma2024,Verdi2026) | different paper | The sheet paper is not among the repo refs: sheet 590.6 +/- ? (Connor2025); repo 590 +/- ?. |
| 20230307A:DM | 608.9 (Connor2025) | 610.15 (Sharma2024,Verdi2026) | different paper | The sheet paper is not among the repo refs: sheet 608.9 +/- ? (Connor2025); repo 610.15 +/- ?. |
| 20230501A:DM | 532.5 (Connor2025) | 533.7 (Sharma2024,Verdi2026) | different paper | The sheet paper is not among the repo refs: sheet 532.5 +/- ? (Connor2025); repo 533.7 +/- ?. |
| 20230521B:DM | 1342.9 (Connor2025) | 1345.65 (Connor2025,Verdi2026) | unknown | The sheet paper is among the repo refs: sheet 1342.9 +/- ? (Connor2025); repo 1345.65 +/- ?. |
| 20240312D:DM | 333.8 (Jahns-Schindler2026) | 330 (Gordon2025) | different paper | The sheet paper is not among the repo refs: sheet 333.8 +/- 3.8 (Jahns-Schindler2026); repo 330 +/- ?. |
| 20241027B:DM | 320 (TNS) | 323.0 (Gordon2025) | different paper | The sheet paper is not among the repo refs: sheet 320 +/- ? (TNS); repo 323.0 +/- ?. |
| 20180916B:RM | -56.14 (Ng2024) | -114.6 (Marcote2020) | different paper | The sheet paper is not among the repo refs: sheet -56.14 +/- 0.06 (Ng2024); repo -114.6 +/- 0.6; repeating source, so two epochs are possible. |
| 20200120E:RM | -24.45 (Ng2024) | -29.8 (Bhardwaj2021,Kirsten2022) | different paper | The sheet paper is not among the repo refs: sheet -24.45 +/- 0.13 (Ng2024); repo -29.8 +/- 0.5; repeating source, so two epochs are possible. |
| 20201124A:RM | -602.01 (Ng2024) | -613 (Nimmo2022,Kumar2021) | different paper | The sheet paper is not among the repo refs: sheet -602.01 +/- 0.05 (Ng2024); repo -613 +/- 2; repeating source, so two epochs are possible. |
| 20220610A:RM | 215 (Ryder2023) | 217 (Ryder2023,Shannon2025,Scott2025,M…) | unknown | The sheet paper is among the repo refs: sheet 215 +/- 2 (Ryder2023); repo 217 +/- 2. |
| 20221027A:SFR_SED | 0.56 (Sharma2024) | 2.551 (Sharma2024) | unknown | Both cite Sharma2024, but the repo's copy of that table (sharma2024_orig.csv) has sfr_100Myr=2.5508; the sheet's 0.56+/-0.16 and its logMstar (9.47 vs 9.937 in the table… |
| 20221029A:SFR_SED | 5.21 (Sharma2024) | 44.93 (Sharma2024) | unknown | Both cite Sharma2024, but sharma2024_orig.csv has 44.9274; the sheet's 5.21+/-5.54 and its logMstar (10.59 vs 11.031) are not from it. The repo errors (0.0001) are unphy… |
| 20180301A:SFR_nebular | 1.930 (Bhandari2022) | 3.244 (computed (repo)) | unknown | Repo 3.24 is computed from its own Halpha flux (1.70e-15) without dust correction; sheet 1.93+/-0.58 (Bhandari2022) is 0.59 of it and the sheet's Halpha flux (3.49e-16,… |
| 20191228A:SFR_nebular | 0.500 (Bhandari2022) | 0.02845 (computed (repo)) | unknown | Same Halpha flux (3.0e-17), but sheet 0.5+/-0.15 is 17.6 times the uncorrected repo value 0.028; a dust correction of A(Halpha)=3.1 mag would be needed (sheet Halpha/Hbe… |

### Priority 3: sheet-side errors, for the sheet maintainers (26)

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
| 20190417A:FRB_position | 294.7666667 59.3319444 | 294.7745496 59.3268967 | different paper | Sheet cites Michilli2023, not among the repo refs; sep 23.23" = 1.45 x the larger semi-major axis; repo ellipse 0.0052 x 0.0049", sheet ellipse 16 x 15". The repo has the EVN (milliarcsecond) positio… |
| 20201124A:FRB_position | 77.014583 26.060475 | 77.01461417 26.06069589 | different paper | Sheet cites Ravi2022, not among the repo refs; sep 0.80" = 0.01 x the larger semi-major axis; repo ellipse 0.0027 x 0.0026", sheet ellipse 55 x 50". The repo has the EVN (milliarcsecond) position. |
| 20220529A:FRB_position | 19.104208 20.632508 | 19.104225000 20.632388889 | possible typo | Sheet decimal degrees disagree with the sheet's own 01:16:25.01 20:37:56.6 by 0.43"; that sexagesimal position matches the repo to 0.06"; repo ellipse 0.3 x 0.3", sheet ellipse 1.39 x 0.64". The shee… |
| 20240114A:FRB_position | 321.9160833 4.3291694 | 321.9159792 4.3293522 | possible typo | Sheet decimal degrees disagree with the sheet's own 21:27:39.835 04:19:45.668 by 0.76"; that sexagesimal position matches the repo to 0.00"; repo ellipse 0.093 x 0.028", sheet ellipse 0.093 x 0.028".… |
| 20240209A:FRB_position | 289.891667 86.065833 | 289.8875000 86.0644444 | possible typo | Sheet decimal degrees disagree with the sheet's own 19:19:33 86:03:52 by 5.10"; that sexagesimal position matches the repo to 0.00"; repo ellipse 2.12 x 1.08", sheet ellipse 2.13 x 1.9". The sheet co… |
| 20180814A:FRB_ellipse | 20 18 90.0 | 20 18 0 | convention | a, b agree; PA differs by 90 deg (sheet 20 18 90.0; repo 20 18 0). prompts/add_frbs.md: Michilli2023 Table 1 has sigma_RA 18", sigma_Dec 20", so PA = 0 (the repo) follows. Same ellipse under another… |
| 20181030A:FRB_ellipse | 460 47 90.0 | 78.1 28.6 90 | convention | Sheet a x cos(Dec) / 1.645 = 78.2 and b / 1.645 = 28.6 = repo: the sheet holds the 90% errors with a in RA coordinate (no cos Dec), the repo 1-sigma on the sky (sheet 460 47 90.0; repo 78.1 28.6 90).… |
| 20190417A:FRB_ellipse | 16 15 0.0 | 0.0052 0.0049 0 | different paper | Sheet cites Michilli2023, not among the repo refs; sheet/repo = 3.08e+03, 3.06e+03 (sheet 16 15 0.0; repo 0.0052 0.0049 0). Follows the position: EVN localisation in the repo, CHIME baseband in the s… |
| 20190611B:FRB_ellipse | 1.164 1.1 90.0 | 1.17 1.117 0 | convention | a, b agree; PA differs by 90 deg (sheet 1.164 1.1 90.0; repo 1.17 1.117 0). Same ellipse under another convention. |
| 20200120E:FRB_ellipse | 0.0012 0.0013 90.0 | 0.0013 0.0012 0 | convention | Same ellipse: a and b are swapped and PA differs by 90 deg (sheet 0.0012 0.0013 90.0; repo 0.0013 0.0012 0). Same ellipse under another convention. |
| 20200906A:FRB_ellipse | 0.51 0.47 -39.0 | 0.51 0.47 39 | convention | a, b agree; PA has the opposite sign (sheet 0.51 0.47 -39.0; repo 0.51 0.47 39). The sheet note says Shannon2025 puts the negative sign on b, not on PA. Same ellipse under another convention. |
| 20201124A:FRB_ellipse | 55 50 -2.0 | 0.0027 0.0026 90 | different paper | Sheet cites Ravi2022, not among the repo refs; sheet/repo = 2.04e+04, 1.92e+04 (sheet 55 50 -2.0; repo 0.0027 0.0026 90). 55 x 50 arcsec does not fit a position quoted to 0.01s; mas entered as arcsec… |
| 20220222C:FRB_ellipse | 0.54 0.55 90.0 | 0.55 0.54 0 | convention | Same ellipse: a and b are swapped and PA differs by 90 deg (sheet 0.54 0.55 90.0; repo 0.55 0.54 0). Same ellipse under another convention. |
| 20220726A:FRB_ellipse | 0.8 0.6 0.0 | 0.8 0.6 90 | convention | a, b agree; PA differs by 90 deg (sheet 0.8 0.6 0.0; repo 0.8 0.6 90). Sheet PA = 0 with a != b may mean "not filled". Same ellipse under another convention. |
| 20221027A:FRB_ellipse | 0.8 0.7 0.0 | 0.8 0.7 90 | convention | a, b agree; PA differs by 90 deg (sheet 0.8 0.7 0.0; repo 0.8 0.7 90). Sheet PA = 0 with a != b may mean "not filled". Same ellipse under another convention. |
| 20221029A:FRB_ellipse | 0.8 0.7 0.0 | 0.8 0.7 90 | convention | a, b agree; PA differs by 90 deg (sheet 0.8 0.7 0.0; repo 0.8 0.7 90). Sheet PA = 0 with a != b may mean "not filled". Same ellipse under another convention. |
| 20190102C:DM | 346.5 | 364.545 | possible typo | Two digits look swapped in the sheet (346.5 vs 364.5): sheet 346.5 +/- 0.3 (Bhandari2020a); repo 364.545 +/- 0.004. |

### Priority 4: nothing to do (143)

| Quantity | Cause | Rows |
|---|---|---|
| host_position | different measurement | 24 |
| host_position | precision | 13 |
| E(B-V) | unknown | 3 |
| z | precision | 3 |
| P_host | convention | 2 |
| offset_ang | follows | 39 |
| offset_ang | precision | 6 |
| Reff | unknown | 9 |
| Reff | different measurement | 2 |
| Reff_kpc | unknown | 5 |
| Reff_kpc | different measurement | 2 |
| lines | convention | 4 |
| FRB_position | precision | 5 |
| FRB_position | different measurement | 3 |
| FRB_ellipse | convention | 5 |
| FRB_ellipse | precision | 2 |
| logMstar | different paper | 6 |
| logMstar | unknown | 1 |
| SFR_SED | different paper | 2 |
| SFR_SED | precision | 1 |
| SFR_SED | unknown | 1 |
| SFR_nebular | different paper | 3 |
| SFR_nebular | convention | 1 |
| SFR_nebular | precision | 1 |

## Checks and decisions

`reconcile_decisions.csv` has 102 rows: 7 with a paper checked, 7 with a verdict and 7 with a decision.

- **Verdicts:** keep sheet 5, neither 2.
- **Decisions:** approve 7.

### PDFs per prompt

The prompts are those of `website/prompts_differences.md`. A row counts for every prompt that handles it. The PDFs are those of the papers cited by either side for the rows of the prompt, in `~/Astronomy/FRB/website/papers`. The repo lists references per FRB or per host, so not every one of them holds the number.

| Prompt | Rows | With a verdict | PDFs there | PDFs missing |
|---|---|---|---|---|
| Priority 1, prompt 1: values that rest on a paper | 5 | 5 | Glowacki2024, Gordon2025, Shannon2025, Sherman2024 | Law2024, Ravi2023a |
| Priority 1, prompt 2: nebular SFR and negative A_V | 2 | 2 | Bhandari2022, Tendulkar2017 | - |
| Priority 2, prompt 1: P_host, Marnoch2026 | 11 | 0 | Marnoch2026 | - |
| Priority 2, prompt 2: P_host, origin of the repo values | 15 | 0 | Bhandari2022, Gordon2023, Marnoch2026, Shannon2025 | Bhandari2020a, CHIME2025, Dial2026, Heintz2020, Mannings2021, Muller2026, Prochaska2019, Rajwade2022 |
| Priority 2, prompt 3: redshifts | 8 | 0 | Gordon2023, Gordon2025, Shannon2025 | Bannister2019, Bhandari2020a, Bhardwaj2021a, CHIME2025, Dong2026, Gordon2024, Heintz2020, Ibik2024, Kirsten2022, Koss2022, Mannings2021, Muller2026, Rajwade2024, Ryder2023, Simha2021a, Springbob2005 |
| Priority 2, prompt 4: host positions | 12 | 0 | Bhandari2022, Gordon2023, Gordon2025, Shannon2025, Sharma2024 | Bhardwaj2021a, Bhardwaj2021b, CHIME2025, Dial2026, Gordon2024, Ibik2024a, Kirsten2022, Law2024, Mahony2018, McKinven2025, Ryder2023, Wang2025b |
| Priority 2, prompt 5: FRB positions and ellipses, ASKAP | 15 | 0 | Glowacki2024, Gordon2023, Scott2025, Shannon2025 | Bhandari2020a, Bhandari2020b, Bhandari2023, Day2020, Day2021, Deller2026, Heintz2020, Marnoch2023, Shannon2023, Woodland2023 |
| Priority 2, prompt 6: FRB positions and ellipses, other telescopes | 15 | 0 | Sharma2024 | Amiri2023, Bhardwaj2024a, CHIME2025, Chime2023, Connor2025, Dong2026, Eftekhari2025, Hewitt2024b, Ibik2024, Li2025, McKinven2025, Rajwade2022, Shah2025, Verdi2026 |
| Priority 2, prompt 7: DM and RM | 16 | 0 | Gordon2023, Gordon2025, Scott2025, Shannon2025, Sharma2024 | Bannister2019, Bhandari2020a, Bhandari2023, Bhardwaj2021a, Connor2025, Day2020, Day2021, Dong2026, Ibik2024b, Jahns-Schindler2026, Kirsten2022, Kumar2021, Li2025, Marcote2020, Michilli2023, Moroianu2026, Muller2026, Ng2024, Nimmo2022, Rajwade2024, Ravi2022, Ryder2023, Verdi2026 |
| Priority 2, prompt 8: line fluxes, SFR and E(B-V) | 14 | 0 | Bhandari2022, Gordon2023, Sharma2024 | Eftekhari2023, Fong2021 |
| Missing data, prompt 1: stellar masses of the DSA hosts | 30 |  | Sharma2024 | - |
| Missing data, prompts 2 and 3: values to ingest from papers | 258 |  | Bhandari2022, Glowacki2024, Gordon2025, Marnoch2026, Tendulkar2017 | Alam2015, AnnaThomas2023, Bhardwaj2021b, Bhardwaj2024a, Bruni2025, Caleb2023, Caleb2025, Chen2025, Cook2025, Dial2026, Dong2026, Eftekhari2023, Eftekhari2025, Heintz2020, Ibik2024, Ibik2024a, Jahns-Schindler2026, Kumar2023, Lee-Waddell2023, Li2025, McKinven2022, McKinven2023, McKinven2025, Muller2026, Ng2024, Panther2023, Pastor-Marazuela2026, Rajwade2022, Rajwade2024, Rao2026, Ravi2023b, Ryder2023, Tian2024, Verdi2026, Wang2025b, Zhang2026 |
| Missing data, prompt 4: values with no usable source | 91 |  | - | - |

81 PDFs are needed in all; 10 are there and 71 are missing.

## Values that only one side has

`reconcile_ingest.csv` has 414 values that only the sheet has and 31 that only the repo has.

| Quantity (sheet only) | find the source first | ingest from paper | ingest from repo table | none | Total |
|---|---|---|---|---|---|
| E(B-V) |  |  |  | 35 | 35 |
| z | 1 | 1 |  |  | 2 |
| is_zphot |  | 1 |  |  | 1 |
| P_host | 1 | 7 |  |  | 8 |
| Reff | 26 |  |  |  | 26 |
| Reff_kpc | 45 |  |  |  | 45 |
| lines | 15 | 126 |  |  | 141 |
| RM |  | 32 |  |  | 32 |
| logMstar |  | 30 | 30 |  | 60 |
| SFR_SED | 3 | 19 |  |  | 22 |
| SFR_nebular |  | 20 |  |  | 20 |
| logZ_gas |  | 22 |  |  | 22 |

- **`ingest from repo table`:** stellar masses of DSA hosts. `Literature/sharma2024_orig.csv` has `logMstar` with errors, but `sharma2024_derived.csv` carries only the total formed mass. Adding the column there fills these without the sheet.
- **`find the source first`:** the sheet gives no usable reference (`?`, blank, a probable typo such as `Sharma2025`), or it is a size, for which the sheet has no reference column.
- **`none`:** E(B-V) for hosts whose JSON has no photometry section; the build fills it.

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
- **Redshift** (`public_hosts.csv`, `FRBs_base.csv`, the two JSONs): no disagreement in value. Missing in some files: 20190614D.
- **P(O|x):** blank in `FRBs_base.csv` for 71 hosts that have `P_Ox` in `public_hosts.csv`; blank in both for 13 (20190614D, 20181030A, 20240203C, 20240312D, 20240525A, 20240615B, 20241027B, 20210603A, 20181220A, 20181223C, 20190418A, 20190425A, 20240318A). Where both are filled they agree.
- **Host position, `public_hosts.csv` against the host JSON:** 20190711A 0.20", 20190102C 0.14", 20191001A 0.12", 20180916B 0.12", 20190608B 0.10", 20190714A 0.07", 20180924B 0.01". These JSONs were built from an older `Coord`; a rebuild fixes them.
- **FRB JSONs against `FRBs_base.csv`:** positions, ellipses, DM, RM and repeater flags all agree. Only the reference codes are old.
- **Old reference codes in the JSONs:** Bhandari2021 (4 in FRB JSON refs, 30 in host JSON *_ref); Connor24 (9 in FRB JSON refs); Eftekhari2024 (1 in FRB JSON refs, 3 in host JSON *_ref); Hewitt2024 (1 in host JSON *_ref); Ibik2024a (2 in FRB JSON refs, 6 in host JSON *_ref); Kirsten2021 (1 in FRB JSON refs); Law2023 (10 in FRB JSON refs); Moroianu2025 (1 in FRB JSON refs, 6 in host JSON *_ref); Muller2025 (4 in host JSON *_ref); Muller25 (3 in FRB JSON refs); Ravi2023 (2 in host JSON *_ref); Shah2024 (1 in FRB JSON refs); Shannon2024 (29 in FRB JSON refs, 78 in host JSON *_ref); Sharma24 (27 in FRB JSON refs); Sherman23 (19 in FRB JSON refs). The CSVs have none.
- **Empty sections in host JSONs:** 36 hosts have no photometry and 57 have no `derived` section.

## Papers

`reconcile_papers.csv` lists 80 papers: 62 are needed for open rows, and the others only for sheet-only values. 28 have a DOI, 44 only a link, 8 neither.

- `n_check_sheet_side`: open rows where the sheet cites this paper for the value.
- `n_check_repo_side`: open rows where the paper is in the repo's list for that FRB or host. The repo does not say which paper holds which number, so this count is an upper limit.
- `n_ingest`: sheet-only values that cite the paper.
- `pdf`: the file name to use in `~/Astronomy/FRB/website/papers/`; `have_pdf` says whether it is there.

The ten papers that settle the most open rows:

| Sheet code | Repo code | DOI or link | Open rows (sheet side) | Open rows (repo side) | Sheet-only values |
|---|---|---|---|---|---|
| Shannon2025 | Shannon2025 | 10.1017/pasa.2025.8 | 7 | 24 | 0 |
| Gordon2023 | Gordon2023 | 10.3847/1538-4357/ace5aa | 0 | 16 | 0 |
| Scott2025 | Scott2025 | https://ui.adsabs.harvard.edu/abs/2025arXiv250517497S/abstract | 0 | 15 | 0 |
| Bhandari2022 | Bhandari2022 | 10.3847/1538-3881/ac3aec | 8 | 5 | 3 |
| Marnoch2026 | - | https://ui.adsabs.harvard.edu/abs/2026arXiv261013062M/abstract | 11 | 0 | 3 |
| Heintz2020 | Heintz2020 | 10.3847/1538-4357/abb6fb | 1 | 7 | 1 |
| Sharma2024 | Sharma2024 | 10.1038/s41586-024-08074-9 | 3 | 4 | 0 |
| Verdi2026 | Verdi2026 | https://ui.adsabs.harvard.edu/abs/2026arXiv260930616V/abstract | 0 | 6 | 15 |
| Amiri2023 | - | https://ui.adsabs.harvard.edu/abs/2024ApJ...969..145C/abstract | 5 | 0 | 0 |
| CHIME2025 | Leung+2025 | https://ui.adsabs.harvard.edu/abs/2025arXiv250211217A/abstract | 3 | 2 | 0 |

## Notes from the run of 2026-12-28

These points come from reading the results; the script does not derive them.

### Repo problems found on the way

- **Negative dust correction in the nebular SFR.** `build_hosts.py` calls `calc_nebular_AV('Ha/Hb')` without `min_AV=0`, so a low Balmer ratio lowers the SFR. Two hosts are affected: 20121102A (A_V = -0.16) and 20200906A (A_V = -1.80).
- **20230718A has `P_Ox` = 0** in `public_hosts.csv`, which looks like a placeholder.
- **Line fluxes of 20121102A.** The repo values are the published ones corrected with A_V = 2.42, a number hard-coded in `old_build_hosts.py`. The current E(B-V) of 0.68 would give a correction about 15% smaller in A_V.
- **Dong2026 FRBs** (20250206A, 20250410E, 20250507A, 20250515A, 20250704A): the repo positions are rounded to whole seconds of RA, the statistical ellipses are far smaller than that rounding, and the systematic terms are 3.7 to 5.1 arcsec. The positions and the meaning of the systematic term should be checked in the paper.
- **Two redshifts changed on 2026-12-23** (commit a7773e2e): 20220610A from 1.016 to 1.017 and 20231230D from 0.506 to 0.505. The sheet still has the earlier values.
- **`Niu2021` and `Niu2022`** are probably one paper under two codes in the repo (20190520B). `Ibik2024b` in the repo may be the sheet's `Ibik2024a`.
- **`FRBs_base.csv` `refs` holds two alias notes** that are not references: `burst:FRB20231204A` and `burst:FRB20231128A`.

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

