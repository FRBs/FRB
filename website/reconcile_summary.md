# The FRB Hosts sheet and the FRB repo: summary of the reconciliation

2027-01-01. Written by hand at the end of the work; no script rewrites this file.

The FRB Hosts Google Sheet (export of 2026-12-28) was compared with the FRB repo, for the 147 FRBs that both have. Each difference was checked against the published paper, and each decision was made by Xavier. The repo is now the source for the website.

- **Part 1** says what changed in the repo.
- **Part 2** says what is still open.
- **Part 3** lists the sheet cells that look wrong, for Tarraneh and Matteo.

The details are in `reconcile_report.md` (the comparison), `reconcile_decisions.csv` and `reconcile_ingest_decisions.csv` (each check and decision), and `link_sheet_and_repo.md` (how a sheet column maps to the repo).

## 1. What changed in the repo

**The comparison now.** 1733 values agree and 263 differ. None of the 263 needs more work: 73 are settled by a decision, 23 are sheet-side errors, and 167 are rounding, a convention, or two valid measurements. 137 values are only in the sheet: 112 are settled and 25 wait for authors (Part 2).

**Decisions.** 148 differences were checked against the papers: the sheet value was taken for 67, the repo value was kept for 53, and for 28 neither was right and a third value went in.

**Values changed in the tables** (since 2026-12-28):

| Quantity | Changes |
|---|---|
| FRB position | 5 FRBs |
| FRB error ellipse | 16 FRBs |
| DM or its error | 16 FRBs |
| RM | 17 new and 4 changed; 84 FRBs have one now |
| Redshift | 7 changed, and 1 new (20230503E, photometric) |
| Host position | 14 hosts |
| P(O\|x) | 35 changed and 4 new; 139 hosts have one now |

**Values added to the host JSONs:**

| Quantity | Hosts before | Hosts now |
|---|---|---|
| Stellar mass | 60 | 118 |
| Any SFR | 80 | 103 |
| Gas metallicity | 22 | 42 |
| Line fluxes | 17 (81 fluxes) | 50 (204 fluxes) |
| Size from Galfit | 19 | 42 |
| Galactic E(B-V) | 113 | 148 |

They come from 34 new literature tables. Each value was read from the published paper. The only exceptions are Dong2026 and Dial2026 (arXiv) and the RM of 20221022A (preprint).

**References.** Every position, redshift, P(O|x), DM and RM now has its own reference, in the tables and in the JSONs. Before, the repo had one list of references per FRB or host.

**Rules that the repo now follows:**
- **Redshift type:** four redshifts are marked photometric, and M81 has an effective one. Before, all were marked spectroscopic.
- **Limits:** an error of 999 marks an upper limit, −998 a lower limit, and −999 a value without an error.
- **Line fluxes** are corrected for the Milky Way only.
- **Nebular SFR:** the build computes it from the line fluxes, and the dust correction from Hα/Hβ is never negative.
- **Sizes** are from Galfit fits only, ours or published.
- **RM of a repeater:** the latest burst.

**All JSONs were rebuilt** from the tables: 236 FRBs and 148 hosts. Each build went to a staging folder and was audited key by key against a list of expected changes before anything was copied into the repo. The tools are `build_expected.py` and `build_audit.py`; `prompts_build.md` explains them.

## 2. What remains open

**Questions for authors.** `questions_to_ask.md` has 12 questions, ready to send. None is sent yet. Three of them hold values back:

| Waits | Values | Question |
|---|---|---|
| The sign of the RMs in Verdi2026, which is opposite to Sherman2024 | 15 RMs. The answer may also change the sign of the 18 Sherman2024 RMs in the repo | 1 |
| Which dust correction the line fluxes of Chen2025 have | 9 line fluxes of 20190520B | 9 |
| The HAWK-I Ks magnitude of 20230526A | Its stellar mass | 3 |

The other nine concern values that are in the repo as published, and may be revised.

**Values from preprints,** to check when the paper is published:
- Dong2026 and Dial2026: all their values.
- Dong2026: the positions of 20250206A, 20250410E, 20250507A, 20250515A and 20250704A are rounded to 1 s and 1″ in the preprint. Their error ellipses in the repo include this rounding, and are temporary.
- The RM of 20221022A (McKinven2025).
- Connor2025 was read as arXiv v2.

**The website.**
- `build_hosts_web.py` still writes the full list of references of an FRB into `DM_ref`, `RM_ref` and `z_ref`. The JSONs now have one reference for each.
- It takes nothing from the sheet yet. `GalID`, `RM_MW` and `RM_MW_err` should come from there.
- To decide: which magnitudes the website shows, and how it shows limits.
- The RM of a repeater varies, and the website should say so.
- `Mtotal` of the DSA hosts is not in a published paper, and should stay off the website.

**FRBs that are not in the repo yet.** The sheet has 25 FRBs without a host in the repo (section 10 of `link_sheet_and_repo.md`). `FRBs_base.csv` has three FRBs with a redshift and no host: 20240807A, 20250106B and 20260608D.

**Small points in the repo:**
- `Niu2021` and `Niu2022` are probably one paper under two codes (20190520B).
- `FRBs_base.csv` has no P(O|x) for 75 hosts that have one in `public_hosts.csv`. The JSONs take it from `public_hosts.csv`.
- Nine hosts have no P(O|x), and seven have no redshift.
- The folder `frb/data/Galaxies/190614` has no row in `public_hosts.csv`.
- `frb/figures/galaxies.py`: `sub_bpt` and `sub_sfms` were not updated for the new limit flags; lower limits are drawn as down arrows.

**Git.** The work is on the branch `web_page_reconcile`. No pull request is open.

**The next sheet export.** Run `python3 website/reconcile_website.py` with the new export. Rows that are already decided keep their status.

## 3. Sheet cells that look wrong

For Tarraneh and Matteo. Each entry was checked in the paper that the sheet cites, unless it says otherwise. "Paper" is the value that I read there. Part A lists errors. Part B lists values that are not wrong, but where the repo has another one on purpose.

### A. Errors

**Names and reference codes**

| Where | Sheet | Note |
|---|---|---|
| 20261031A | `20261031A` in two tabs, `20261031B` in `FRB_observed_parameters` | The title of Uttarkar2026 says 20261031B |
| 20231230A | P_host 0.992 and four line fluxes (Hα, Hβ, [NII], [OIII]) | These are the values of 20231230**D** (Marnoch2026, Muller2026). CHIME2025 has P_host 0.918 for 20231230A |
| 20231007B, `ref_z` | `RAGALADE` | `REGALADE` |
| 20240210A, `ref_J-mag` | `2MASS-XS` | `2MASS-XSC` |
| 20221029A, 20221101B, `ref_Mstar` | `Sharma2025`, `Sharma2026` | `Sharma2024` |
| 20240318A, 20241027B, `ref_P_host` | `TBD` | No reference |
| 20250515A, `ref_y-mag` | `WISE` | WISE has no *y* band |
| `References` tab | Gordon2023, Bannister2019 and Levan2018 are there twice | |

**Host positions**

| FRB | Sheet | What is wrong |
|---|---|---|
| 20220208A | `Dec_deg` 70.05067 | The sexagesimal column has +70:02:31.20, which is 70.042 (31″ away) |
| 20210912A | `Dec_deg` −30.403333; sexagesimal −30:24:20.1 | The two disagree by 8″, and the sexagesimal one is the FRB position |
| 20210410D | `RAJ2000s` 21:44:19.4 | 3.3″ from the sheet's own `RA_deg`, and from `GalID` (J214420.69−791904.8), which is right |
| 20240318A | `RA_deg`, `Dec_deg` | 0.55″ from the sexagesimal columns |
| 20220726A, 20221012A | `RA_deg` | 0.2″ to 0.4″ from the sexagesimal column |
| 20220204A | Host position | A copy of the FRB position. Sharma2024 has 274.22779 +69.72220 |
| 20220610A | Host position (Ryder2023) | This is the position of the burst. The host, G1, is at 23:24:17.573 −33:30:49.725 (Gordon2024) |
| 20230718A | Host position, `ref_coords` AllWISE | It is the H I position of Glowacki2024 |
| 20181030A | Host position | 4″ from the nucleus of NGC 3252; it is near a slit position of Bhardwaj2021b |
| 20181112A, 20220105A, 20230814F | `calc_ang_off` 5.63, 1.80, 0.00 | Computed from sexagesimal columns that disagree with the degrees. The degrees give 0.32, 2.06 and 1.37 |

**FRB positions and ellipses**

| FRB | Sheet | Paper |
|---|---|---|
| 20240209A | `FRB_RA_deg`, `FRB_Dec_deg` | 5.1″ from the sheet's own 19:19:33 +86:03:52, which is right |
| 20240114A | `FRB_RA_deg`, `FRB_Dec_deg` | 0.76″ from the sheet's own sexagesimal position, which is right |
| 20220529A | `FRB_RA_deg`, `FRB_Dec_deg` | 0.43″ from the sheet's own sexagesimal position, which is right |
| 20240208A | Position of arXiv v1 | The published position is 4.8″ away. The ellipse is the new one |
| 20200906A | `FRB_PA` −39 | +39 |
| 20231025B, 20231025C | `FRB_PA` 9.2 and 10.0 | Exchanged: 9.95 and 9.23 |
| 20231226A | 0.53 × 0.49 | 0.51 × 0.48; the sheet value is in no version of the paper |
| 20240209A | `FRB_semi_b` 1.9 | 1.08 |
| 20190608B | 0.4 × 0.38, PA 0 | Day2021: 0.38 (RA) × 0.35 (Dec). The axes are exchanged |
| 20180814A | PA 90 | Michilli2023 has σ(RA) = 18″ and σ(Dec) = 20″, so PA = 0 |
| 20190208A | 0.265 × 0.127, PA 77.6 | These are the axes of a fit to the map, which the paper says is not a confidence ellipse. The error is 0.13″ (1σ) |
| 20200223B | 30 × 30 | The 90% error, rounded. 1σ is 17.5 × 15.3 |
| 20181030A | 460 × 47 | The 90% errors, with the first not on the sky. 1σ on the sky is 78 × 29 |
| 20201124A | 55 × 50, with a position to 0.01 s | Too large for this position. Perhaps milliarcseconds |
| 20220726A, 20221027A, 20221029A | `FRB_PA` 0 with a ≠ b | Probably "not filled" |

**DM and RM**

| FRB | Sheet | Paper |
|---|---|---|
| 20190102C | DM 346.5 | 364.5; two digits are exchanged |
| 20200223B, 20210603A | `err_DM` 7 and 4 | 0.007 and 0.004, from 202.268(7) and 500.147(4) |
| 20180301A | RM −3163 ± 20, `Kumar2023` | That is the RM of the 2018 burst (Price et al. 2019). The latest burst in Kumar2023 has −98 ± 7 |
| 20190520B | RM 20000 | Not a measurement. The latest burst in AnnaThomas2023 has −16358 (+298, −108) |

**Redshift, P_host and E(B-V)**

| FRB | Sheet | Paper |
|---|---|---|
| 20200120E | z 0.00013 | M81 is blueshifted: −0.00013. The repo uses an effective 0.0008, for a distance of 3.5 Mpc |
| 20240119A | z 0.376, spectroscopic | Connor2025, Table 1: 0.370, photometric |
| 20240229A | `is_zphot` n | Connor2025, Table 1: photometric |
| 20190614D | P_host 0.583, `Bhandari2022` | That value is for the other candidate galaxy (B of Law2020) |
| 20210603A | P_host 1.0, `this_work` | In no paper. Cassanelli2024 has a chance probability of 1e-3, which is another quantity |
| 20181030A, 20190425A | P_host 1.0 and 0.79 | Bhardwaj2021b did not run PATH. 0.79 is from Panther2023, for an older localization |
| 20240310A | E(B-V) 0.0622 | 0.0093. IRSA gives 0.0622 at Dec +44.44: the sign of the Dec was lost |
| 20220912A | E(B-V) 0.5311 | IRSA: 0.203 |
| 20221027A | E(B-V) 0.0216 | IRSA: 0.0325 |
| 20230730A | E(B-V) 0.626 | IRSA (Schlafly & Finkbeiner): 0.537. The sheet value looks like the older SFD98 scale |

**Line fluxes** (erg/s/cm²)

| FRB | Sheet | Paper |
|---|---|---|
| 20171020A | Nine fluxes, `Lee-Waddell2023` | Not fluxes: ratios to Hβ = 100, for one H II region (Table 7). `OII_flux` is the 3726 line only |
| 20201124A | Hα, [NII], [SII], `Bhandari2022` | They are from Piro2021 |
| 20220920A | Hβ 9.0e-17, [OIII] 7.5e-17 | These are the values of 20220914A, one row up in Table 5 of Law2024. Right: 3.41e-16 and 1.5e-16 |
| 20221012A | Hβ 1e-18 | 1.00e-16 (Law2024). The error of [OIII] 5007 is also ten times too small |
| 20220610A | [OIII] 5007 2.0e-17 | < 5.3e-17 (Muller2026) |
| 20230708A | Hα 1.42e-16 | 1.402e-16 (Muller2026) |
| 20250206A | [NII] 6548 3e-19 | Not in Dong2026. The paper has [OIII] 5007 = 2.98e-17, which the sheet lacks |
| 20250515A | Error of [NII] 6584, 1e-18 | 9.9e-18 |
| 20220912A | Error of Hα, 5e-19 | 5e-17 |
| 20181030A | Errors of Hα and [OII], 3.89e-15 and 4.12e-15 | Ten times larger |
| Muller2026, 12 hosts | 14 of the 48 fluxes | They are upper limits; the sheet does not mark them |

**Stellar mass, SFR and metallicity**

| FRB | Sheet | Paper |
|---|---|---|
| 20250515A | log M* 9.74 | 9.53 (+0.04, −0.03). 9.74 is the mass formed |
| 20230718A | log M* 8.9 | That is the H I mass. Glowacki2024 gives no stellar mass |
| 20220610A | log M* 10, SFR 0.42 (Ryder2023) | For three galaxies together. The host alone: 9.69 and 1.67 (Gordon2024) |
| 20221022A | Error of log M*, 0.90 | Not in McKinven2025 |
| 20220918A | Nebular SFR 0.009 | < 0.09 |
| 20190303B, 20190502A | Nebular SFR −0.840 and −0.060 | Negative: perhaps logarithms. Not checked in Sun2026 |
| 20240304B | Nebular SFR 0.15 and gas metallicity −0.70 (`Caleb2025`) | The published paper has an SFR from the SED, 0.091 (over 100 Myr), and only a stellar metallicity |
| 20231230D | log Z +0.29 | −0.29 (12 + log(O/H) = 8.4) |
| 20230708A | log Z −0.54 ± 0.15 | The paper gives only a range, 8.0 to 8.3 |
| 20190417A | log Z 0.22 | Moroianu2026: 12 + log(O/H) = 7.95, so −0.74. The earlier value came from a coding error |
| 20240114A | log Z −0.15 | 12 + log(O/H) = 8.5, which is −0.19 for a Sun at 8.69 |
| 20250410E | Error of log Z, 0.26 | +0.15, −0.13. The 0.26 is the next column of the table |
| `SFR-SED` column | 20210603A, 20220912A (from Hα); 20221022A, 20230718A (radio); 20171020A, 20191106C, 20200120E, 20240312D (UV or resolved stars) | Not from an SED fit |

**Sizes**

| FRB | Sheet | Paper |
|---|---|---|
| 20210117A | `Reff_kpc` 3.6 | The label of the scale bar in Fig. 1 of Bhandari2023, which says that the host is not resolved |
| 20240114A | `Reff` 1.6″ and 3.85 kpc | Half of the visible extent in Bruni2025, not a half-light radius |
| 20221012A | Error of `Reff`, 1.2″ | Law2024 gives no error |
| 11 DSA hosts | `Reff` from Law2024, `Reff_kpc` from Sharma2024 (Ravi2023 for 20220319D) | The two are not one size in two units: they differ by factors of 0.8 to 2.6. Law2024 has catalogue radii, Sharma2024 half-light radii |

### B. Not errors, but the repo differs on purpose

**A later or better measurement is in the repo:**

| FRB | Sheet | Repo |
|---|---|---|
| 20190417A, 20201124A | FRB position from CHIME and from Ravi2022 | The EVN position, good to milliarcseconds |
| 20210807D, 20210117A, 20230718A | FRB position and ellipse of the first paper | Shannon2025, the later reduction |
| 20210912A | FRB position of Shannon2025 | Deller2026 |
| 20190714A | Ellipse of Heintz2020 | Day2021 |
| 20230124A, 20230307A, 20230501A, 20230521B | DM of Connor2025, from the real-time search | Verdi2026 |
| 20220717A | DM 637.34, the one that maximises S/N | 634.69, corrected for scattering, from the same paper |
| 20201124A | DM 413.52, a CHIME value quoted by Ravi2022 | 412.0 ± 0.7 (Nimmo2022), the paper of the position |
| 20220207C, 20221012A, 20220319D | log M* of Law2024 (9.91, 10.99) and Ravi2023 (9.93, without a reference) | Sharma2024: 9.95, 10.96 and 10.10, as for the other DSA hosts |
| 20240312D | z 0.0495 (Gordon2025) | 0.04986 ± 0.00002 (Jahns-Schindler2026) |
| 20220610A, 20231230D | z 1.016, 0.506 | 1.017, 0.505 (Muller2026) |
| 34 CRAFT hosts | P_host from several papers | Marnoch2026 for all of them |

**Conventions:**
- **Line fluxes.** The sheet has them as published. The repo corrects them for the Milky Way only. So the repo is higher for 20121102A, 20210410D and 20220717A, whose papers give observed fluxes, and lower for 20181030A, whose paper also corrects for the dust of the host.
- **Nebular SFR.** The repo computes it from the line fluxes. It differs from the published value for 24 hosts.
- **Gas metallicity of the Dong2026 hosts.** The sheet has the value of the SED fit (Table 2). The repo has the one from the lines (Table 3).
- **RM of a repeater.** The repo has the latest burst.

**Problems in the papers themselves,** which the sheet copies correctly. All are in `questions_to_ask.md`:
- **Muller2026:** the 12 nebular SFRs seem to be too low by (1+z)².
- **Verdi2026:** the RMs have the opposite sign to Sherman2024.
- **Dong2026:** log(Zgas) of 20250515A, −1.51, does not fit its lines.
- **Gordon2025:** log M* of 20230526A, 10.73, rests on a Ks magnitude that is 2 mag brighter than the one of VISTA.
