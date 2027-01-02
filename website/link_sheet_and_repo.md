# Mapping between the FRB Hosts sheet and the FRB repo

State of 2027-01-01. It replaces the draft of 2026-10-23.

This document maps each column of the FRB Hosts Google Sheet to where the same quantity lives in the FRB repo (<https://github.com/FRBs/FRB>), and says how to convert one to the other. The mapping was reviewed by Tarraneh and Matteo in December 2026, and the values of the two sides have been compared since. The repo is now the source for the website.

## Where things stand

- **The mapping is agreed.** The reviewers confirmed 104 of the 110 column mappings. The other six are columns that are not compared (section 2).
- **The values are compared.** `reconcile_report.md` has the result for the sheet export of 2026-12-28: 1733 values agree and 263 differ, in 18 quantities of the 147 FRBs that both sides have.
- **Every difference that needed a decision has one.** The decisions are in `reconcile_decisions.csv` and `reconcile_ingest_decisions.csv`.
- **The repo has taken in the sheet values that it lacked,** where a published paper confirms them.
- **`reconcile_summary.md`** says what changed in the repo, what is still open, and which sheet cells look wrong.

The two CSV files of the review are kept as its record: `link_sheet_and_repo.csv` (one row per sheet column) and `link_sheet_refs.csv` (one row per reference code). Their columns with "agreement" numbers are those of October.

## 1. The two sides

**The sheet** (exported as CSV on 2026-12-28). Each tab has a header row, a row of units, and one row per FRB (172 FRBs).

| Tab | Content |
|---|---|
| `FRBhosts` | Host position, E(B-V), z, P_host, morphology, *grizy JHKs* magnitudes, 9 line fluxes, notes |
| `FRB_observed_parameters` | FRB position and error ellipse, DM, DM_MW, DM_halo, RM, RM_MW, offsets, repeater flag, notes |
| `Hosts_derived_parameters` | D_L, scale, log M*, SFR (SED and nebular), gas metallicity, notes |
| `References` | Reference code, ADS link, title |

**The repo.** The FRB name is `FRB20121102A` in the repo and `20121102A` in the sheet (and in the host folder names).

| Source | Path in the repo | Content |
|---|---|---|
| `FRBs_base.csv` | `frb/data/FRBs/` | One row per FRB (236): position, ellipse, DM, RM, z, repeater, P(O\|x), and the references `Coord_ref`, `DM_ref`, `RM_ref` and `refs` |
| FRB JSON | `frb/data/FRBs/FRB<name>.json` | Built from `FRBs_base.csv`. Adds `DMISM` (NE2001) |
| `public_hosts.csv` | `frb/data/Galaxies/` | One row per host (148): position, P(O\|x) and redshift with their references (`Coord_ref`, `P_Ox_ref`, `z_ref`, `z_type`, `z_err`), and the build options |
| Host JSON | `frb/data/Galaxies/<name>/FRB<name>_host.json` | Built from `public_hosts.csv`: `photom`, `redshift`, `path`, `offsets`, `morphology`, `neb_lines`, `derived` |
| Literature tables | `frb/data/Galaxies/Literature/` | Published photometry, line fluxes, derived values and Galfit sizes, 85 tables |
| `all_refs.csv` | `frb/data/Galaxies/Literature/` | The DOI of every reference code in the repo (110 codes), and the order in which the tables are merged |
| Template | `frb/data/Galaxies/frb_host_template.json` | The fields of the website JSON, written by `frb/builds/build_hosts_web.py` |

**How a host JSON is built.** Survey photometry (Pan-STARRS, DECaL, DES, DELVE, SDSS, 2MASS, WISE, VISTA, ...) comes first. The literature tables are merged in, and they win over the surveys. Every magnitude is then corrected for Galactic extinction. Line fluxes, derived values and sizes come from the repo's own pPXF, CIGALE and Galfit runs, and from the literature tables, which win where both exist.

**Which FRBs.**

| Set | FRBs |
|---|---|
| In the sheet and in `public_hosts.csv` | 147 |
| In the sheet only (section 10) | 25 |
| In `public_hosts.csv` only | 1: 20231020A, which has no redshift |
| In `FRBs_base.csv`, not in the sheet | 76; three have a redshift (20240807A, 20250106B, 20260608D) |

## 2. Conventions

| | Sheet | Repo |
|---|---|---|
| No value | empty (a few `999`, `99`, `-99`, `-999` and `?` remain) | missing key |
| Upper limit | not marked | error = `999` |
| Lower limit | not marked | error = `-998` |
| Value without an error | error empty or `0` | error = `-999` |
| Errors | one symmetric error; the larger side of an asymmetric one | `_err`, or `_loerr` and `_uperr` (in linear units for M*, SFR and Z) |
| References | one code per quantity (`ref_...` columns) | per value: `coord_ref`, `z_ref`, `P_Ox_ref`, `DM_ref`, `RM_ref`, `reff_ref`, and a `_ref` key for each literature magnitude, line and derived value. Values from the repo's own fits have none |
| Line fluxes | 1e-17 erg/s/cm², as each paper gives them | erg/s/cm², corrected for the Milky Way only |
| Stellar mass, metallicity | log10 M*/M_sun; log(Z/Z_sun) | linear M*/M_sun; linear Z/Z_sun, with 12 + log(O/H) = 8.69 for the Sun |
| Cosmology | "Planck" | Planck18 (astropy) |
| E(B-V) | Schlafly & Finkbeiner 2011 | the same map, from IRSA (the mean of the region, `meanValue`) |
| Redshift type | `is_zphot` = y or n | `z_type` = `spec`, `phot` or `eff` (M81) |

**Not compared, as agreed with the reviewers:** all magnitudes (the website uses the repo values), `Semiaxis_a/b`, `PosAngle`, `err_RA/Dec`, the literature offsets (`Offset_ang`, `Offset_lin`), `DM_MW`, `DM_halo`, `err_z`, `Mstar_UL`, `SFR-Neb_UL-Dust`, `Gal_ext_corr`, `Lines_Gal_ext_corrected`, and all errors.

**Passed from the sheet to the website,** because the repo has no such value: `GalID`, `RM_MW` and `RM_MW_err`. A host that is not in the sheet gets a name built from its coordinates.

## 3. Tab `FRBhosts`

"Agree" is the number of shared hosts within the tolerance, out of those where both sides have a value (comparison of 2027-01-01).

| Sheet column | Repo | Conversion and notes | Agree |
|---|---|---|---|
| `GalID` | none | Passed through from the sheet | |
| `RA_deg`, `Dec_deg` | host JSON `ra`, `dec` | Within 0.1″. Eight hosts have the HST position of Mannings2021 | 99 / 147 |
| `ref_coords` | host JSON `coord_ref` (`public_hosts.csv` `Coord_ref`) | | |
| `err_RA`, `err_Dec` | host JSON `positional_error` | Only 8 repo hosts have this. Not compared | |
| `calc_ang_off` | host JSON `offsets/ang_best` | The sheet computes this from its own positions, so it follows them. The website shows the repo offset | 108 / 147 |
| `calc_phys_off` | `offsets/physical` | `ang_best` and Planck18. None for a photometric redshift | |
| `E_B-V` | `photom/EBV` | Within 0.01. All 148 repo hosts have it | 138 / 147 |
| `z` | host JSON `redshift/z` = `public_hosts.csv` `z` = `FRBs_base.csv` `z` | Within 1e-4. 141 repo hosts have a redshift | 131 / 141 |
| `ref_z` | `redshift/z_ref` | | |
| `err_z` | `redshift/z_err` | Only three repo hosts have it. Not compared | |
| `is_zphot` | `redshift/z_type` | `phot` for four repo hosts: 20190614D, 20230503E, 20240119A, 20240229A | 139 / 141 |
| `P_host` | host JSON `path/P_Ox` (`public_hosts.csv` `P_Ox`) | Within 0.01. 139 repo hosts have it | 131 / 136 |
| `ref_P_host` | `path/P_Ox_ref` | `FRB_PATH` marks a run of our own | |
| `Semiaxis_a`, `Semiaxis_b`, `PosAngle` | none | Not a Sérsic fit; not compared | |
| `Reff`, `Reff_kpc` | `morphology/reff_ang`, `reff_kpc` | Galfit only: our own fits (19 hosts) and published ones (23 hosts, with `reff_ref`). See section 7 | 8 / 19, 13 / 21 |
| `g-mag` ... `K_s-mag` | `photom/<filter>` | Not compared. See section 5 | |
| `OII_flux` ... `SII6731_flux` | `neb_lines/<line>` | See section 6 | 146 / 168 |
| `Notes_host` | `public_hosts.csv` `Comments` | Free text | |

## 4. Tabs `FRB_observed_parameters` and `Hosts_derived_parameters`

| Sheet column | Repo | Conversion and notes | Agree |
|---|---|---|---|
| `FRB_RA_deg`, `FRB_Dec_deg` | FRB JSON `ra`, `dec` (= `FRBs_base.csv`) | Within 0.1″ | 131 / 147 |
| `ref_FRB_coord` | FRB JSON `coord_ref` | The ellipse comes from the same paper as the position | |
| `FRB_semi_a`, `FRB_semi_b`, `FRB_PA` | FRB JSON `eellipse/a`, `b`, `theta` | Arcsec and degrees east of north, 1σ. Where the repo keeps the statistical and systematic parts apart (8 FRBs), the sheet is compared with their sum in quadrature | 116 / 147 |
| `DM`, `err_DM` | FRB JSON `DM`, `DM_err` | Within 0.5 pc/cm³ | 135 / 147 |
| `ref_DM` | FRB JSON `DM_ref` | | |
| `DM_MW`, `DM_halo` | FRB JSON `DMISM`; none | Not compared. The website gets the repo's `DMISM` (NE2001) | |
| `RM`, `err_RM` | FRB JSON `RM`, `RM_err` | Within 0.5 rad/m². 84 repo FRBs have an RM. For a repeater it is the RM of the latest burst | 72 / 75 |
| `ref_RM` | FRB JSON `RM_ref` | | |
| `RM_MW`, `RM_MW_err` | none | Passed through from the sheet | |
| `Offset_ang`, `Offset_lin` | none | The published offsets. Not compared; the website shows the repo offset | |
| `Repeater` | FRB JSON `repeater` | y/n = true/false | 147 / 147 |
| `D_L_Planck`, `Scale_at_z` | none (computed) | Not compared | |
| `logMstar`, `err_logMstar` | `derived/Mstar`, `Mstar_loerr`, `Mstar_uperr` | log10 of the linear repo value. 118 repo hosts have it | 99 / 107 within 0.05 dex |
| `SFR-SED` | `derived/SFR_SED` | Only an SFR from an SED fit. The sheet column also holds SFRs from photometry, from the radio and from Hα; the repo has these as `SFR_photom`, `SFR_radio` and `SFR_nebular` | 73 / 77 within 5% |
| `SFR_Nebular` | `derived/SFR_nebular` | The repo computes it from Hα (or Hβ) where it has the flux, with a dust correction from Hα/Hβ that is never negative. A published value in a `_derived.csv` table wins | 16 / 40 within 10% |
| `Z-gas_emiss` | `derived/Z_gas` | log10 of the repo value | 31 / 42 within 0.05 dex |
| `Mstar_UL`, `SFR-Neb_UL-Dust` | the error flags of section 2 | Not compared | |
| `Notes_FRB`, `Notes_param` | none | Free text | |

The SFRs from the lines agree least, because the repo computes its own from the fluxes, and the sheet has the published ones.

## 5. Photometry

The magnitudes are not compared, and the website takes them from the repo. What follows explains why a sheet magnitude and a repo magnitude can differ.

**Bands.** The sheet has one value per generic band (*g r i z y J H K_s*). The repo has one value per instrument filter (`GMOS_N_r`, `DECaL_r`, `Pan-STARRS_r`, `VLT_FORS2_R`, `2MASS_j`, ...), often several per band. A sheet magnitude is matched by its reference:
- **A paper** (for example `Gordon2023`): the repo filter in that band whose `_ref` is the same paper.
- **A survey** (`PanSTARRS`, `DES-DR2`, `Legacy Survey`, `SDSS`, `2MASS`): that survey's filter in the repo. Survey values in the repo carry no `_ref`.

**Galactic extinction.** The repo literature tables store **observed** magnitudes. The host JSONs store magnitudes **corrected** for Galactic extinction (Gordon et al. 2023 curve, R_V = 3.1). The sheet follows each paper: for example, observed for Sharma2024, Bassa2017 and Niu2022, and corrected for Gordon2023, Heintz2020, Caleb2023 and Bhandari2023.

Example: 20121102A, Bassa2017 *r*: sheet 25.46, repo literature table 25.46, repo JSON 23.68 (E(B-V) = 0.68).

**Pan-STARRS.** The repo uses the DR2 **Kron** magnitude. Most sheet values are 0.2 to 1 mag fainter, so the sheet probably uses another magnitude.

**Hosts without magnitudes.** 37 repo hosts have no magnitude. Their JSON has only E(B-V).

**Website.** `build_hosts_web.py` writes only an *r* magnitude, from DECaL or else Pan-STARRS, corrected for extinction. Which bands the website should show is still to decide.

## 6. Line fluxes

| Sheet | Repo `neb_lines` | Repo hosts |
|---|---|---|
| `Halpha_flux` | `Halpha` | 47 |
| `Hbeta_flux` | `Hbeta` | 39 |
| `OIII5007_flux` | `[OIII] 5007` | 40 |
| `OIII4959_flux` | `[OIII] 4959` | 4 |
| `NII6583_flux` | `[NII] 6584` | 42 |
| `NII6549_flux` | `[NII] 6548` | 3 |
| `SII6717_flux`, `SII6731_flux` | `[SII] 6716`, `[SII] 6731` | 5, 4 |
| `OII_flux` | `[OII] total` (the sum, for papers that give only that); or `[OII] 3726` + `[OII] 3729` | 1; 6 |

The repo values are in erg/s/cm². Multiply by 1e17 to get the sheet units. 50 repo hosts have line fluxes. A repo value comes from one of two places:
- the repo's own pPXF fit of the spectrum, which is corrected for Galactic extinction before the fit (no `_ref` key);
- a literature nebular table (18 tables), when the line has a `_ref` key. The build copies these values as they are in the table.

**The repo rule: all line fluxes are corrected for the Milky Way, and for nothing else.** Literature tables are therefore stored already corrected. This differs from the photometry, whose tables are stored as observed and corrected by the build. So a table may differ from its paper in two ways:

| Case | Example | What the table holds |
|---|---|---|
| The paper gives observed fluxes | Tendulkar2017 (20121102A), Rajwade2024, Caleb2023 | The published flux, corrected when the table was made |
| The paper also corrects for the dust of the host | Bhardwaj2021b (20181030A) | The published flux with that correction undone |
| The paper corrects for the Milky Way only | Muller2026, Ibik2024, Heintz2020, Fong2021 | The published flux |

So for 20121102A, the sheet (6.52 for Hα, as published) and the repo (26.1) differ **by convention only**.

**Format of a `<paper>_nebular.csv` table.** Each line has a column with its key (for example `Halpha`, `[OII] total`) and one with `_err`, in erg/s/cm². A line without an `_err` column is not read.

| Case | Flux | Error | What the build does |
|---|---|---|---|
| Detection | value | 1σ error | Uses it |
| Not measured | blank (or `-999`) | blank | Skips the line. A flux that pPXF gave for the same line stays; remove it with `Bad_EM_lines` if the flux scales differ |
| No error in the paper | value | blank (or `-999`) | Writes −999, and uses the flux as a detection |
| Upper limit | the 3σ limit | `999` | Computes no `AV_nebular` if Hα or Hβ is a limit. An `SFR_nebular` from a limit gets `SFR_nebular_err` = 999 |

Two columns of `public_hosts.csv` change the SFR from the lines. `Spec_scaled` = `False` makes it a lower limit (−998), unless it is an upper limit. `Skip_SFR_nebular` = `True` leaves it out, for an SFR that the paper calls unreliable. An SFR in a `_derived.csv` table still goes in.

## 7. Morphology

**The repo holds sizes from Galfit fits only:** `reff_ang` (arcsec), `reff_kpc`, and where the fit gives them the Sérsic `n`, `PA` and `b/a`.

| Source | Hosts | Marked by |
|---|---|---|
| Our own Galfit fits | 19 | no `reff_ref` |
| Published Galfit fits: Gordon2025 (20), Bhandari2022, Eftekhari2025, Dial2026 | 23 | `morphology/reff_ref` |

Our own fits come first. Where a paper prints only one of the two units, the build computes the other with the repo redshift and Planck18.

**The sheet's `Reff` and `Reff_kpc`** come from many methods (Galfit, catalogue Kron radii, DESI, Petrosian), and the two columns often come from different papers. The 66 sheet sizes that are not from Galfit were not taken into the repo. `Semiaxis_a/b` and `PosAngle` are not a Sérsic fit and have no counterpart in the repo.

## 8. Reference codes

**The repo uses the sheet's codes, with four-digit years** (for example `Shannon2025`, `Sharma2024`, `Muller2026`, `Connor2025`). Fifteen pairs differ and are kept as a crosswalk, in `reconcile_lib/common.py`:

| Repo code | Sheet code | Why |
|---|---|---|
| `Bhandari2020` | `Bhandari2020a` | |
| `Bhardwaj2021` | `Bhardwaj2021a` | |
| `Bhardwaj2024` | `Bhardwaj2024a` | |
| `Ravi2025` | `Ravi2023a` | The repo has the year of publication |
| `LeeWaddell2023` | `Lee-Waddell2023` | |
| `PastorMarazuela2025` | `Pastor-Marazuela2026` | |
| `Leung+2025`, `Leung2025` | `CHIME2025` | |
| `CHIME2023` | `Chime2023` | |
| `Caleb2026` | `Caleb2025` | The repo has the year of publication |
| `Ng2025` | `Ng2024` | The same |
| `Rao2027` | `Rao2026` | The same |
| `Cassanelli2024` | `Cassanelli2023` | The same |
| `Li2026` | `Li2025` | The same |
| `Springob2005` | `Springbob2005` | Spelling; the sheet has a typo |
| `Abbott2025` | `Cook2025` | The repo has the first author of the published paper |

Other points:
- **DOIs.** Every code has a row in `all_refs.csv` with its DOI, or its arXiv number if it is a preprint. A paper that gives no table has `no_table` in the `Table` column. The test `test_references_have_doi` fails if a code has no row.
- **Folder names.** The `References` column of `public_hosts.csv` also names the folder in `$FRB_GDB` that holds the pPXF, CIGALE and Galfit files of a host. So it can keep an older code (for example `cassanelli2023`, `li2025` or `Niu2021`) when the citation has a newer one.
- **Repo-only codes:** `Ibik2024b` (20190417A) is the sheet's `Ibik2024a`. Not papers: `FRB_PATH` and `Michilli_priv` (P(O|x)), `FRB_IMG` (host centre measured on survey images), `NED`, `TNS`, and `burst:<FRB>` (another burst of the same source).
- **Survey names** in the sheet (`PanSTARRS`, `Legacy Survey`, `DES-DR2`, `2MASS-XSC`, `SkyMapper`) map to repo survey names. The repo has no SkyMapper photometry.
- **Not references:** `?`, `TODO`, `TBD`, `_computed_`, `this_work`, `Photo-z`, `CIGALE`, `NED`, `TNS`.

## 9. Repo quantities that the sheet does not have

These could go on the website later.
- **Host:** `SFR_photom` (23 hosts), `SFR_radio` (2), `Mtotal`, `age_mass`, `Z_stellar`, `lg_sSFR`, `AV_old`, `AV_young`, `AV_nebular`, `f_AGN`, `agn_tau`, `M_r`, `u-r`, `z_SED`, `Mstar_spec`, Sérsic `n`. Also the Mannings2021 local quantities (`UV_SB`, `IR_SB`, `SSFR`, `SMStar`, `UVff`, `IRff`, `IRfe`). `Mtotal` of the DSA hosts is not in a published paper and should stay off the website.
- **FRB:** fluence, pulse width and scattering (9 FRBs), the systematic part of the error ellipse and its confidence level.
- **Values that only the repo has, among the compared quantities:** 95, for example 44 Galfit sizes, 23 line fluxes and 13 nebular SFRs.

**The template.** `frb_host_template.json` has 39 fields; each one is in the `template_key` column of the CSV. Three points in `build_hosts_web.py` are still open:
- It writes the full FRB `refs` list into `DM_ref`, `RM_ref` and `z_ref`. The FRB and host JSONs now have a reference for each of these (`DM_ref`, `RM_ref`, `redshift/z_ref`), and also `coord_ref` and `path/P_Ox_ref`.
- `P_cc` and `offset_ref` have no source in the repo.
- It takes nothing from the sheet yet (`GalID`, `RM_MW`).

## 10. FRBs only in the sheet (25)

These FRBs have a row in the sheet but no host in the repo. They wait until the website work is done. "Derived" counts M*, SFR (SED), SFR (nebular) and Z_gas; "ph" marks a photometric z.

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

**What the repo needs for a new host:**
1. **`FRBs_base.csv`:** a row with the FRB position, error ellipse, DM, z, `repeater`, `telescope`, `refs` and P(O|x), and the references `Coord_ref`, `DM_ref` and, with an RM, `RM_ref`. The FRB JSON is then built with `frb_build FRBs`.
2. **`public_hosts.csv`:** a row with the host `Coord`, `P_Ox`, `z`, `Projects` and `References`, and the references `Coord_ref`, `P_Ox_ref`, `z_ref` and `z_type`. The build stops if one is missing. If we have the data, also `Spectrum` (pPXF), `Galfit_filter` and `CIGALE_photom`.
3. **Literature tables** in `frb/data/Galaxies/Literature/`, one per paper and kind (`<paper>_photom.csv`, `<paper>_nebular.csv`, `<paper>_derived.csv`, `<paper>_morphology.csv`), each listed with its DOI in `all_refs.csv`. Photometry goes in **as observed**, line fluxes **corrected for the Milky Way only**, derived values as published, and sizes only from Galfit.
4. **`all_refs.csv`:** a row for every new reference code, also when the paper has no table (`no_table`).
5. **Survey photometry** does not need entering: the build queries the surveys.
6. `frb_build Hosts` then writes the host JSON. Build into a staging folder, and check the result with `build_audit.py` (see `prompts_build.md`).

**Every value is read from the published paper before it goes in.** The sheet says where to look.

## 11. The questions of the October draft

| Question | Outcome |
|---|---|
| Q1. Sentinels | The sheet has blanked almost all of them. The few that remain are read as "no value" |
| Q2. Errors | The sheet keeps the larger side. Errors are not compared; the website takes them from the repo |
| Q3, Q4. Magnitude convention, Pan-STARRS | Not needed: the magnitudes are not compared |
| Q5. FRB error ellipse | Compared with the total (statistical and systematic) 1σ ellipse of the repo. `FRB_PA` = 0 is read as a circle |
| Q6. Morphology | `Semiaxis_a/b` and `PosAngle` are not compared. Sizes: section 7 |
| Q7. Line fluxes | The sheet has them as published. Differences that the Galactic extinction explains are marked as convention |
| Q8. Flags | Not compared |
| Q9. Photometric redshifts | 20240304A is spectroscopic on both sides. 20240119A and 20240229A are photometric in Connor2025, and the sheet has them as spectroscopic |
| Q10. Offsets | The website shows the repo offset |
| Q11. Sheet-only FRBs | Deferred (section 10) |
