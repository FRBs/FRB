# FRB and host data audit (December 2026)

Every FRB JSON (183) and host JSON (104) in `frb/data` was checked against the literature, and the errors found were corrected in the source tables. The JSONs were then regenerated.

**Reference rule.** A value is checked against the *survey paper that reports the host association* (the one giving PATH / P(O|x)), not against later compilation tables, which sometimes disagree with it. The survey papers are [Shannon+25](https://doi.org/10.1017/pasa.2025.8), [Leung+25](https://doi.org/10.3847/1538-4365/addbda), [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9), [Connor+25](https://doi.org/10.1038/s41550-025-02566-y), [Law+24](https://doi.org/10.3847/1538-4357/ad3736), [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) and a few single-FRB papers. FRB coordinates come from the papers that report the host follow-up. RMs come from [Scott+25](https://doi.org/10.1017/pasa.2025.10103).

## Summary

| Change | FRBs |
|---|---|
| DM corrected | 21 |
| FRB position or localization ellipse corrected | 12 |
| Host position corrected | 1 |
| Redshift corrected | 4 |
| P(O\|x) corrected or added (`public_hosts.csv`, `FRBs_base.csv`) | 4 |
| RM added or replaced (Scott+25) | 33 |
| FRBs added | 53 (section 4) |
| Host JSONs added | 44 (section 4) |

For the existing hosts, photometry, stellar masses and the other CIGALE/pPXF/galfit products are untouched; no key was added to or removed from any existing host JSON. The new hosts (section 4) carry only literature photometry and derived quantities.

## 1. Corrections

Grouped by quantity. Positions are J2000 (ICRS); DMs are in pc cm⁻³.

| FRB | Quantity | Old | New | Source | Note |
|---|---|---|---|---|---|
| 20190611B | DM | 332.63 ± 0.04 | 322.2 ± 0.2 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) | Old value was the Day+20 DM |
| 20231223C | DM | 179.542175 ± 0 | 165.8 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20190303A | DM | 222 ± 0 | 221.0 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20191106C | DM | 332.4 ± 0 | 331.6 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20230203A | DM | 417.302 ± 0 | 420.1 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20230222A | DM | 708.442 ± 0 | 706.1 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20230703A | DM | 290.745 ± 0 | 291.3 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20231005A | DM | 188.842789 ± 0 | 189.4 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20231202A | DM | 437.128601 ± 0 | 437.7 ± 0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) |  |
| 20190608B | DM | 340.05 ± 0.6 | 339.5 ± 0.5 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) | Old value was the Day+20 fit |
| 20190711A | DM | 587.9 ± 1 | 594.6 ± 0.5 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) | Old value ≈ structure-optimised DM of Scott+25 (587.7) |
| 20190714A | DM | 504.13 ± 0.1 | 504.7 ± 0.3 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20210117A | DM | 728.95 ± 0.1 | 730.0 ± 1 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20211203C | DM | 635 ± 1 | 636.2 ± 0.4 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20211212A | DM | 209 ± 1 | 206.0 ± 5 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20220105A | DM | 580 ± 1 | 583.0 ± 2 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20221012A | DM | 442.2 | 441.08 | [Law+24](https://doi.org/10.3847/1538-4357/ad3736) |  |
| 20210807D | DM | 251.3 ± 1 | 251.9 ± 0.2 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20210807D | FRB position | 19:56:53.14 −00:45:44.50 | 19:56:53.07 −00:45:44.10 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20220726A | FRB position | 04:55:46.93 +69:55:46.30 | 04:55:46.96 +69:55:44.80 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) |  |
| 20221101B | FRB position | 22:48:51.79 +70:40:53.40 | 22:48:51.89 +70:40:52.20 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) |  |
| 20221116A | FRB position | 01:24:50.63 +72:39:13.50 | 01:24:50.45 +72:39:14.10 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) |  |
| 20230307A | FRB position | 11:51:07.58 +71:41:42.47 | 11:51:07.52 +71:41:44.30 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) |  |
| 20231230D | FRB position | 07:55:02.59 +08:30:50.77 | 07:55:02.63 +08:30:51.80 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) | Host position had been entered as the FRB position |
| 20240117B | FRB position | 03:35:30.60 −15:51:08.30 | 03:35:30.69 −15:51:07.60 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) | Host position had been entered as the FRB position |
| 20240208A | FRB position | 10:36:55.02 +00:57:11.41 | 10:36:55.02 −00:57:11.40 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) | Dec sign error (1.9° off) |
| 20200120E | FRB position | 09:57:54.68 +68:49:08.00 | 09:57:54.70 +68:49:00.85 | [Kirsten+22](https://doi.org/10.1038/s41586-021-04354-w) | EVN position; Dec had `00.8` typed as `08.0`. Error ellipse 0.4″ → 1.3 mas. Host (M81) unchanged |
| 20220610A | z | 1.016 | 1.017 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) |  |
| 20231230D | z | 0.506 | 0.505 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) |  |
| 20240117B | z | 0.644 | 0.643 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) |  |
| 20240201A | Host position | 09:59:37.72 +14:05:14.10 | 09:59:37.48 +14:05:19.40 | [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) | Old (Shannon+25 PATH table) position is on blank sky, 6″ from the galaxy centre |
| 20181112A | P(O|x) | 0.886 | 0.927 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20190611B | P(O|x) | 0.805 | 0.980 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) |  |
| 20171020A | FRB localization | 22:15:18.55 −19:40:11.2, 600″ circle | 22:14:32 −19:48:54, ellipse 1008″ × 720″, PA 35° | [Lee-Waddell+23](https://doi.org/10.1017/pasa.2023.27) | Revised 68% region (0.28° × 0.20°). `LeeWaddell2023` added to `refs`; host P(O\|x) 0 → 0.9845 from the same paper. The host (Mahony+18 position) now lies 1109″ from the centre, just outside the semi-major axis |
| 20210410D | DM | 575.0 ± 1 | 578.78 ± 2 | [Caleb+23](https://doi.org/10.1093/mnras/stad1839) |  |
| 20190520B | DM | 1210.3 ± 0.8 | 1204.7 ± 4.0 | [Niu+22](https://doi.org/10.1038/s41586-022-04755-5) |  |
| 20240114A | z | 0.130287 | 0.1306 ± 0.0002 | [Chen+25](https://doi.org/10.3847/2041-8213/adadfd) | FRB table, `public_hosts.csv` and host JSON |
| 20190614D | DM | 959 ± 1 | 959.2 ± 5 | [Law+20](https://doi.org/10.3847/1538-4357/aba4ac) | Value and error as printed in the paper's Table 1 |
| 20230216A | DM | 828.289 | 828.0 | Verdi+26 (Connor+25 prints the same) | The old value is in no paper. `Verdi2026` added to `refs` |
| 20231230D | FRB ellipse | 0.689″ × 0.446″, PA 0° | 0.71″ × 0.44″, PA 90° | [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) | Total ellipse (statistical + astrometric tie), as for the other Gordon+25 FRBs. `Gordon2025` added as first ref (Muller+25 defers to it for the localization) |
| 20240117B | FRB ellipse | 0.697″ × 0.472″, PA 0° | 1.29″ × 0.73″, PA 90° | [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) | As above. The old ellipse is in neither Gordon+25 nor Muller+25. Host offset uncertainty rebuilt: 0.52″ → 0.95″ |
| 20201124A | FRB position, ellipse | 05:08:03.5077 +26:03:38.504, 4 × 4 mas | 05:08:03.5074 +26:03:38.5052, 2.7 × 2.6 mas, PA 90° | [Nimmo+22](https://doi.org/10.3847/2041-8213/ac540f) | EVN. Old position was the Marcote+21 ATel (14603). Taken from the journal PDF: the arXiv version has a different combined-image position and errors (05:08:03.5073 ± 4.5 mas, +26:03:38.5049 ± 3.6 mas). `telescope` MeerKAT → EVN; `Nimmo2022` added to `refs`. Host offset becomes 0.706″ (journal: 710 ± 30 mas) |
| 20190208A | FRB ellipse | 0.26″ × 0.26″ | 0.13″ × 0.13″ | [Hewitt+24](https://doi.org/10.3847/2041-8213/ad8ce1) | The paper quotes ±260 mas as a conservative 2σ contour; the repository stores 68% (`cl = 68`), so the linear size was halved |
| 20221203A | DM, refs | 602.25, `Connor24` | 602.34 ± 0.04, `Ocker2026` | [Ocker+26](https://arxiv.org/abs/2611.28250) | Kept, not removed: the same position and DM appear for "20221203B/A" in the CHIME/DSA-110 co-detection paper. Reference corrected from the unpublished `Connor24` entry |

The source paper was appended to `refs` in `FRBs_base.csv` where it was missing. Where Shannon+25 quotes a DM uncertainty, it replaces `DM_err`.

## 2. Rotation measures

RMs from [Scott+25](https://doi.org/10.1017/pasa.2025.10103) for every CRAFT FRB in that paper that is in the repository (33 FRBs). `Scott2025` was added to `refs`. Scott+25 calls 20191228A "20191228B". Units are rad m⁻².

| FRB | Old | New | FRB | Old | New |
|---|---|---|---|---|---|
| 20180924B | 22 ± 2 | 17.3 ± 0.8 | 20220610A | 215 ± 2 | 217 ± 2 |
| 20190102C | -105 ± 1 | -106.1 ± 0.9 | 20220725A | — | -26.3 ± 0.7 |
| 20190608B | 353 ± 2 | 353 ± 1 | 20220918A | — | 559 ± 23 |
| 20190611B | 20 ± 4 | 17 ± 3 | 20221106A | — | 444 ± 1 |
| 20190711A | 9 ± 2 | 4 ± 1 | 20230526A | — | 613 ± 2 |
| 20191001A | 55.5 ± 0.9 | 51.1 ± 0.4 | 20230708A | — | -7.5 ± 0.4 |
| 20191228A | — | 11.9 ± 0.9 | 20230718A | — | 243.1 ± 0.6 |
| 20200430A | — | 195.3 ± 0.7 | 20230731A | — | 268 ± 5 |
| 20200906A | — | 75.47 ± 0.08 | 20230902A | — | 164.8 ± 0.2 |
| 20210117A | — | -45.8 ± 0.7 | 20231226A | — | 428.4 ± 0.3 |
| 20210320C | — | 288.8 ± 0.2 | 20240201A | — | 1275 ± 0.4 |
| 20210912A | — | 6 ± 0.5 | 20240208A | — | -73.7 ± 1.4 |
| 20211127I | — | -67 ± 1 | 20240210A | — | -325 ± 1 |
| 20211203C | — | 34.3 ± 1.2 | 20240304A | — | 489.7 ± 0.8 |
| 20211212A | — | 21 ± 7 | 20240310A | — | -1709.2 ± 1.1 |
| 20220105A | — | -1312 ± 8 | 20240318A | — | -48.5 ± 0.3 |
| 20220501C | — | 35.5 ± 0.3 |  |  |  |

Scattering times were not changed: `FRB_pulses.csv` contains none of the Scott+25 FRBs.

## 3. Derived quantities that changed

These follow from the corrections above and were recomputed, not edited.

| FRB | Quantity | Old | New |
|---|---|---|---|
| 20240208A | DM_ISM (NE2001) | 37.63 | 38.39 |
| 20200120E | FRB–host offset | 1169.84″ (20.1 kpc) | 1175.36″ (20.2 kpc) |
| 20210807D | FRB–host offset | 4.99″ (11.9 kpc) | 3.86″ (9.2 kpc) |
| 20220726A | FRB–host offset | 3.03″ (15.8 kpc) | 1.63″ (8.5 kpc) |
| 20221101B | FRB–host offset | 3.73″ (14.6 kpc) | 2.65″ (10.4 kpc) |
| 20221116A | FRB–host offset | 4.72″ (20.5 kpc) | 4.33″ (18.8 kpc) |
| 20230307A | FRB–host offset | 1.20″ (5.1 kpc) | 1.89″ (8.1 kpc) |
| 20231230D | FRB–host offset | 0.36″ (2.3 kpc) | 1.52″ (9.6 kpc) |
| 20240117B | FRB–host offset | 0.06″ (0.4 kpc) | 1.49″ (10.6 kpc) |
| 20240201A | FRB–host offset | 6.08″ (5.3 kpc) | 3.33″ (2.9 kpc) |
| 20171020A | FRB–host offset | 313″ (57.7 kpc) | 1109″ (204 kpc) |

## 4. New FRBs and hosts

**Rule.** An FRB gets a row in `FRBs_base.csv` and a JSON whenever a paper gives a position and DM. A host JSON (a row in `public_hosts.csv`) is created only if the paper identifies a host with a position, either P(O|x) > 0.9 or a spectroscopic host in the discovery paper. FRBs without such a host are FRB-only. All new host JSONs were built with `--options skip_surveys`, so they hold only the literature photometry and derived quantities listed below; rerun `frb_build Hosts` with network access to add DECaLS/Pan-STARRS/WISE photometry. Redshifts are spectroscopic except where stated; z is left blank when the paper has none.

| Source | New FRBs (host JSON created) | New FRBs, FRB-only | Hosts added for existing FRBs | Literature table |
|---|---|---|---|---|
| [Deller+26](https://arxiv.org/abs/2612.26082) (JWST, ASKAP) | none new: 20210912A position/ellipse revised to 23:23:10.420 −30:24:19.65, 0.31″ × 0.30″, P(O\|x) = 0.987 | | 20210912A (no spectroscopic z; z left blank) | `deller2026_photom.csv` (JWST F200W 29.60 ± 0.40, F322W2 29.16 ± 0.25 AB), `deller2026_derived.csv` (Prospector: log M\* = 7.24 +0.38/−0.51, SFR = 0.004 +0.013/−0.003 M☉/yr) |
| [Pastor-Marazuela+25](https://doi.org/10.1093/mnras/staf2144) (MeerKAT) | 20220222C, 20220224C, 20230125D, 20230503E, 20230613A, 20230814F, 20230907D, 20231020B | 20230306F, 20230413C, 20230827E, 20231007C, 20231010A, 20231204B, 20231210F | | `pastormarazuela2025_photom.csv` (DESI-DR10 griz, WISE W1–W4), `pastormarazuela2025_derived.csv` (CIGALE M\*, SFR; upper limits omitted) |
| [Driessen+24](https://doi.org/10.1093/mnras/stad3329) | | 20210405I (z = 0.066) | | |
| [Pastor-Marazuela+25b](https://doi.org/10.1093/mnras/staf793) | | 20240619D (repeater; DM from DM_phase on burst U3) | | |
| [Verdi+26](https://arxiv.org/abs/2609.30616) (DSA-110) | | 20230913G, 20240104A, 20240203D, 20240224A (positions, z, DM; hosts were imaged but no host coordinates are published) | | |
| [Ocker+26](https://arxiv.org/abs/2611.28250) (CHIME × DSA-110) | | 20230325C (no z), 20240122E (no z) | | |
| [Connor+25](https://doi.org/10.1038/s41550-025-02566-y) (DSA-110) | | | 20220831A, 20230521B, 20230814A, 20231220A, 20240119A, 20240123A, 20240213A, 20240215A, 20240229A (z, host position, P(O\|x)) | |
| [Leung+25](https://doi.org/10.3847/1538-4365/addbda) (CHIME) | | | 20231007B, 20231025C, 20231202A (no z) | |
| [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) (CRAFT) | 20240203C, 20240312D, 20240525A, 20240615B, 20241027B | | | |
| [Dong+26](https://arxiv.org/abs/2609.28629) and [doi:10.3847/2041-8213/aec554](https://doi.org/10.3847/2041-8213/aec554) (CHIME Outriggers) | 20250227A, 20250316A | | | |
| [Cassanelli+23](https://doi.org/10.1038/s41550-024-02357-x) (CHIME + TONE VLBI) | 20210603A (z 0.1772) | | | `cassanelli2023_derived.csv` (log M\* = 10.93 ± 0.04) |
| [Bhardwaj+24](https://doi.org/10.3847/2041-8213/ad64d1) (CHIME baseband) | 20181220A, 20181223C, 20190418A, 20190425A | | | `bhardwaj2024_derived.csv` |
| [McKinven+25](https://arxiv.org/abs/2402.09304) (CHIME) | 20221022A (MCG+14-02-011) | | | |
| [Li+25](https://doi.org/10.1126/science.adq3225) (CHIME) | 20220529A (repeater) | | | `li2025_derived.csv` |
| [Rajwade+24](https://doi.org/10.1093/mnras/stae1652) (MeerTRAP) | 20220717A | 20220905A (crowded field, no host) | | |
| [Hanmer+25](https://doi.org/10.1093/mnras/staf289) (MeerTRAP) | | 20230808F (z = 0.3472; two-galaxy pair, PATH 0.59 / 0.37, no single host) | | |
| [Shannon+24](https://doi.org/10.1017/pasa.2025.8) (CRAFT ICS) | | 20210407E (DM 1785) | | |
| [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) (second use) | | | 20240318A (z 0.112 and host position added to the existing FRB) | |
| [Dial+26b](https://arxiv.org/abs/2609.21177) (CRAFT HTR2) | | 20240807A (z 0.2098), 20250106B (z 0.3475), 20260110C (no z), 20260608D (z 0.113); no host positions published | | |
| [Dial+26](https://arxiv.org/abs/2607.00505) (ASKAP) | 20250613A (repeater, z 0.0987, P = 0.954) | | | `dial2026_derived.csv` |
| [Caleb+26](https://doi.org/10.1126/science.adz2675) (MeerTRAP, JWST) | 20240304B (z 2.148, P = 0.975) | | | `caleb2026_photom.csv`, `caleb2026_derived.csv` |
| [Glowacki+26](https://doi.org/10.1017/pasa.2026.10262) (CRACO) | | 20251019A (hostless: P(U\|x) = 0.99, J > 24.4) | | |

The new `Literature` tables are listed in `all_refs.csv`. Notes on individual entries:

- **Bhardwaj+24 hosts carry no PATH value.** The paper declines to use PATH and reports chance-coincidence probabilities instead (P_cc 3e-4 to 0.08, one host per localization region), so `P(O|x)` is left blank for these four hosts. They are therefore excluded from any `P_Ox > 0.8` cut. Positions are the 1σ baseband ellipses (RA/Dec σ of 12-34″); host JSON offsets are 28-45″ for that reason. Stellar masses and SFRs are the paper's Prospector values.
- **20220717A.** The FRB position is the published table value (19:33:13.0 -19:17:15.8 ± 0.9″). The paper quotes a 0.6″ offset to the host (PSO J293.3038-19.2876), the JSON gives 1.3″; the TNS entry (19:33:12.92 -19:17:15.30) is closer to the host. Not changed.
- **20230808F** has a spectroscopic z but two candidate hosts at the same redshift (PATH 0.59 and 0.37), so it is FRB-only.
- **20220529A** ellipse (0.3″) and DM (249.4) are from Li+25 Table 1; the host is the Li+25 PATH association (P = 0.999).
- **CRAFT HTR2 (Dial+26b).** The redshifts of 20240807A and 20250106B carry "in prep" footnotes in the paper (Wang et al.; Gordon et al.), so they are not yet backed by a host paper. No host position or P(O|x) is given, so these are FRB-only. 20260110C is the name used in the paper and is not in TNS (no FRB 202601xx/202602xx record exists); the FLIMFLAM watchlist calls it 20260110A. The 20240807A position is the paper's (1.8″ from the TNS entry).
- **20260608D** is called 20260608A in the FLIMFLAM tracker (same position and z; the tracker DM of 327 should be 331.05). Like 20260110C it is not in TNS. Observed RMs from the HTR2 polarisation table were added for 20250106B, 20260110C and 20260608D.
- **20240304B** DM is the scattering-corrected value (2458.20), fluence and RM are from Caleb+26 Table 1; the host is the 97.5% PATH candidate in NIRCam F200W; photometry and the FAST++ stellar mass are the paper's.
- **20250613A** is a repeater (two bursts in Dial+26; CRAFT HTR2 lists 20251026B at the same position, a later burst of this repeater, so no separate FRB was added). 20251019A: 1σ matched-filter ellipse, DM as quoted in the text (1277, no error).
- **20230814A / 20230814B.** TNS has two records: 20230814A (DSA-110, 22:23:53.900 +73:01:33.30, DM 696.35) and 20230814B (3.4° position, DM 696.41, 0.3 s earlier in time, i.e. the same burst reported with the beam-level position). The repository FRB is the TNS A record. Connor+25 (host table) calls the source 20230814A; Verdi+26 and Ocker+26 call it 20230814B/"C/B". The entry keeps the name 20230814A and gets the Connor+25 host (z = 0.553, P(O|x) = 0.99); Verdi+26 gives z = 0.5535. No separate 20230814B entry was created.
- **20221203A** is kept (see section 1).
- **Leung+25 burst names.** Leung+25 lists 20231128A and 20231204A as bursts of the known repeaters 20191106C and 20190303A (same position, z and DM). The repository already has them under the repeater names (`refs` contains `burst:FRB20231128A` / `burst:FRB20231204A`), so they were not added again.
- **DSA-110 positions vs TNS.** Several DSA-110 TNS records carry only a ±3.4° beam-level placeholder position (20221203A, 20220726A, 20230712A, and the 20230814B record). Use the refined localizations in the papers, not TNS. Every source in the co-detection table of [Ocker+26](https://arxiv.org/abs/2611.28250) was cross-matched with the repository. All refined positions agree with it to < 0.2″ with identical error ellipses (20220207C, 20220310F, 20220506D, 20221113A, 20221203A, 20230307A, 20230325C, 20230814A, 20230913G, 20240122E, 20240203D, 20240229A, 20220319D). The two exceptions are in the paper, not the repository; see section 7.
- **Verdi+26 vs repository.** Only 20220204A (z 0.4000 vs 0.4012) and 20221012A (DM 442.20 vs 441.08) differ; the repository follows the association papers (Sharma+24, Law+24), so nothing was changed.
- **MeerKAT hosts.** P(O|x) > 0.9 hosts only; 20230827E (0.008), 20231010A (0.52) and 20231210F (0.81) are FRB-only. 20230306F, 20230413C, 20231007C and 20231204B have arcminute SeeKAT localizations (ellipse axes of 50–68″). The 68% semi-axes in `ee_a`/`ee_b` are the quoted RA/Dec errors, with θ = 90° when RA is the larger error and 0° otherwise.
- **CRAFT (Gordon+25).** FRB and host positions and 68% ellipses (a_Total, b_Total) are from Gordon+25; z from the same paper and the CRAFT table of [arXiv:2610.13062](https://arxiv.org/abs/2610.13062). DMs come from TNS (20240203C: 454, 20240312D: 330, 20240615B: 200.96; no uncertainty) or the CRAFT burst table of [arXiv:2609.21177](https://arxiv.org/abs/2609.21177) (20240525A: 491.23, 20241027B: 323.00).
- **Outriggers.** 20250227A and 20250316A are the two with a published FRB position (Dong+26 / arXiv:2610.07325) and DM (Dong+26 Table 3). All five further new dwarf-host FRBs in Dong+26 (20250206A, 20250410E, 20250507A, 20250515A, 20250704A) are included, with P(O|x), spectroscopic or photometric z as given in the paper (z not independently verified), DM and RM from its Table 3, and host positions from its photometry table. Their FRB positions are rounded to 1 s / 1″ in the paper (the CHIME/FRB Outriggers catalogue is in prep), so the RA rounding is carried as a circular 68% systematic ellipse of 3.7-5.1″ (`ee_a_sys = ee_b_sys`, 0.34 × 15″ × cos Dec); host offsets are therefore good only to a few arcsec (20250515A is 10″ from its host centre, a large bright galaxy). Replace the positions when the catalogue appears.
- Host P(O|x) for CRAFT/Cassanelli hosts is blank (not reported with PATH).

## 5. Files and how they were regenerated

| File | Change |
|---|---|
| `frb/data/FRBs/FRBs_base.csv` | DM, position, z, RM and refs corrections above; 53 rows appended (section 4) |
| `frb/data/Galaxies/public_hosts.csv` | 44 hosts appended (section 4); 20240201A host coordinate; 20171020A and 20240114A P(O\|x)/z; z for 20220610A, 20231230D, 20240117B; P(O\|x) for 20181112A, 20190611B |
| `frb/data/Galaxies/Literature/shannon2024_photom.csv` | 20240201A coordinate moved with the host. Literature photometry is matched to the host within 1″, so without this the host loses its VLT photometry. Magnitudes unchanged |
| `frb/data/FRBs/FRB*.json` (67 changed, 53 new) | `frb_build FRBs --frb <names>` |
| `frb/data/Galaxies/<FRB>/FRB<FRB>_host.json` (44 new) | `frb_build Hosts --frb <name> --options skip_surveys` |
| `frb/data/Galaxies/Literature/` | new `deller2026_photom.csv`, `deller2026_derived.csv`, `pastormarazuela2025_photom.csv`, `pastormarazuela2025_derived.csv`, `cassanelli2023_derived.csv`, `bhardwaj2024_derived.csv`, `li2025_derived.csv`, `dial2026_derived.csv`, `caleb2026_photom.csv`, `caleb2026_derived.csv`, each added to `all_refs.csv` |
| `Galaxies/20240201A/FRB20240201A_host.json` | `frb_build Hosts --frb 20240201A --options skip_surveys` |
| 12 other host JSONs | only `ra_FRB`, `dec_FRB`, `offsets` and (for the three z changes) the `redshift` block were refreshed through `FRBHost.from_dict` |

**Decision: no blanket `frb_build Hosts` rebuild.** It re-queries the public surveys, so it would change data this audit did not touch. In a test rebuild with unmodified inputs it failed for 20200120E (galfit file missing from `$FRB_GDB`) and 20240117B/20240201A (NOIRLab Data Lab "too many clients"), and for 20231230D it silently dropped the SDSS photometry. A targeted rebuild of the affected hosts (above) was used instead.

Every existing FRB and host JSON was diffed against the previous commit; only the fields listed here changed. `test_frb`, `test_frbhosts`, `test_offset`, `test_dmism`, `test_frbrm` and `test_galaxies` pass.

## 6. Checked but not changed

- **20220204A host position.** Sharma+24 (Supplementary Table 1) gives a host position identical to the FRB position; so does 20221219A. The repository host is 0.12″ from the only Pan-STARRS galaxy within 5″ of the FRB and matches the published cutout, so the paper is wrong here, not the repository. **Decision: the repository host position is left as is.** The R.A./Dec. axis labels of Sharma+24 Supplementary Fig. 6 also disagree with its table for several panels (20220204A by ≈12′). Do not read coordinates off that figure.
- **20230718A z.** Repository 0.0359 vs 0.035 in Shannon+25: rounding in the paper, not a conflict.
- **FRBs in no survey table** (20121102A, 20171020A, 20180814A, 20180916B, 20181030A, 20181119A, 20190208A, 20190417A, 20190520B, 20190523A, 20190614D, 20210410D, 20220912A, 20221101A, 20221203A, 20240114A, 20240209A) were checked against their discovery papers; the differences are fixed in section 1. 20190614D photometric redshifts were left alone (their errors cover the repository values).

## 7. Other problems found

Status as of 2026-12-24, after review of the PR.

| Where | Problem | Status |
|---|---|---|
| `frb/builds/build_path.py` (~l. 137) | `P_U` was set to P(O\|x), so the `P_U` column of `PATH/adopted.csv` was a copy of P(O\|x) | Fixed: the column now records the prior P(U) used, including a per-FRB `PU` override. `adopted.csv` was regenerated (38 rows) with the per-FRB P(U) of Andersen+26 Table 3 (`frb/associate/pu_prior.py`) |
| `Galaxies/PATH/adopted.csv` | the FRB20200906A row was split by a stray line break (and gave a spurious `1.0` row) | Fixed; the file has 38 rows |
| `public_hosts.csv` vs `adopted.csv` | `public_hosts.csv` holds the published P(O\|x); `adopted.csv` holds a PATH rerun with one set of priors, so the two differ by more than 0.01 for 9 FRBs (published → rerun): 20180301A 1.000 → 0.965, 20180916B 1.000 → 0.918, 20181112A 0.927 → 0.879, 20190523A 0.841 → 0.793, 20190711A 1.000 → 0.956, 20191228A 1.000 → 0.969, 20201123A 0.837 → 0.814, 20210807D 1.000 → 0.984, 20240210A 1.000 → 0.959. `public_hosts.csv` also has P(O\|x) = 0 for 20230718A, which is not in `adopted.csv` | Left as is: published values are kept in `public_hosts.csv` (and the FRB CSV), and `adopted.csv` is not used to overwrite them. Before this PR `adopted.csv` was stale (P(U) = 0, 2021 priors; e.g. 20181112A 0.610, 20190611B 0.816) |
| `Galaxies/20190614D/` | host file used the old FRB key `190614` | File renamed to `FRB20190614D_host.json` and key set to `FRB20190614D`. Host rebuilt with Planck18 (new `public_hosts.csv` row, `law2020_photom.ascii`, `parse_cigale` SFH fix); photo-z block kept from the old JSON |
| host JSONs 20190208A, 20231020A | redshift is NaN | Expected: no published redshift for either host (Hewitt+24: host too faint; Leung+25: silver association, Lick z = 0.0455 commented out of the table) |
| `FRBs_base.csv` vs JSON | 20221101A JSON listed `Sharma24` but the CSV did not; the FRB appears only in Sherman+23 | Fixed: JSON rebuilt, `refs = [Sherman23]` |
| [Ocker+26](https://arxiv.org/abs/2611.28250) burst-properties table | 20220726B/A and 20230712H/A are listed at the TNS ±3.4° placeholder positions (05:00:25.389 +71:36:06.54 and 11:22:50.688 +71:46:45.75), 1.7° and 1.3° from the Sharma+24 PATH positions, but with the Sharma+24 error ellipses. This looks like a copy error. The repository keeps Sharma+24. The same table gives z = 0.3610 for 20220726A (Sharma+24 and repository: 0.3619) | Not a repository problem: the paper is wrong. No change |
| `frb/surveys/panstarrs.py` | FITS cutouts (`fitscut.cgi … format=fits`) now return HTTP 400; PNG/JPG still work |
| `frb/surveys/delve.py`, `vista.py`, `decals.py` comment | SIA URLs point at the retired `datalab.noao.edu`; the DELVE service on `datalab.noirlab.edu` is now `delve_dr3` |
