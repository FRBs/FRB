# Discrepancies between the repository FRB data and survey papers

Audit date: 2026-12-16. Repository state: `main` at `95501a20`. This is a report only: no data files were changed.

## Reference rule

Values are checked against the survey paper that reports the host association, identified by the paper giving
PATH probabilities, P(O|x), for its FRBs. Compilation tables are not used as references, because they can
disagree with the paper that made the association (for example, the redshift of 20231120A is 0.0368 in
[Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)), which reports the association, and 0.07 in the compilation table of [Connor+25](https://doi.org/10.1038/s41550-025-02566-y) ([SciX](https://scixplorer.org/abs/arXiv:2409.16952/abstract))).

| Survey paper | Sample | Fields compared |
|---|---|---|
| [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | CHIME/FRB + KKO | FRB position, host position, DM, z, P(O\|x) |
| [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | CRAFT ICS | FRB position, host position (PATH table), DM, z, P(O\|x) |
| [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) | DSA-110 | FRB position, host position, z, P(O\|x) |
| [Law+24](https://doi.org/10.3847/1538-4357/ad3736) ([SciX](https://scixplorer.org/abs/arXiv:2307.03344/abstract)) | DSA-110, first 11 | FRB position, host position, DM, z, P(O\|x) |
| [Connor+25](https://doi.org/10.1038/s41550-025-02566-y) ([SciX](https://scixplorer.org/abs/arXiv:2409.16952/abstract)) | DSA-110, new hosts table only | FRB position, host position, z, P(O\|x) |
| [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | CRAFT, X-shooter hosts | FRB position, host position, z, P(O\|x) |
| [Bhandari+22](https://doi.org/10.3847/1538-3881/ac3aec) ([SciX](https://scixplorer.org/abs/arXiv:2108.01282/abstract)) | realfast and CRAFT, 3 new FRBs | FRB position, DM, z |
| [Ibik+24](https://doi.org/10.3847/1538-4357/ad0893) ([SciX](https://scixplorer.org/abs/arXiv:2304.02638/abstract)) | CHIME/FRB repeaters, 3 hosts | host position, z, P(O\|x) |
| [Rajwade+22](https://doi.org/10.1093/mnras/stac1450) ([SciX](https://scixplorer.org/abs/arXiv:2205.14600/abstract)) | MeerTRAP, 20201123A | host position, DM, z, P(O\|x) |

165 of the 183 FRBs appear in at least one of these. A value is listed as discrepant only if the repository
matches **none** of the survey papers that report it. Tolerances: 1" for FRB positions, 1.2" for host positions,
0.5 pc/cm3 for DM, 0.02 for P(O|x), and for z the larger of 0.0005 and the precision of the published value.

Result: 519 values match a survey paper and 33 do not.

## 1. Likely errors

| FRB | Field | Repository | Survey value | Source | Comment |
|---|---|---|---|---|---|
| 20190611B | DM | 332.63 | 322.2 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Off by 10 pc/cm3. 332.63 is the value tabulated in [Day+20](https://doi.org/10.1093/mnras/staa2138) ([SciX](https://scixplorer.org/abs/arXiv:2005.13162/abstract)); looks like a one-digit typo that propagated. [Scott+25](https://doi.org/10.1017/pasa.2025.10103) ([SciX](https://scixplorer.org/abs/arXiv:2505.17497/abstract)) gets 322.4 / 322.7. |
| 20231223C | DM | 179.542 | 165.8 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Off by 13.7 pc/cm3. |
| 20231230D | FRB position | 07:55:02.590 +08:30:50.77 | 07:55:02.63 +08:30:51.8 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | The host position was entered as the FRB position. The paper's host column is 07:55:02.59 +08:30:50.8. |
| 20240117B | FRB position | 03:35:30.600 -15:51:08.30 | 03:35:30.69 -15:51:07.6 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | The host position was entered as the FRB position. The paper's host column is 03:35:30.60 -15:51:08.30. |
| 20240208A | FRB Dec | **+**00:57:11.41 | **−**00:57:11.40 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Sign error. The position is off by 1.9 deg. |

## 2. Two cases the rule does not settle

**20240201A, host position.** The repository (09:59:37.72 +14:05:14.1) *matches* the PATH table of [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)),
so it is not a discrepancy under the rule above. But that position appears to be wrong in the survey paper: the PATH
row is for an `r = 26.2` object 6.2" from the FRB, on blank sky in Legacy Survey DR10 imaging, while the host is a
bright edge-on galaxy (R = 16.97 in the same paper's photometry table). [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) ([SciX](https://scixplorer.org/abs/arXiv:2506.06453/abstract)) gives 09:59:37.48 +14:05:19.4,
which is the center of that galaxy, and `PATH/adopted.csv` in this repository has 09:59:37.49 +14:05:19.9.

**Status (2026-12-24):** resolved. `public_hosts.csv`, the host JSON and `shannon2024_photom.csv` now carry the [Gordon+25](https://doi.org/10.3847/1538-4357/ae0298) position 09:59:37.48 +14:05:19.4 (see `frb_data_audit_2026-12.md`, section 1). The position quoted above as "the repository" is the pre-audit value.

**20200120E, FRB declination.** This FRB is in none of the survey tables above. The repository has +68:49:08.0, and the
EVN position in [Kirsten+22](https://doi.org/10.1038/s41586-021-04354-w) ([SciX](https://scixplorer.org/abs/arXiv:2105.11445/abstract)) is +68:49:00.8529 ± 0.0013" (RA 09:57:54.69935), 7.1" away. It looks like `00.8` was entered as `08.0`.

**Status (2026-12-24):** fixed. `FRBs_base.csv` and the FRB JSON now have Dec +68:49:00.85 (68.816903583, Kirsten+22 EVN position), and the host offsets were refreshed.

## 3. All discrepancies with survey papers, by FRB

- **High**: a likely error (section 1).
- **Medium**: beyond the tolerance by enough to check, but could be a different burst, fit or PATH run.
- **Low**: small offset, rounding, or a DM measurement method.

| FRB | Field | Repository | Survey value | Source | Severity |
|---|---|---|---|---|---|
| 20181112A | P(O\|x) | 0.886 | 0.927 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Medium |
| 20190303A | DM | 222.0 | 221.0 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Low (repeater) |
| 20190608B | DM | 340.05 | 339.5 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low (repository has the Day+20 fit) |
| 20190611B | DM | 332.63 | 322.2 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | **High** |
| 20190611B | P(O\|x) | 0.805 | 0.980 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Medium |
| 20190711A | DM | 587.9 | 594.6 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low (repository value is close to the structure-optimized DM, 587.7, in [Scott+25](https://doi.org/10.1017/pasa.2025.10103) ([SciX](https://scixplorer.org/abs/arXiv:2505.17497/abstract))) |
| 20190714A | DM | 504.13 | 504.7 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low (repository has the structure-optimized DM) |
| 20191106C | DM | 332.4 | 331.6 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Low (repeater) |
| 20210117A | DM | 728.95 | 730.0 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low |
| 20210807D | FRB position | 19:56:53.14 -00:45:44.50 | 19:56:53.07 -00:45:44.10 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low (1.2") |
| 20210807D | DM | 251.3 | 251.9 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low |
| 20211203C | DM | 635.0 | 636.2 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low (repository value is close to the structure-optimized DM, 635.16, in [Scott+25](https://doi.org/10.1017/pasa.2025.10103) ([SciX](https://scixplorer.org/abs/arXiv:2505.17497/abstract))) |
| 20211212A | DM | 209.0 | 206.0 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Medium |
| 20220105A | DM | 580.0 | 583.0 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Medium |
| 20220204A | Host position | 18:16:54.67 +69:43:19.92 | 18:16:54.30 +69:43:21.01 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) | **Resolved, repository is right** (see section 7, item 8). The paper's host columns repeat its FRB columns; the repository host is 0.12" from the only Pan-STARRS galaxy within 5" and matches the published cutout. |
| 20220610A | z | 1.016 | 1.017 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | Low |
| 20220726A | FRB position | 04:55:46.93 +69:55:46.30 | 04:55:46.96 +69:55:44.80 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) | Low (1.5") |
| 20221012A | DM | 442.2 | 441.08 | [Law+24](https://doi.org/10.3847/1538-4357/ad3736) ([SciX](https://scixplorer.org/abs/arXiv:2307.03344/abstract)) | Medium |
| 20221101B | FRB position | 22:48:51.79 +70:40:53.40 | 22:48:51.89 +70:40:52.20 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) | Low (1.3") |
| 20221116A | FRB position | 01:24:50.63 +72:39:13.50 | 01:24:50.45 +72:39:14.10 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) | Low (1.0") |
| 20230203A | DM | 417.302 | 420.1 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Medium |
| 20230222A | DM | 708.442 | 706.1 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Medium |
| 20230307A | FRB position | 11:51:07.58 +71:41:42.47 | 11:51:07.52 +71:41:44.30 | [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) | Low (1.9") |
| 20230703A | DM | 290.745 | 291.3 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Low |
| 20230718A | z | 0.0359 | 0.035 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | Low (check whether 0.0359 is an HI redshift) |
| 20231005A | DM | 188.843 | 189.4 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Low |
| 20231202A | DM | 437.129 | 437.7 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | Low |
| 20231223C | DM | 179.542 | 165.8 | [Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) | **High** |
| 20231230D | FRB position | 07:55:02.590 +08:30:50.77 | 07:55:02.63 +08:30:51.80 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | **High** |
| 20231230D | z | 0.506 | 0.505 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | Low |
| 20240117B | FRB position | 03:35:30.600 -15:51:08.30 | 03:35:30.69 -15:51:07.60 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | **High** |
| 20240117B | z | 0.644 | 0.643 | [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) ([SciX](https://scixplorer.org/abs/arXiv:2506.20774/abstract)) | Low |
| 20240208A | FRB Dec | +00:57:11.41 | -00:57:11.40 | [Shannon+25](https://doi.org/10.1017/pasa.2025.8) ([SciX](https://scixplorer.org/abs/arXiv:2408.02083/abstract)) | **High** |

## 4. Values in survey papers that are missing from the repository

### Redshifts, and host files

All from the new hosts table of [Connor+25](https://doi.org/10.1038/s41550-025-02566-y) ([SciX](https://scixplorer.org/abs/arXiv:2409.16952/abstract)). None of these has a redshift or a host JSON in the repository.

| FRB | z | Host position | P(O\|x) |
|---|---|---|---|
| 20220831A | 0.262 | 22:34:47.13 +70:32:17.40 | 0.99 |
| 20230521B | 1.354 | 23:24:07.88 +71:08:17.59 | 0.95 |
| 20230814A | 0.553 | 22:23:54.26 +73:01:32.77 | 0.99 |
| 20231220A | 0.3355 | 08:15:38.47 +73:39:34.76 | 0.99 |
| 20240119A | 0.376 | 14:57:53.01 +71:36:40.99 | 0.98 |
| 20240123A | 0.968 | 04:33:03.01 +71:56:43.20 | 0.99 |
| 20240213A | 0.1185 | 11:04:40.27 +74:04:28.86 | 0.99 |
| 20240215A | 0.21 | 17:53:45.97 +70:13:56.18 | 0.99 |
| 20240229A | 0.287 | 11:19:56.48 +70:40:34.67 | 0.99 |

[Leung+25](https://doi.org/10.3847/1538-4365/addbda) ([SciX](https://scixplorer.org/abs/arXiv:2502.11217/abstract)) also gives host positions for three FRBs with P(O|x) > 0.9 and no host JSON:

| FRB | Host position | P(O\|x) |
|---|---|---|
| 20231007B | 20:30:07.06 +72:53:13.90 | 0.946 |
| 20231025C | 04:47:53.83 +33:14:15.10 | 0.948 |
| 20231202A | 04:20:07.35 +38:37:58.32 | 0.988 |

## 5. FRBs that are in none of the survey tables

20121102A, 20171020A, 20180814A, 20180916B, 20181030A, 20181119A, 20190208A, 20190417A, 20190520B, 20190523A,
20190614D, 20200120E, 20210410D, 20220912A, 20221101A, 20221203A, 20240114A, 20240209A

The individual discovery or localization paper is the only reference for these. Where one disagrees with the repository:

| FRB | Field | Repository | Published | Source |
|---|---|---|---|---|
| 20171020A | FRB position | 22:15:18.55 -19:40:11.2, 600" radius | 22:14:32 -19:48:54, 0.28 x 0.20 deg ellipse (revised localization) | [Lee-Waddell+23](https://doi.org/10.1017/pasa.2023.27) ([SciX](https://scixplorer.org/abs/arXiv:2305.17960/abstract)) |
| 20171020A | Host position | 22:15:24.48 -19:35:09.6 | 22:15:24.75 -19:35:07.0 (4.6"; large nearby galaxy) | [Lee-Waddell+23](https://doi.org/10.1017/pasa.2023.27) ([SciX](https://scixplorer.org/abs/arXiv:2305.17960/abstract)) |
| 20190520B | DM | 1210.3 | 1204.7 ± 4.0 (mean) | [Niu+22](https://doi.org/10.1038/s41586-022-04755-5) ([SciX](https://scixplorer.org/abs/arXiv:2110.07418/abstract)) |
| 20200120E | FRB Dec | +68:49:08.0 | +68:49:00.8529 (see section 2) | [Kirsten+22](https://doi.org/10.1038/s41586-021-04354-w) ([SciX](https://scixplorer.org/abs/arXiv:2105.11445/abstract)) |
| 20200120E | RM | -29.8 (a single burst) | -28.3 ± 0.6 ± 1.0 (weighted mean) | [Bhardwaj+21](https://doi.org/10.3847/2041-8213/abeaa6) ([SciX](https://scixplorer.org/abs/arXiv:2103.01295/abstract)) |
| 20210410D | DM | 575.0 | 578.78 ± 2 | [Caleb+23](https://doi.org/10.1093/mnras/stad1839) ([SciX](https://scixplorer.org/abs/arXiv:2302.09754/abstract)) |
| 20221203A | Whole entry | position, DM 602.25 | No published source found. It appears only in commented-out rows of the LaTeX source of [Connor+25](https://doi.org/10.1038/s41550-025-02566-y) ([SciX](https://scixplorer.org/abs/arXiv:2409.16952/abstract)). | |

## 6. Rotation measures

The survey papers above do not report RMs. These are compared with the CRAFT burst-properties survey, [Scott+25](https://doi.org/10.1017/pasa.2025.10103) ([SciX](https://scixplorer.org/abs/arXiv:2505.17497/abstract)),
which has no PATH analysis because it does not make host associations.

Differences from the repository (rad/m2):

| FRB | Repository | [Scott+25](https://doi.org/10.1017/pasa.2025.10103) ([SciX](https://scixplorer.org/abs/arXiv:2505.17497/abstract)) | Comment |
|---|---|---|---|
| 20180924B | 22 ± 2 | 17.3 ± 0.8 | repository has the [Day+20](https://doi.org/10.1093/mnras/staa2138) ([SciX](https://scixplorer.org/abs/arXiv:2005.13162/abstract)) value |
| 20190102C | -105 ± 1 | -106.1 ± 0.9 | consistent within errors |
| 20190611B | 20 ± 4 | 17 ± 3 | consistent within errors |
| 20190711A | 9 ± 2 | 4 ± 1 | repository has the [Day+20](https://doi.org/10.1093/mnras/staa2138) ([SciX](https://scixplorer.org/abs/arXiv:2005.13162/abstract)) value |
| 20191001A | 55.5 ± 0.9 | 51.1 ± 0.4 | |
| 20220610A | 215 ± 2 | 217 ± 2 | consistent within errors |

Published, with no RM in the FRB JSON:

| FRB | RM | FRB | RM |
|---|---|---|---|
| 20191228A | 11.9 ± 0.9 | 20220918A | 559 ± 23 |
| 20200430A | 195.3 ± 0.7 | 20221106A | 444 ± 1 |
| 20200906A | 75.47 ± 0.08 | 20230526A | 613 ± 2 |
| 20210117A | -45.8 ± 0.7 | 20230708A | -7.5 ± 0.4 |
| 20210320C | 288.8 ± 0.2 | 20230718A | 243.1 ± 0.6 |
| 20210912A | 6.0 ± 0.5 | 20230731A | 268 ± 5 |
| 20211127I | -67 ± 1 | 20230902A | 164.8 ± 0.2 |
| 20211203C | 34.3 ± 1.2 | 20231226A | 428.4 ± 0.3 |
| 20211212A | 21 ± 7 | 20240201A | 1275.0 ± 0.4 |
| 20220105A | -1312 ± 8 | 20240208A | -73.7 ± 1.4 |
| 20220501C | 35.5 ± 0.3 | 20240210A | -325 ± 1 |
| 20220725A | -26.3 ± 0.7 | 20240304A | 489.7 ± 0.8 |
| 20240310A | -1709.2 ± 1.1 | 20240318A | -48.5 ± 0.3 |

## 7. Internal inconsistencies

These do not need a paper to identify.

1. **`Galaxies/PATH/adopted.csv` has a corrupted row.** A stray line break splits the FRB20200906A row in two,
   so that FRB has no usable P(O|x) when the file is parsed.
   *Status (2026-12-24): fixed; the row is whole again. The break also created a spurious row with `FRB` = `1.0`, so the file has 38 rows, not 39.*
2. **`Galaxies/20190614D/FRB20190614_host.json` is misnamed.** The file name and its `FRB` key (`190614`) lack the `D`,
   and the FRB is absent from `public_hosts.csv`. Its host file has a photometric z of ~0.59; the FRB JSON has no z.
   *Status (2026-12-24): the file is renamed `FRB20190614D_host.json` and its `FRB` key is `FRB20190614D`, so `FRBHost.by_frb` now finds it. Nothing else referenced the old name. It was then rebuilt (Planck18): a `public_hosts.csv` row, `Literature/law2020_photom.ascii` (Law+20 photometry, with the Gemini-North filter name `GMOS_N_r`) and its `all_refs.csv` row were added, and `parse_cigale` was fixed so that a missing CIGALE SFH file no longer discards the CIGALE results. The build cannot write a photometric redshift (it sets `z_spec`), so the `redshift` block of the old JSON (z_phot = 0.5905 +- 0.1153) was kept. The host now loads. Rebuilt photometry is 0.02-0.06 mag fainter than Law+20's table (current E(B-V) = 0.1205 vs 0.1401 in the paper); the CIGALE-derived quantities are unchanged. Law+20 Table 1 gives z_phot = 0.63 +- 0.12 for this galaxy; the repository value comes from the EAZY output of the same work.*
3. **The host redshift is `NaN`** in the host JSONs of 20190208A and 20231020A.
   *Status (2026-12-24): expected; neither host has a published redshift. Hewitt+24 could not measure one for 20190208A (host too faint; only z_max ~ 0.8, and a candidate O8 at z = 0.1935 that is not the host). 20231020A is a Leung+25 "silver" association (P(O|x) = 0.57); a Lick spectrum of that galaxy (z = 0.0455) is commented out of the Leung+25 redshift table, so no redshift is published.*
4. **`public_hosts.csv` and `PATH/adopted.csv` disagree on P(O|x)** by more than 0.01 for (values as of 2026-12-24,
   after the P(O|x) corrections of this PR):

   | FRB | `public_hosts.csv` | `adopted.csv` |
   |---|---|---|
   | 20181112A | 0.927 | 0.610 |
   | 20190523A | 0.841 | 0.817 |
   | 20190611B | 0.980 | 0.816 |
   | 20191001A | 0.999 | 0.979 |
   | 20210410D | 0.996 | 0.916 |
   | 20221106A | 0.996 | 0.971 |
   | 20240310A | 0.999 | 0.988 |

   `adopted.csv` itself looks stale rather than only different. Its P(O|x) values are mostly 0.99-1.00, as expected for
   P(U) = 0 (the README gives `U=0` for the adopted prior), whereas the 33 per-FRB candidate files in `PATH/` were run with
   P(U) = 0.1 and disagree with 29 of the 32 rows that have one (e.g. 20191228A 1.000 vs 0.785, 20240210A 1.000 vs 0.718).
   Nothing in the package reads `adopted.csv`: `load_PATH` is only called from commented-out code in `build_table_of_hosts`,
   which takes P(O|x) from `public_hosts.csv`. The `P_U` column in `adopted.csv` is a copy of P(O|x) (a bug in
   `build_path.py`); the code is fixed (2026-12-24) to record the prior P(U) actually used, but the file has not been regenerated.

5. **`public_hosts.csv` has P(O|x) = 0** for 20230718A, which has an adopted host (20171020A was corrected in this PR).
   The zero looks like a placeholder for "not computed".
6. **The reference for 20221203A differs** between the JSON (`Sharma24`) and `FRBs_base.csv` (`Connor24`).
7. **Host JSONs store a copy of the FRB position and the offsets computed from it.** After fixing an FRB position,
   the host JSON needs updating too.

8. **[Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) is internally inconsistent in two ways** (checked in the paper and its Supplementary Information, 2026-12-23):
   - *Host columns duplicate the FRB columns* in Supplementary Table 1 for 20220204A (18:16:54.30 +69:43:21.01) and 20221219A (17:10:31.15 +71:37:36.63). No other FRB has this.
     For 20220204A the repository host (18:16:54.67 +69:43:19.92) is 0.12" from the only Pan-STARRS galaxy within 5" of the FRB (class GALAXY, r = 22.76; no catalogue y magnitude, y PSF 23.93, against the paper's y = 22.37 ± 0.40).
     A bright star (y = 15.9) lies 3.4" west and 6.1" south of that galaxy, and the yellow star cross in the published Fig. 1 panel is at the same offset from the cyan host tick; the host tick is at the edge of the FRB ellipse, as expected for a host 2" from the FRB.
     So the table position of the FRB and the repository host position are consistent with the image; only the paper's host columns for these two FRBs are wrong.
   - *Axis labels of Supplementary Fig. 6 do not match the table.* The figure is "the same as Fig. 1, but with labeled R.A. and Decl. axes". Read by eye, the 20220204A panel is labelled 18h19m09s to 07s and +69°31'50" to 40", about 12' from the table position;
     20220726A (4h56m, +69°54'), 20220310F (8h59m12s, +73°28'05"), 20230712A (11h10m46s, +72°22') and 20221219A (17h10m54s, +71°37'20") are also off by tens of arcseconds to arcminutes. The panel contents agree with the table for 20220204A, so the labels are what is wrong. The other panels were not checked.

## 8. Method and limits

The survey tables were parsed from the arXiv source of each paper (the three-host and three-FRB tables of Ibik+24 and
Bhandari+22, and the one host of Rajwade+22, were transcribed). `DMISM` was recomputed with NE2001 for all 183 FRBs and matched.

- Journal versions. The survey tables were parsed from the arXiv source, so the published values quoted here were re-checked against the journal PDFs on 2026-12-24 where a PDF was available:
  every number quoted from [Shannon+25](https://doi.org/10.1017/pasa.2025.8), [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) and [Muller+25](https://doi.org/10.3847/1538-4357/ae5060) appears in the journal text.
  The papers that supply the remaining quoted values (Scott+25, Connor+25, Leung+25, Gordon+25, Law+24, Day+20, Kirsten+22, Lee-Waddell+23, Rajwade+22) were compared with their arXiv versions only, because no journal PDF was available;
  a change made only in the journal version of one of those would be missed.
- [Sharma+24](https://doi.org/10.1038/s41586-024-08074-9) ([SciX](https://scixplorer.org/abs/arXiv:2409.16964/abstract)) and the new hosts table of [Connor+25](https://doi.org/10.1038/s41550-025-02566-y) ([SciX](https://scixplorer.org/abs/arXiv:2409.16952/abstract)) do not tabulate DM, so DMs of FRBs that appear only in those
  tables were not checked.
- Agreement with a survey paper does not rule out an error in the paper itself (see 20240201A).
- Photometry and derived host properties (stellar mass, SFR, etc.) are not covered here; see `photometry_vs_publications_2026-12.md` and `derived_vs_publications_2026-12.md`. E(B-V) and emission-line fluxes were not audited.
- For repeaters, DMs differ between bursts and between measurement methods, so small DM differences are weak evidence of an error.
