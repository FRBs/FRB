# Reconcile the FRB Repo with the Website

## Goals

Our goal is to sync the data between the FRB Repo and the data recorded in the
Italian spreadsheet.   When there are discrepancies, we need to identify them
and make a recommendation but a human will need to make the final decision.

## Context

- **FRB Repo Hosts:** all of `public_hosts.csv` (103) 
- **FRB Repo FRBs:** all of `frb/data/FRBs/FRBs_base.csv` 
- **Italian spreadsheets:** CSV files in `/mnt/tank/Astronomy/FRBs/website/` 
    - `FRB Hosts - FRBhosts.csv` :: Host observed properties
    - 'FRB Hosts - FRB_observed_parameters.csv' :: FRB properties
    - 'FRB Hosts - Hosts_derived_parameters.csv' :: Host derived properties
    - 'FRB Hosts - References.csv' :: References


- **Machine and environment:** `profx`, conda env `astro`. Last seen: Python 3.13.2, astropy 7.0.1, numpy 2.2.5, astroquery 0.4.10, dust_extinction 1.7.
  - `frb` is installed editable from this repo. `~/Projects/FRBs` is a symlink to `/mnt/tank/Astronomy/FRBs`, which is fine.
  - `$FRB_GDB` = `/mnt/tank/Astronomy/Galaxy_DB/` (`~/.bashrc` line 30), and `$NEDLVS` = `/mnt/tank/Astronomy/FRBs/NEDLVS_20210922_v2.fits`.
  - `$SPECDB` points to `/u/xavier/...`, which does not exist here; spectra are not needed (`build_ppxf` is off).
- **Build:** `frb/builds/build_hosts.py` (`run(host_row)`) queries the public surveys, merges the literature tables listed in `frb/data/Galaxies/Literature/all_refs.csv` (literature comes last and wins), corrects for Galactic extinction (G23, `dust_extinction>=1.7`), and reads the pPXF, CIGALE and Galfit products from `$FRB_GDB/<Project>/<Reference>/`. A missing pPXF or CIGALE file is skipped silently; a missing Galfit file raises.
- **Rules in the code since GitHub #240** (prompts PR-6, PR-11, PR-12):
  - **Multiple survey matches** within 1″: the **nearest** source is taken. The `public_hosts.csv` column `Survey_match` overrides this per survey (`DECaL:2` = 2nd nearest, `DECaL:skip` = drop the survey). Of the 48 hosts, only **20211127I = `DECaL:2`** is set; the read-only pass (FU-Q16) found no other host that needs one.
  - **Upper limits:** a survey error of `-99` with a real magnitude is written as `_err = 999`; `_flux_err` stays `-99`. No survey `-99` errors should remain.
  - **No measurement:** `-999`. A magnitude at or below `PHOTOM_MISSING_MAX = -90` is dropped. The DELVE `98`/`99` sentinels and DECaL `inf` are masked.
  - **Removed columns:** the survey `separation` column is dropped before the merge, and `Bad_photom` bands are removed.
- **Git:** Xavier runs all git write commands (branch, add, commit, push). Claude may run read-only git and `gh` commands, and opens the PR with `gh` only when asked.

- **Template:** The file `frb_host_template.json` is the "go-between" the Repo and the Website.  Code in the Repo reads the host and FRB JSON files and produces the web-site ready JSON file that we will provide the Italians.  The code that does this is `build_hosts_web.py`.

## Prompts

### Planning

1.  Please read the goals and context above.  Then discuss with me a plan of action.  
Put your questions in the Q&A/Planning section below.
Use Opus 5.5.  Log your work.

2.  I have updated the Context section to point at additional files and data.  Please
read that and let me know if you have any questions.
Our first task is to build a Markdown doc named `website/link_sheet_and_repo.md`
which describes the mapping between the sheets and the Repo.
I will ask Tarraneh and Matteo to vet this document.
Prepare an additional CSV file that they will modify to confirm the mapping.
If you have any additional questions, put them in the Q&A/Planning section below.
Use Opus 5.5.  Log your work.

3. Ok, thanks for the CSV files.  We are going to work on them now.
Please give us instructions of what we need to do so that you can reconcile
the two databases afterwards.
Put these in the Instructions section below.
Use Opus 5.6.  Log your work.

### Linking

1. We have made a pass on the two link spreadsheets as per your Instructions.
I am now working on my laptop.  You can find CSV versions of the two filled out spreadsheets in the `Astronomy/FRB/website/` directory.  I have also downloaded a new version of the 
Italian spreadsheets into the same directory under `2026Dec28`.  The originals are in `2026Oct23`.  Please examine our work and let us know if you have any questions or requests
and put them in the Q&A/Linking section below.
Be sure to read the comments in the CSVs to understand our reasoning (where provided).
We are getting closer to the stage where we compare values.
Regarding the magnitudes, we have decided to forgo the values in the Italian spreadsheets and use the values in the Repo.  We will choose from these to display on the website.
Use Fable.  Log your work.

2. I have read your comments in `Q&A/Linking` and have updated the CSVs accordingly.  
And I have answered your questions.  Please review what I have done and let me know if you have any additional questions or requests.
Use Fable.  Log your work.

3. I have read your latest comments in `Q&A/Linking` and have updated the link_ref CSV accordingly and replaced the one on my drive.  
And I have answered your questions.  Please review what I have done and let 
me know if you have any additional questions or requests.
Use Fable.  Log your work.

### Comparison

1. We are now ready to compare the values in the two databases.  Before
doing so, let us discuss our plan for this and especially what you will generate
so that the maintainers can act on it.  I suggest: (i) a Markdown report of what was done and found; (ii) a CSV table of the differences with a recommendation for each.
Discuss this with me in the `Q&A/Comparison` section below.
Use Fable.  Log your work.

2. I have read your comments and questions in the `Q&A/Comparison` section and have answered
the latter.  See my responses and discuss further.  Do not perform the comparison yet.
Use Fable.  Log your work.

3. Ok, read my answers to your last set of questions in `Q&A/Comparison`.
Then proceed to perform the comparison and create the output files.
Use Opus agents to perform the work, but use Fable to create the output files.
Log your work.

4.  Thanks for that work.  It is excellent.   I wish to know work on the
differences in a new prompt doc.  Please create it in this folder and name it `reconcile_for_differences.md`.  I may rename this prompt doc as 
`comparisons_for_website.md`.  In the new doc, please include the following sections:
    - Context based on what you did in this doc and the products created
    - A set of prompts that separate the work into smaller steps and tasks, even 
    among the 2 priority levels (we will not work on Priority 3)

    Be aware that I will be downloading PDFs from the literature for you to 
    review.  These will go in `Astronomy/FRB/website/papers`.
    Also, check my answers to QC15 to QC19 before you create the doc
    Use Fable.  Log your work.


## Instructions

For Xavier, Tarraneh and Matteo. Background for every item is in `website/link_sheet_and_repo.md` (called "the doc" below).

At this stage we agree on **what each column and reference code means**. Please don't resolve individual discrepancies yet: once the mapping is agreed, Claude will produce the list of differences, with a recommendation for each, and you will decide them then.

### What to hand back

1. `website/link_sheet_refs.csv`, filled in (Step 1).
2. `website/link_sheet_and_repo.csv`, filled in (Step 2).
3. The answers in Step 3, written in this file.
4. The four sheet tabs, only if the Google Sheet has changed since the export of 2026-10-22/23 (Step 4).

### Rules for editing the two CSVs

- Fill in only the last columns: `confirm` and everything to its right. Claude reads back only those columns, plus the ones that identify the row (`sheet_code`, or `tab` and `sheet_column`).
- Don't rename, add or delete columns or rows, and keep the file names. Save as CSV (UTF-8).
- Excel and Google Sheets may turn entries such as `1/1` in the agreement column into dates. That does no harm.
- Work in one shared copy, or split the rows between you, so that there is one final version of each file.
- `confirm` takes one of three values:

| `confirm` | Meaning | What Claude will do |
|---|---|---|
| `Y` | The draft is right | Use it |
| `N` | The draft is wrong; the right value is in the `correct_...` column | Use your correction |
| blank | Not checked, or not sure (say why in `comment`) | Mapping file: use the draft and mark the results provisional. Reference file: treat the code as having no repo match |

### Step 1. `link_sheet_refs.csv` (most important)

Magnitudes are matched through the reference codes, so an error here affects many comparisons.

**1a. Which repo code is the same paper?** Use `Y` if `proposed_repo_code` is the same paper. Otherwise use `N` and put the right code in `correct_repo_code`, or `none` if the paper is not in the repo. Where several codes are proposed, separated by `;`, use `N` and list the right ones, unless all of them are the same paper.

These rows need a decision. The suggestions come from comparing the paper links and the FRBs that cite each code; they have not been checked against the papers.

| Sheet code | Draft proposal | Suggested answer | Why |
|---|---|---|---|
| `Connor2024` | `Connor2023` | **N**, `Connor24` | **The draft is wrong.** `Connor24` is on the same FRBs as the sheet's `Connor2024`; `Connor2023` is on two others |
| `Bhardwaj2024a` | `Bhardwaj2025;bhardwaj2025` | N, `none` | Different paper links |
| `Ravi2022` | `Ravi2023;ravi2023` | N, `none` | Different paper links |
| `Eftekhari2023` | `Eftekhari2024;eftekhari2024` | N, `none` | Different paper links; the repo one is `Eftekhari2025` in the sheet |
| `Gordon2025` | `gordon2024` | N, `none` | The repo uses `gordon2024` only for 20220610A |
| `Tian2025` | `Tian2024` | N, `none` | The sheet code is an ATel |
| `Bhandari2020a` | four codes | N, `Bhandari2020` | `Bhandari2020b` has its own row; `Bhandari2021` is `Bhandari2022` in the sheet |
| `Bhandari2022` | `Bhandari2021;Bhandari2023` | N, `Bhandari2021` | `Bhandari2023` has its own row |
| `Ibik2024` | three codes | N, `Ibik2024a;ibik2024a` | `Ibik2024b` is on a different FRB (20190417A) |
| `Hewitt2024b` | three codes | N, `Hewitt2024;hewitt2024` | `Hewitt2023` is on a different FRB (20220912A) |
| `Muller2026` | `Muller2025;muller2025` | N, `Muller2025;muller2025;Muller25` | The draft missed the `Muller25` spelling |
| `Sharma2024` | `sharma2024` | N, `Sharma2024;sharma2024;Sharma24` | The draft missed two spellings |
| `Sherman2024` | none | N, `Sherman23` | Probably the same paper; please check |
| `CHIME2025` | none | N, `Leung+2025` | Probably the same catalogue; please check |
| `Shannon2025`, `Law2024`, `Kirsten2022`, `Ravi2023b`, `Eftekhari2025`, `Shah2025`, `Moroianu2026` | year or suffix differs | Y | Probably preprint year vs publication year. `Shannon2025` has the same arXiv number on both sides |

For the other rows:
- **Exact, case-only and survey matches:** a quick look, then `Y`.
- **No proposal:** leave blank, unless you know the paper is in the repo under another code.
- **Never used (`n_used` = 0, 25 codes):** skip.
- **Typos and variants** (`Lee-Waddel2023`, `Bruni25`, `Chen25`, `Xu22`, `CHME2025`, `PanSTARRs`, ...): give the correct sheet code in `comment`. You may also fix them in the Google Sheet (Step 4).

**1b. Are the magnitudes corrected for Galactic extinction?** This matters for each code that has a `-mag` entry in `used_in`. Put one of these in `correct_mag_convention`: `observed`, `corrected`, `mixed` (say which hosts or bands in `comment`) or `unknown`. Please don't write "as published": we need to know which of the two the paper published.

- **Draft to check:** `Sharma2024`, `Bassa2017`, `Niu2022` (observed); `Gordon2023`, `Heintz2020`, `Caleb2023`, `Bhandari2023` (corrected). If the draft is right, leave `correct_mag_convention` blank.
- **No draft, please fill in:** `Shannon2025`, `CHIME2025`, `Connor2024`, `Bhandari2022`, `Muller2026`, `Law2024`, `Ibik2024`, `Ibik2024a`, `Bhandari2020a`, `Ryder2023`, `Hewitt2024b`, `Shah2025`.
- **Surveys, please fill in:** `PanSTARRS`, `Legacy Survey`, `DES-DR2`, `SDSS`, `2MASS`, `2MASS-XSC`. Say in `comment` which magnitude type (PSF, Kron, model, aperture) and data release you used. **`PanSTARRS` matters most:** the draft says `observed`, but 32 of 39 values fit neither convention.
- **Papers not in the repo** (for example `Pastor-Marazuela2026`): optional.

A `Y` or `N` in `confirm` refers to the repo code (1a) only.

### Step 2. `link_sheet_and_repo.csv`

Use `Y` if the sheet column and `repo_key` are the same quantity and `conversion` is right. Otherwise use `N` and describe the right mapping in `correct_mapping`. If a quantity should not be compared, use `N` and write `do not compare`. If you want another tolerance, write it in `comment`, for example `tolerance: 0.1 mag`.

Most rows are routine. These need a real answer, because the draft is a guess or is incomplete:

| Tab | Rows | What we need to know |
|---|---|---|
| `FRBhosts` | `Semiaxis_a`, `Semiaxis_b`, `PosAngle` | What was measured, how, and the zero point and direction of the angle |
| `FRBhosts` | `Reff`, `Reff_kpc` | Where each comes from; are they the same measurement? |
| `FRBhosts` | `err_RA`, `err_Dec` | Statistical only, or combined with the astrometric error? |
| `FRBhosts` | `OII_flux`, `ref_line_flux` | Is [OII] the sum of the doublet? Are the fluxes corrected for Galactic extinction, and for which references? |
| `FRB_observed_parameters` | `FRB_semi_a`, `FRB_semi_b`, `FRB_PA` | Statistical, or statistical and systematic? Confidence level? Angle east of north? |
| `Hosts_derived_parameters` | `Mstar_UL`, `SFR-Neb_UL-Dust` | What the flags mean, and what `?` and `0` mean |
| `Hosts_derived_parameters` | `err_logMstar`, `err_SFR-SED`, `err_Z-gas` | How an asymmetric published error becomes one number |

The magnitude rows are the same for all eight bands. Fill in the three *g* rows; for the other bands, write `as g` in `comment` unless they differ.

### Step 3. Answers that don't fit in a CSV

Please write after each `>A.` The numbers are those of section 11 of the doc. Q3 to Q8 are covered by Steps 1 and 2.

- **Q1. Special values.** What does each of these mean, and does it depend on the tab: `999`, `99`, `-99`, `-999`, `-1` (in `P_host`), `0` in an error column, `0` in an angle column, `?`
>A.  Empty values mean no measurement.  The others are not will understood
- **Q2. Asymmetric errors.** The general rule, if there is one (mean, larger, other).
>A. The Sheet uses the largest when incoroporating an asymmetric error.  We will use the Repo values
- **Q9. 20240304A.** Is its redshift photometric (sheet) or spectroscopic (repo)?
>A. Spectroscopic
- **Q10. Offsets.** Which one should the website show: `calc_ang_off` or `Offset_ang`?
>A. `calc_ang_off`
- **Q11. The 59 FRBs that are only in the sheet** (section 10 of the doc). The default is to propose all of group A (38) for the repo. List any that should be left out, and which of groups B (10), C (10) and D (1) should be included.
>A. Check again after Sunil's PR
- **New: 20230814A or 20230814B?** The doc lists 20230814B (`Connor2024`) as missing from the repo. The repo has 20230814A, also from `Connor24` (DM = 696.35, RA 335.97475, Dec +73.02591). Are they the same FRB, and if so, which name is right?
>A.  The Repo should be updated to change 20230814A to 20230814B

### Step 4. The Google Sheet

You may fix clear typos in the sheet while you work, but please don't change values to match the repo: we would lose the record of the difference. If anything in the sheet changes, export **all four tabs** again when you finish, so that they are from the same moment. Keep the same file names, put them in `/mnt/tank/Astronomy/FRBs/website/`, and note the export date here.

>Export date (or "unchanged since October"):

If you add a new reference code to the sheet, tell us here; it won't have a row in `link_sheet_refs.csv`.

### When you are done

If time is short, do them in this order: Step 1a table, Step 1b, Step 3, then the Step 2 table. The remaining rows can stay blank.

- [ ] `link_sheet_refs.csv` is in `website/`: Step 1a table decided, Step 1b filled in
- [ ] `link_sheet_and_repo.csv` is in `website/`: Step 2 table answered
- [ ] Step 3 answered
- [ ] Sheet exported again, or marked unchanged
- [ ] Xavier has committed the files

Then add a new prompt asking Claude to read these files and do the comparison. Run it on `profx`, where the sheet exports are. Claude will first check the files and ask about anything unclear or contradictory, then compare the two sides without changing either, and write the report of differences and candidate hosts for your decisions.

## Q&A

### Comparison

**Prompt 1 (2026-12-28, Claude Fable 5.2): plan for the comparison.** Nothing was compared for the record yet; only this file was changed. QL20 (how to update the host JSONs) is still open, but the comparison does not depend on it.

#### How big the job is

I ran a rough count on the 147 FRBs that are in both the December sheet and `public_hosts.csv`, with the draft tolerances. It is only meant to size the outputs.

| Quantity | Agree | Differ | Sheet only | Repo only |
|---|---|---|---|---|
| Host position (0.5″) | 130 | 17 | | |
| E(B-V) (0.01) | 105 | 7 | 35 | |
| z (1e-4) | 125 | 17 | | 5 |
| P_host (0.01) | 113 | 19 | 8 | 2 |
| Offset, `calc_ang_off` vs `ang_best` (0.1″) | 99 | 48 | | |
| `Reff`, `Reff_kpc` (5%) | 17 | 18 | 71 | 3 |
| Line fluxes, 9 lines (10%) | 46 | 11 | 141 | 11 |
| FRB position (0.5″) | 135 | 12 | | |
| FRB ellipse: a, b, PA | 332 | 109 | | |
| DM (0.5) | 134 | 13 | | |
| RM (0.5) | 55 | 5 | 32 | |
| Repeater | 147 | 0 | | |
| log M* (0.05 dex) | 42 | 7 | 60 | 11 |
| SFR, SED (5%) | 61 | 6 | 22 | 1 |
| SFR, nebular (10%) | 14 | 9 | 20 | 3 |
| Z_gas (0.05 dex) | 21 | 1 | 22 | |
| **Total** | **1576** | **299** | **411** | **36** |

So the maintainers face about 300 differences and about 400 values that only the sheet has. Many of the 300 are not independent: an offset differs because a position differs, and the three ellipse numbers usually differ together.

#### What I propose to generate

All in `website/`, next to the mapping files.

1. **`reconcile_report.md`**: what was compared and how, the counts per quantity, the main patterns found, and the short lists that need a person (see "Recommendations" below). It also lists the 25 FRBs that are only in the sheet, as candidates for the repo.
2. **`reconcile_differences.csv`**: one row per difference, with a recommendation and empty columns for the decision. This is the file the maintainers work in.
3. **`reconcile_ingest.csv`**: one row per value that only one side has (mostly sheet-only: M*, SFR, Z_gas, line fluxes, RM, `Reff`). I suggest a separate file because the action is different: nobody has to choose between two numbers; someone has to decide whether to ingest the value, from the paper it cites.
4. **`prompts/reconcile_website.py`**: the script that writes the two CSVs and the tables of the report. It only reads the sheet export and the repo, so it can be run again on a new export or after fixes, and the lists shrink.

**Columns of `reconcile_differences.csv`:**

| Column | Content |
|---|---|
| `id` | Stable label, for example `20190102C:z` |
| `FRB`, `quantity`, `group` | `group` is host, FRB or derived |
| `sheet_value`, `sheet_ref` | As in the sheet, converted to the repo's units |
| `repo_value`, `repo_ref`, `repo_source` | The value, its reference, and the file to edit (`public_hosts.csv`, `FRBs_base.csv`, or a literature table) |
| `difference`, `tolerance` | In the units of the quantity |
| `likely_cause` | One of: `precision`, `convention`, `follows <id>`, `different paper`, `possible typo`, `unknown` |
| `recommendation` | `keep repo`, `keep sheet`, `check paper`, or `no action` |
| `fix_where` | `repo`, `sheet`, or `none` |
| `reason` | One sentence |
| `decision`, `decided_by`, `note` | Empty, for the maintainers |

Two choices in this layout that I'd like you to confirm (QC2):
- **Grouped rows.** A position is one row (the separation in arcsec, with both RA and Dec shown), and an ellipse is one row (a, b and PA together). This cuts the list by about 100 rows.
- **Dependent rows.** A row that only follows from another (an offset that differs because the host position differs) is kept, but marked `follows <id>` and `no action`, so that it can be filtered out.

**Rows that agree** are not written to a CSV; the report gives their counts.

#### Recommendations: what I can and cannot say

Without opening the papers, a recommendation can only come from the data themselves:

- **`precision`:** the two values agree once rounded to the digits of the coarser one. Keep the more precise value.
- **`convention`:** explained by a known rule. Examples: the sheet ellipse equals the statistical part alone; a line flux differs by the factor that Galactic extinction would give at that E(B-V); the sheet rounds P_host.
- **`follows`:** see above.
- **`different paper`:** the two sides cite different references (after the crosswalk). The choice is then between papers, and I would recommend the more recent one or the dedicated host paper, at low confidence.
- **`possible typo`:** a sign, a factor of 10, swapped digits, or a sexagesimal and a decimal coordinate that disagree within the sheet itself.
- **`unknown`:** everything else. The recommendation is `check paper`.

I expect a large part of the roughly 300 to fall in the first three. For the rest, a real recommendation needs the paper (QC3).

#### Other points of the plan

- **Inputs:** the December export in `~/Astronomy/FRB/website/2026Dec28/`, `FRBs_base.csv`, `public_hosts.csv`, and the FRB and host JSONs as they are in the repo. I join `20261031A` and `20261031B`, and use the reference crosswalk agreed in Linking.
- **Not compared** (as agreed): magnitudes, `Semiaxis_a/b`, `PosAngle`, `err_RA/Dec`, literature offsets, `DM_MW`, `err_z`, the flag columns, and all errors. `GalID`, `RM_MW` and `RM_MW_err` pass from the sheet to the website.
- **Repo against itself:** I also check z and P(O|x) between `FRBs_base.csv`, `public_hosts.csv` and the JSONs, and that every host has an FRB entry. These go in the report as a short list for you.
- **No changes to data.** Nothing in the repo or the sheet is edited in this step. Applying the decisions is a later prompt: repo fixes through the CSVs and literature tables, and sheet fixes as an edit list for the sheet maintainers, since you cannot write to the sheet.

#### Questions

- **QC1. Outputs.** Do you agree with the four outputs and their place in `website/`? In particular, a second CSV for the one-sided values, not one long table?
>A. Yes, these are good outputs and a good plan
- **QC2. Layout.** Do you agree with grouped rows (one per position, one per ellipse) and with keeping the dependent rows, marked `follows`?
>A. Yes, I agree with this layout
- **QC3. Papers.** How far should I go in checking papers? Options:
  - (a) none: `check paper` stays as the recommendation;
  - (b) only for the quantities that matter most on the website: z, P_host and the two positions, where they are `unknown` or `possible typo` (I estimate 40 to 60 checks);
  - (c) all `unknown` rows.

  I recommend (b). Each check means fetching the paper from arXiv or ADS; the row then cites the table or section I read. For (b) and (c), no account or token is needed for arXiv, but some papers may be unreachable, and those would stay `check paper`.
>A. Go with (a) for now, but let's make one additional output -- a list of the papers (with their DOI) that you would need to do the checking.  I will then make an effort to download these
- **QC4. Tolerances.** Are the tolerances in the table above right for deciding what is a difference? Two I am unsure of:
  - **Positions:** 0.5″ flags 17 hosts and 12 FRBs. For CHIME FRBs with arcminute ellipses, a fixed 0.5″ may be too strict for the FRB position; I could use the larger of 0.5″ and a tenth of the semi-major axis.
  - **P_host:** 0.01 flags 19. Many may be a different PATH run or prior, not an error.
>A.  Actually, i wish for a tighter tolerance on position of 0.1".  The P_host tolerance is fine.
- **QC5. Offsets.** The website will show the repo offset. The sheet's `calc_ang_off` differs for 48 hosts, mostly because it is a plain separation or because a position differs. I propose to write an offset row only when neither position differs, since those are the cases that could reveal something new. Agreed?
>A.  I agree with this.
- **QC6. FRB ellipse.** About 40 to 50 FRBs differ in a, b or PA. Where the sheet matches the statistical part alone, I will mark `convention` and `no action`. For the others, which side do you expect to be right more often? For the ASKAP FRBs, the repo values come from specific papers (`Day2021`, `Shannon2025`), and knowing your preferred source would let me recommend one.
>A.  I expect the Repo to be correct more often, but am not certain
- **QC7. Who reads what.** Two groups will act: you on the repo, and Tarraneh and Matteo on the sheet. Is one CSV with a `fix_where` column enough, or do you want the rows for the sheet in a separate file that you can forward?
>A. One CSV is good
- **QC8. Repo self-check.** Include it in this step (my default), or leave it out?
>A. Sure, include it as part of the comparison.

**Prompt 2 (2026-12-28, Claude Fable 5.2): your answers, and what they change.** The comparison has not been run; only this file was changed.

#### Settled

- **QC1, QC2, QC7, QC8:** four outputs in `website/` as proposed, grouped and dependent rows, one differences CSV with a `fix_where` column, and the repo self-check included.
- **QC3:** no paper checks in this pass. A fifth output lists the papers; see "The paper list" below.
- **QC5:** an offset row is written only when neither position differs.
- **QC6:** for an ellipse that differs and is not explained by the statistical-only convention, the row will say `check paper`, with a note that the repo is the more likely one.

#### The 0.1″ position tolerance (QC4)

I will use 0.1″ for both the host and the FRB position. A rough count shows what it does to the lists:

| Position | Within 0.1″ | 0.1″ to 0.5″ | Over 0.5″ |
|---|---|---|---|
| Host (147) | 94 | 36 | 17 |
| FRB (147) | 126 | 9 | 12 |

Two things follow.

- **Some of the new rows are rounding only.** A sheet coordinate with four decimals in degrees is good to about 0.2″, and a repo host coordinate with 0.01 s in RA to about 0.1″. Of the 36 hosts between 0.1″ and 0.5″, 12 agree within the rounding of the two values; so do 3 of the 9 FRBs. I will write these rows with cause `precision` and recommendation `keep` the more precise value, which makes them easy to filter.
- **The other 24 hosts between 0.1″ and 0.5″ are probably different centroids**, not errors: two papers or two surveys measuring the same galaxy. Checking a paper will rarely settle them. I propose the cause `different measurement` and the recommendation `keep repo`, because the repo photometry, offsets and PATH results were all made at the repo position (QC10).

The offset rule (QC5) will use the same 0.1″: more positions now count as differing, so fewer offset rows are written.

#### The paper list (QC3)

A fifth output, **`website/reconcile_papers.csv`**, one row per paper:

| Column | Content |
|---|---|
| `sheet_code`, `repo_code` | The code on each side (one may be empty) |
| `doi` | Where the repo has it (`all_refs.csv`) |
| `ads_link` | From the sheet's `References` tab |
| `title` | From the `References` tab, where given |
| `n_differences` | Rows of `reconcile_differences.csv` that need this paper |
| `n_ingest` | Rows of `reconcile_ingest.csv` that cite it |
| `FRBs` | The FRBs concerned |
| `pdf` | The file name I will look for |

Three limits you should know before deciding (QC11 to QC13):

- **DOIs are known for only part of the list.** The repo has a DOI for the roughly 40 papers that have a literature table. For the others I have the sheet's ADS link (104 of the 116 codes; 7 more are ATels), and about 24 of those are arXiv records that may have no journal DOI. Getting a DOI for every paper means looking each one up on the web.
- **Each difference can need two papers**, the one the sheet cites and the one the repo cites. For the FRB quantities (position, ellipse, DM, RM) the repo has only a list of references for the whole FRB, so I will list all of them and cannot say which one holds the number.
- **The list can get long if it also covers the one-sided values.** Those cite many papers that the repo does not use yet. The two count columns let you sort by what blocks a decision (`n_differences`) and leave the rest for later.

#### One point that could shorten the work a lot

The website JSON will be written from the repo. So I need to know what happens to the sheet afterwards (QC9). If the sheet is no longer the source for the website, then a difference where the repo is right needs no action from anyone, and the only rows that matter are those where the sheet may be right and the repo should change. The differences CSV would then be sorted to put those first, and `fix_where = sheet` would become information for Tarraneh and Matteo and no longer a task.

#### Smaller changes to the plan

- **A `confidence` column** (high, medium, low) next to `recommendation`. With no paper checks, most recommendations rest on a pattern or on your stated preference, and the column says which.
- **Default leanings, used only when the data give no better reason:**
  - M*, SFR and Z_gas: `keep repo` (your rule in QL10);
  - FRB ellipse: `check paper`, repo more likely (QC6);
  - z, DM, RM and positions beyond 0.5″: `check paper`, with no leaning.
- **Tolerances as they now stand:** positions 0.1″; E(B-V) 0.01; z 1e-4; P_host 0.01; `Reff` 5%; line fluxes 10%; ellipse 0.015″ and 0.5°; DM 0.5 pc/cm³; RM 0.5 rad/m²; log M* and log Z_gas 0.05 dex; SFR from the SED 5%; nebular SFR 10%.

#### Questions

- **QC9. The sheet after this work.** Will the sheet still be maintained as a source for the website, or does the repo take over? In the first case, sheet-side fixes are real tasks; in the second, I sort the differences so that "the repo should change" comes first and treat the rest as information.
>A.  We intend for the Repo to take over.  Have repo updates take precedence.
- **QC10. Host positions between 0.1″ and 0.5″.** Do you agree to mark the ones that are not rounding as `different measurement`, with `keep repo`? Or would you rather see `check paper` on all of them?
>A. Yes, I agree with marking the ones that are not rounding error
- **QC11. DOIs.** Is the ADS link enough when the repo has no DOI? If you want a DOI for every paper, I can look them up on the web when I build the list; some will have none.
>A. Yes, the ADS link is enough when we have no DOI
- **QC12. Scope of the paper list.** Papers for the differences only, or also the papers cited by the one-sided values (my proposal: both, with the two count columns)?
>A. Both, with the two count columns
- **QC13. Where the PDFs go.** I propose `~/Astronomy/FRB/website/papers/`, outside the repo, with each file named by the sheet code, or the repo code if the sheet has none (for example `Shannon2025.pdf`). The `pdf` column will give the exact name. Is that convenient?
>A. Yes, that is convenient
- **QC14. Start.** With these answered, I will run the comparison on the laptop, with the December export and the repo as it is. QL20 (the old reference codes in the host JSONs) is still open, but it does not block this; I read the old codes through the crosswalk. Anything else you want in the plan first?
>A. No, that is all

**Prompt 3 (2026-12-28, Claude Fable 5.2, with four Claude Opus agents): the comparison is done.** No repo data and no sheet data were changed. Start with `website/reconcile_report.md`.

#### What was produced

| File | Content |
|---|---|
| `website/reconcile_report.md` | What was compared and found; lists of the rows that need work |
| `website/reconcile_differences.csv` | 271 differences, sorted by `priority`, each with cause, recommendation, confidence and reason |
| `website/reconcile_ingest.csv` | 445 values that only one side has (414 sheet, 31 repo) |
| `website/reconcile_papers.csv` | 80 papers, with DOI or link, counts and the PDF name to use |
| `prompts/reconcile_website.py` | Writes the four files above; run it again after fixes or on a new export |
| `prompts/reconcile_lib/` | The comparison modules that the script imports (see "Changes to the plan") |

#### Result in short

- **Compared:** 147 FRBs in 18 quantities. 1448 values agree, 271 differ.
- **Priority 1, the repo should change (7):** three redshifts where the sheet has one more digit (20240203C, 20240312D, 20240525A); `P_Ox` = 0 for 20230718A; the RM of 20220319D (59 for 59.9); and the nebular SFR of 20121102A and 20200906A, which use a negative A_V.
- **Priority 2, open (95):** these need a paper. Most are FRB ellipses (22), P_host (15; 11 are Marnoch2026 against the repo's own PATH run), host positions (12) and DM (12).
- **Priority 3, sheet-side errors (26):** mostly decimal degrees that contradict the sexagesimal columns of the same row. For information only, since you cannot write to the sheet.
- **Priority 4, nothing to do (143):** rounding, conventions, offsets that follow a position, and host centroids within 0.5″.
- **Self-check:** the FRB JSONs agree with `FRBs_base.csv` in every value; only their reference codes are old. Six host JSONs hold a position from an older `Coord`.

#### Changes to the plan

- **The script is one driver plus a folder of modules**, not a single file. The agents wrote one module per sheet tab, and I kept them separate in `prompts/reconcile_lib/` so that each can be read and tested alone.
- **A fifth recommendation, `fix repo`,** for a repo problem that is independent of the sheet value (3 rows).
- **A `priority` column** (1 to 4) implements your QC9 answer: repo changes first.
- **Ellipse tolerance:** 0.015″ is meaningless for arcminute ellipses, so for those the test is 1% or the rounding of the coarser number. This turns 21 rows into agreements (20 are CHIME2025 rows rounded to 0.001 arcmin).
- **FRB quantities are compared with `FRBs_base.csv`**, and host position, z and P_host with `public_hosts.csv`, because those are the files you would edit.
- **One crosswalk error fixed:** the December sheet uses `Connor2025`, not `Connor2024`.

#### Questions

- **QC15. Priority 1.** Shall I prepare the seven repo changes (edits to `public_hosts.csv`, `FRBs_base.csv`, and `min_AV=0` in `build_hosts.py`) for you to review and commit?
>A. Not yet.  I will have you do some checking of the literature first
- **QC16. Stellar masses of the DSA hosts.** 30 of the 60 sheet-only M* values are already in `Literature/sharma2024_orig.csv`, which `sharma2024_derived.csv` does not carry (the JSONs hold only the total formed mass). Shall I add `Mstar` to the derived table from the original one? Five of the 30 do not match the sheet, and I would take the table.
>A.  Let us examine the original paper first.  Have this be one of the prompts
in the new doc.
- **QC17. P_host.** For 11 hosts the sheet cites Marnoch2026 and the repo holds its own PATH run. Which should the website show? If the repo run, I mark these `keep repo` and they leave the open list.
>A.  Have this be a prompt or two in the new doc.  I will download the
Marnoch paper and we will also try to reconcile what was done in the Repo.
- **QC18. Papers.** `reconcile_papers.csv` is sorted by the number of open rows each paper settles. Once PDFs are in `~/Astronomy/FRB/website/papers/` under the names in the `pdf` column, I can check the open rows against them. Is that the next step you want?
>A. Ok, I have downloaded the first set and will download more.
- **QC19. The 25 sheet-only FRBs.** 13 are already in `FRBs_base.csv`. Do you want them added to `public_hosts.csv` as part of this work, or later?
>A.  Not yet.  Let us deal with the differences first.  And data missing on the existing ones

### Linking

**Prompt 1 (2026-12-28, Claude Fable 5.2): review of the filled CSVs and the December export.** Only this file was changed.

#### What I take as settled

- **Mapping file** (`link_sheet_and_repo`): 104 `Y`, 6 `N`, no rows added or removed.
  - **Compared:** host and FRB positions, E(B-V), z, `is_zphot`, P_host, `calc_ang_off` / `calc_phys_off`, `Reff` / `Reff_kpc`, line fluxes, FRB ellipse, DM, DM_MW, RM, repeater, M*, SFR (SED and nebular), Z_gas.
  - **Not compared:** all magnitudes (the website uses the repo values), `Semiaxis_a/b`, `PosAngle`, `err_RA/Dec`, the literature offsets (`Offset_ang`, `Offset_lin`), `Mstar_UL`, `SFR-Neb_UL-Dust`.
  - **Errors:** the sheet keeps the larger side of an asymmetric error, so I compare values only and take the errors from the repo.
- **Reference file** (`link_sheet_refs`): 37 `Y`, 22 `N`, 67 blank, and 31 rows deleted (typos now fixed in the sheet, or codes never used). I treat a blank as "no repo match". Since magnitudes are dropped, the empty `correct_mag_convention` column no longer matters.
- **Step 3 answers:** 20240304A is spectroscopic; the December sheet now agrees. I take the export date as 2026-12-28.
- **Sentinels:** the December sheet has blanked almost all of them. I will treat the 16 that remain (`999`, `99`, `-99`, `-999`) and `?` as "no value".

#### The December sheet

- **Size:** 172 FRBs (161 in October). The 11 new ones are 20230913G, 20240104A, 20240203D, 20240224A, 20250206A, 20250227A, 20250410E, 20250507A, 20250515A, 20250704A and 20261031A.
- **New columns:** `Gal_ext_corr` and `Lines_Gal_ext_corrected` in `FRBhosts`; `DM_halo`, `RM_MW` and `RM_MW_err` in `FRB_observed_parameters`. None is in the mapping file.
- **Changed values:** `DM_MW` changed in all 161 old rows. Many `calc_ang_off` values were rounded, and some were recomputed (20181030A: 50.5″ to 46.0″). 14 redshifts and 13 P_host values changed.
- **Overlap with the repo** (now 236 FRBs and 148 hosts, after the `data_audit` merge):

| Set | Count | Notes |
|---|---|---|
| In the sheet and in `public_hosts.csv` | 146 | 102 in October |
| In the sheet only | 26 | 13 are in `FRBs_base.csv` without a host; 13 are not in the repo |
| In `public_hosts.csv` only | 2 | 20230814A (the sheet's 20230814B) and 20231020A (no z, expected) |

The 26 sheet-only FRBs: 20190303B, 20190502A, 20200419A, 20200428A, 20200723B, 20210405I, 20210407E, 20220905A, 20230506C, 20230731A, 20230808F, 20230814B, 20230827E, 20230913G, 20230930A, 20231010A, 20231027A, 20231210F, 20240104A, 20240203D, 20240208A, 20240224A, 20241228A, 20251130A, 20251229A, 20261031A. This answers the "check again after Sunil's PR" of Step 3; they will go in the report as candidates.

#### Problems found

**P1. The reference renames in the repo are half done.** The renamed codes sit in the uncommitted changes, and each one is still under its old code somewhere:

| New code | Renamed in | Still old in |
|---|---|---|
| `Shannon2025` | `FRBs_base.csv`, `all_refs.csv` | `public_hosts.csv` (`shannon2024`, 32 hosts), `frb/associate/frbs.py` line 396 |
| `Bhandari2022` | `all_refs.csv`, `public_hosts.csv` (6 hosts) | `FRBs_base.csv` (`Bhandari2021`, 4 FRBs), `public_hosts.csv` (20190611B) |
| `Kirsten2022` | `FRBs_base.csv` | `public_hosts.csv` (`Kirsten2021`, 20200120E) |
| `Eftekhari2025` | `all_refs.csv`, `public_hosts.csv` | `FRBs_base.csv` (`Eftekhari2024`, 20240209A) |
| `Muller2026` | `all_refs.csv`, `public_hosts.csv` | `FRBs_base.csv` has `Muller26` (3 FRBs) |
| `Connor2025` | `public_hosts.csv` (`connor2025`, 9 hosts) | `FRBs_base.csv` (`Connor24`, 9 FRBs) |
| `Sherman24`, `Sharma24` | `FRBs_base.csv` | two-digit years; the sheet has `Sherman2024` and `Sharma2024` |

The FRB and host JSONs still carry the old codes everywhere (for example `Shannon2024` on 78 magnitudes); that is expected until they are rebuilt.

**P2. A reference in `public_hosts.csv` is also a folder name.** The build looks for the pPXF, CIGALE and Galfit files in `$FRB_GDB/<Project>/<Reference>/`. The renames there (`Bhandari2022`, `muller2026`, `ravi2023b`, `eftekhari2025`) point the build at folders that I expect don't exist on `profx`. A missing pPXF or CIGALE file is skipped silently, and a missing Galfit file stops the build. Eight of the ten renamed hosts have a spectrum or a Galfit filter set: 20180301A, 20190523A, 20190714A, 20191228A, 20200430A, 20200906A, 20231230D and 20240117B. I could not check the folders from the laptop.

**P3. Some answers in the reference file look wrong or incomplete.** I compared the paper links in the `References` tab with the DOIs in `all_refs.csv` and the FRBs that cite each code:

| Sheet code | Your answer | What I see | Proposed |
|---|---|---|---|
| `Bhardwaj2024a` | `Y` to `Bhardwaj2025` | The repo now has `Bhardwaj2024`, whose DOI is the sheet's paper (ApJ 971, L51) | `Bhardwaj2024` |
| `Bhardwaj2021a` | `Y` to three codes | Only `Bhardwaj2021` is this paper (ApJ 910, L18); `Bhardwaj2021b` has its own row | `Bhardwaj2021` |
| `Hewitt2024b` | `Y` to three codes | `Hewitt2023` is cited for another FRB (20220912A) | `Hewitt2024` |
| `Hewitt2024` | `none` | The sheet's paper is the 20220912A localization, which is where the repo cites `Hewitt2023` | `Hewitt2023` |
| `Bhandari2020a` | `none` | The repo cites `Bhandari2020` for 20180924B, 20190102C and 20190608B (and `Bhandari2019` in `public_hosts.csv`) | `Bhandari2020` |
| `Bhandari2020b` | `none` | The repo cites `Bhandari2020b` for 20191001A, which is the sheet's paper | `Bhandari2020b` |
| `Ibik2024a` | `none` | The sheet's `Ibik2024a` (ApJ 976, 199) is not the repo's `Ibik2024a` (ApJ 961, 99, the sheet's `Ibik2024`). It may be the repo's `Ibik2024b` | to decide |

**P4. The sheet has small inconsistencies:**
- The new FRB is `20261031A` in two tabs and `20261031B` in `FRB_observed_parameters`.
- `RAGALADE` is used once, next to `REGALADE` (3 times).
- `Sharma2025` and `Sharma2026` are each used once for M* and are not in the `References` tab.
- `Gordon2023`, `Bannister2019` and `Levan2018` each appear twice in the `References` tab.
- `TBD` (P_host, twice) and `WISE` (a *y* magnitude) are used as references.

#### Questions

- **QL1. Reference codes: which side gives way?** The renames so far all move the repo to the sheet's code. Is that the rule, with four-digit years (so `Sherman2024`, `Sharma2024`, `Muller2026`, `Connor2025` in `FRBs_base.csv`)? If so, should `Moroianu2025` also become `Moroianu2026`, and the repo's `Ibik2024a` become `Ibik2024`?
>A.  Yes, adopt the Sheet's code and use four-digit years.
- **QL2. Finishing the renames (P1).** Shall I finish them in `FRBs_base.csv`, `public_hosts.csv` and `frb/associate/frbs.py`, following your answer to QL1? You would then rebuild the JSONs on `profx`.
>A.  Yes, finish the renames.
- **QL3. Folder names (P2).** Choose one: (a) rename the matching `$FRB_GDB` folders on `profx`; (b) put the old codes back in the `References` column of `public_hosts.csv`, treating that column as folder names, not citations. I recommend (b) for now, because it needs no change on `profx` and the citations come from `all_refs.csv` anyway.
>A. I prefer to rename the `$FRB_GDB` folders, and shall do so
- **QL4. Reference answers (P3).** Do you accept the "Proposed" column? And what is the sheet's `Ibik2024a` in the repo?
>A.  I have made another pass on the `link_sheet_refs.csv` file and updated the issues you raised.  I have updated the version on my laptop.  Please check that we are now reconciled.
- **QL5. New matches.** The `data_audit` merge added codes to the repo, and the sheet added 15 codes that are not in the link file. Unless you object, I will take as the same paper:
  - the exact matches: `Cassanelli2023`, `Dial2026`, `Dong2026`, `Driessen2024`, `Gordon2025`, `Hanmer2025`, `Li2025`, `McKinven2025`, `Rajwade2024`, `Scott2025`, `Verdi2026`, `Connor2025`;
  - `Lee-Waddell2023` = `LeeWaddell2023`;
  - `Pastor-Marazuela2026` = `PastorMarazuela2025` (same journal article);
  - `Caleb2025` = `Caleb2026` (both are the 20240304B paper).

  I will treat `Glowacki2024` / `Glowacki2026` and `Marnoch2026` / `Marnoch2023` as different papers. Is that right?
>A. That is all correct
- **QL6. New sheet columns.** What do `Gal_ext_corr` (0 in 88 rows, 1 in 65; it sits after `err_r-mag`) and `Lines_Gal_ext_corrected` (1 in 8 rows, blank in 164) mean? For the lines, is a blank "not corrected" or "not known"? I need this to compare line fluxes, since the repo values are all corrected. Should `DM_halo`, `RM_MW` and `RM_MW_err` go on the website? The repo has no counterpart for them.
>A.  That refers to photometry.  You may ignore it.  Yes for RM_MW and RM_MW_err.
- **QL7. `DM_MW`.** The new values agree with the repo's NE2001 `DMISM` within 1 pc/cm³ for only 17 of 159 FRBs (58 of 102 in October); the sheet is lower by 3 in the median. Which model and code does the sheet use now?
>A. I am not sure (I will ask), but we should use the Repo values
- **QL8. `err_z`: "Add to Repo".** The repo has no place for a redshift error. I propose two new columns in `public_hosts.csv`, `z_err` and `z_ref`, written by the build to `redshift/z_err` and `redshift/z_ref` in the host JSON, and filled from the sheet. 101 of the 146 shared hosts have a non-zero `err_z`. Agreed? And is an `err_z` of 0 "unknown"?
>A.  I have changed my mind.  I do not want to include `err_z` for now.  I am uncertain of its origin
- **QL9. `GalID`: "Default to JXXXXXX+XXXX".** I read this as: the website name is built from the host coordinates, and the sheet's `GalID` (for example `NGC 3252`, `WISEA J042256.03+733940.7`) is not used or compared. Is that right, and which precision do you want (the repo's `name_from_coord`, or `JHHMMSS.ss+DDMMSS.s`)?
>A.  Let us use the `GalID` value from the Sheet if the FRB is in there. Otherwise use the Repo's `name_from_coord`.
- **QL10. "Use the Repo when it exists, not the Sheet."** This comment is on the M* rows and on the error rows. Two things to confirm:
  - Does it apply to the values of `SFR-SED`, `SFR_Nebular` and `Z-gas_emiss` too?
  - Where only the sheet has a value, should the website take it from the sheet, or should it first go into the repo as a literature table? This is a large set: M* for 60 of the 146 shared hosts, SFR-SED for 22, nebular SFR for 20, Z_gas for 22.

  Where both have a value, I will still list the differences in the report, unless you say not to.
>A. Yes, do apply it to `SFR-SED`, `SFR_Nebular` and `Z-gas_emiss` too.  If the value and error are only in the sheet, then just list it in the report as new values to be ingested
- **QL11. Offsets.** You chose `calc_ang_off` for the website. The sheet computes it as the plain separation of its two positions; the repo's `ang_best` also accounts for the FRB localization, and the two agree for only about 60% of the hosts. Should the website show the repo's `ang_best` (as the mapping row says), a plain separation computed in the repo, or the sheet's number?
>A.  We will forward only the Repo value to the website.
- **QL12. FRB error ellipse.** "The sheet has the combined" value. Of the 14 FRBs with a systematic part in the repo, 5 match the sum in quadrature, 5 equal the statistical part alone (the 2025 FRBs) and 4 match neither. I will compare against the quadrature sum and report the rest as differences. Is quadrature what you meant? Also, `FRB_PA` is 0 in 40 rows: is that a measured 0 or "not known"?
>A. Yes, quadrature is what I meant.  It means the localization is a circle.
- **QL13. Magnitudes from the repo.** 36 of the 148 repo hosts have no photometry in their JSON (for example the nine `Connor2025` hosts and 20171020A), and 5 more have no *r* band. The repo magnitudes are corrected for Galactic extinction, and `build_hosts_web.py` writes only one *r* magnitude today. For the next step, would a table of the filters available for each host help you choose what to display?
>A. Defer this for now.  We will work on the `build_hosts_web.py` script later
- **QL14. 20230814A to 20230814B.** The positions agree, so this is a rename only. It touches `FRBs_base.csv`, `public_hosts.csv`, the FRB JSON and the `Galaxies/20230814A/` folder. Shall I make the CSV edits, with you renaming the files (`git mv`) and rebuilding?
>A. Yes, you make the CSV edits and I will rename the files.  I have just done so.  I do not think we need to rebuild the JSON file.  Agreed? 

#### Requests

- **R1.** Please fix the sheet items in P4 at the next export (the `20261031A`/`B` name matters most: the tabs are joined on the FRB name).
- **R2.** Please copy the two filled CSVs into the repo `website/` folder, over the October drafts, so that the answers are under version control. I read them from `~/Astronomy/FRB/website/`.
- **R3.** No new pass on the link files is needed. I will carry your answers, plus QL4 and QL5, into the comparison.

**Prompt 2 (2026-12-28, Claude Fable 5.2): review of your answers, and the renames.** Changed: `FRBs_base.csv`, `public_hosts.csv`, `all_refs.csv`, `frb/associate/frbs.py`, the two CSVs in `website/`, and this file.

#### What I did

**Finished the renames (QL1, QL2).** Repo codes now follow the sheet, with four-digit years:

| File | Changes |
|---|---|
| `FRBs_base.csv` | `Sharma24` to `Sharma2024` (27), `Sherman24` to `Sherman2024` (19), `Connor24` to `Connor2025` (9), `Bhandari2021` to `Bhandari2022` (4), `Muller26` to `Muller2026` (3), `Ibik2024a` to `Ibik2024` (2), `Moroianu2025` to `Moroianu2026`, `Eftekhari2024` to `Eftekhari2025` |
| `public_hosts.csv` | `shannon2024` to `shannon2025` (32), `Bhandari2021` to `Bhandari2022` (20190611B), `Kirsten2021` to `Kirsten2022`, `ibik2024a` to `ibik2024` (2), `moroianu2025` to `moroianu2026`, `hewitt2024` to `hewitt2024b` |
| `all_refs.csv` | `Reference` column only: `Moroianu2026` (2 tables), `Ibik2024`, `Hewitt2024b` |
| `frb/associate/frbs.py` | The image folder `CRAFT/Shannon2024` is now `CRAFT/Shannon2025` |

`hewitt2024b` follows your own edit of `FRBs_base.csv` (20190208A). I did not rename the table files; see the list below.

**20230814A to 20230814B (QL14).** Renamed in `FRBs_base.csv` and `public_hosts.csv`.

**Copied the two filled CSVs** into the repo `website/` folder (R2), over the October drafts.

#### What you need to do

**1. Rename the `$FRB_GDB` folders on `profx` (QL3).** These are all the folders whose name in `public_hosts.csv` now differs from the last commit, including your own edits:

| Old folder | New folder | Hosts |
|---|---|---|
| `CRAFT/shannon2024` | `CRAFT/shannon2025` | 32 |
| `CRAFT/Shannon2024` (capital S, images used by `frbs.py`) | `CRAFT/Shannon2025` | |
| `Realfast/Bhandari2021` | `Realfast/Bhandari2022` | 7 |
| `CRAFT/Bhandari2019` | `CRAFT/Bhandari2020` | 20190102C, 20190608B |
| `CRAFT/muller2025` | `CRAFT/muller2026` | 20231230D, 20240117B |
| `CHIME/ibik2024a` | `CHIME/ibik2024` | 20190110C, 20200223B |
| `CHIME/Kirsten2021` | `CHIME/Kirsten2022` | 20200120E |
| `CHIME/eftekhari2024` | `CHIME/eftekhari2025` | 20240209A |
| `CHIME/hewitt2024` | `CHIME/hewitt2024b` | 20190208A |
| `CHIME/moroianu2025` | `CHIME/moroianu2026` | 20190417A |
| `CHIME/ravi2023` | `CHIME/ravi2023b` | 20220912A |

Some of these folders may not exist (a host with no pPXF, CIGALE or Galfit file needs none). Files inside a folder that start with the reference name would also need the new name; the build itself looks for files that start with the FRB name.

**2. Git.** The host JSON move is staged under the wrong name (`20230814B/FRB20230814A_host.json`), and the correctly named file is untracked; `git add frb/data/Galaxies/20230814B` fixes it. Optional, for tidy names: `git mv` the tables `moroianu2025_photom.csv`, `moroianu2025_derived.csv`, `ibik2024a_derived.csv` and `hewitt2024_photom.csv` to the new codes. If you do, tell me and I will update the `Table` column of `all_refs.csv`.

**3. The JSONs (your question in QL14).** Not agreed, for two reasons:
- `FRB20230814B.json` still says `"FRB": "FRB20230814A"` inside. (The host JSON already says 20230814B.)
- After the renames, every FRB and host JSON carries old codes: `Shannon2024` on 29 FRBs and 78 magnitudes, `Sharma24`, `Sherman23`, `Law2023`, `Bhandari2021`, and so on.

See QL15 for how to update them.

#### Is the reference file reconciled?

Yes, except for one row. Your new answers for `Bhardwaj2024a`, `Bhardwaj2021a`, `Bhandari2020a`, `Bhandari2020b` and `Hewitt2024b` all agree with what I see.

- **`Hewitt2024` is still wrong.** The row says `Y` to `hewitt2024`, but the sheet's `Hewitt2024` is the 20220912A localization paper, which you have just named `Hewitt2024c` in `FRBs_base.csv`. By the QL1 rule the repo code should be `Hewitt2024`. I left `Hewitt2024c` alone because it is your edit; see QL16.
- **`Ibik2024a` (`none`)** is fine as an answer, but the sheet may be using the code for the wrong paper; see QL17.

#### How I will apply your other answers

- **QL6:** `Gal_ext_corr`, `Lines_Gal_ext_corrected` and `DM_halo` are ignored. `RM_MW` and `RM_MW_err` are passed from the sheet to the website and not compared, since the repo has no such value.
- **QL7:** `DM_MW` is not compared; the website gets the repo's `DMISM`.
- **QL8:** `err_z` is ignored. This overrides the "Add to Repo" comment in the mapping file.
- **QL9:** `GalID` comes from the sheet, or from `name_from_coord` for a host that is not in the sheet.
- **QL10:** for M*, SFR (SED and nebular) and Z_gas, the repo wins where it has a value. Values that only the sheet has are listed in the report as "to ingest".
- **QL11:** only the repo offset goes to the website. I will still list where the sheet's `calc_ang_off` differs, because that can point to a position error on either side.
- **QL12:** the sheet ellipse is compared with the quadrature sum, and `FRB_PA` = 0 means a circle.
- **QL13:** deferred.

#### Questions

- **QL15. Updating the JSONs.** A full host rebuild queries the surveys again, so photometry could change for reasons unrelated to this work. I suggest:
  - **FRB JSONs:** rebuild all with `build_frbs.py` (quick, no queries);
  - **host JSONs:** I write a small script that replaces the old reference codes in place and changes nothing else.

  Do you agree, or do you prefer a full rebuild on `profx` after the folder renames?
>A.  I will do a full rebuild, except for querying the surveys again.
- **QL16. `Hewitt2024c`.** Shall I rename it to `Hewitt2024` in `FRBs_base.csv`, so that it matches the sheet, and correct the `Hewitt2024` row of the link file to match?
>A.  I believe I have modified `FRBs_base.csv` correctly.  Please check.
- **QL17. `Ibik2024a` in the sheet.** The sheet cites `Ibik2024a` (ApJ 976, 199, the search for persistent radio sources) for the host position, z, P_host, M*, SFR and metallicity of 20190417A, and for P_host and an *r* magnitude of 20200223B. Those look like results of the host paper, which the sheet calls `Ibik2024`. Could Tarraneh or Matteo check? Also, which paper is the repo's `Ibik2024b` (cited for FRB 20190417A)?
>A. I think I have the Ibik done correctly now.  There is no Ibik2024b in the sheet
- **QL18. Other codes that differ.** The rule "the repo adopts the sheet's code" would also rename the codes below. I have not touched them. Rename all, none, or some?

| Repo code | Sheet code | Note |
|---|---|---|
| `Bhandari2020` | `Bhandari2020a` | |
| `Bhardwaj2021` | `Bhardwaj2021a` | |
| `Bhardwaj2024` | `Bhardwaj2024a` | |
| `Ravi2023` | `Ravi2023a` | |
| `LeeWaddell2023` | `Lee-Waddell2023` | |
| `PastorMarazuela2025` | `Pastor-Marazuela2026` | Also `pastormarazuela2025` folders (8 hosts) |
| `Caleb2026` | `Caleb2025` | The repo cites the journal article; the sheet links the 2025 preprint. Here the sheet may be the one to change |
| `Leung+2025`, `leung2025` | `CHIME2025` | 83 FRBs, 23 hosts |
| `CHIME2023` | `Chime2023` | |

  Each rename in `public_hosts.csv` means another folder to rename on `profx`. If you prefer to stop here, I keep these pairs as a crosswalk for the comparison; nothing else depends on them.
>A.  Let us not rename these pairs at this time.  Just keep them for the comparison.
- **QL19. Line fluxes.** You said `Lines_Gal_ext_corrected` refers to photometry and can be ignored. I will therefore compare the sheet's line fluxes with the repo's as they are, and mark a difference as "possibly extinction" where E(B-V) is large enough to explain it. Is that acceptable?
>A.  Yes, ignore `Lines_Gal_ext_corrected`.  But do note when the issue could be extinction

#### Requests

- **R4.** R1 is still open: the sheet export is unchanged, so `20261031A`/`20261031B`, `RAGALADE`, `Sharma2025`/`Sharma2026`, `TBD` and the duplicate `References` rows remain.
>A. I do not have write permission and will not updated the Sheet.  Just be aware of these
- **R5.** The mapping file was not changed after prompt 1 (only the reference file was). That is fine: the answers above take precedence over its comments. `website/link_sheet_and_repo.md` still describes the October state, and I can update it when the comparison is done.

**Prompt 3 (2026-12-28, Claude Fable 5.2): review of your latest answers.** Changed: `website/link_sheet_refs.csv` (copied again from your drive) and this file.

#### What I checked

- **The reference file is reconciled.** No row is in doubt any more.
  - `Hewitt2024`: `FRBs_base.csv` now cites `Hewitt2024` for 20220912A and `Hewitt2024b` for 20190208A, as the sheet does. The `Y` on the `Hewitt2024` row is therefore right.
  - `Ibik2024`: the row now says `Ibik2024`, which matches the repo (`FRBs_base.csv`, `public_hosts.csv`, `all_refs.csv`).
  - `Ibik2024b` stays as a repo-only code (20190417A), and the sheet's `Ibik2024a` has no repo match.
- **The Moroianu tables** are renamed, and `all_refs.csv` points at the new files. Every table listed in `all_refs.csv` exists.
- **`FRB20230814B.json`** now has the right name inside. It still lists `Connor24`, like the other FRB JSONs that await the rebuild.
- **The nine code pairs of QL18** stay as they are; I keep them as a crosswalk.
- **The sheet items of R1** stay as they are. In the comparison I will join `20261031A` and `20261031B` as one FRB, read `RAGALADE` as `REGALADE`, and treat `Sharma2025`, `Sharma2026` and `TBD` as references with no repo match.

I also removed a duplicated `## Instructions` heading in this file.

#### One problem: the rebuild without the surveys (QL15)

**A rebuild with the `skip_surveys` option would delete the survey photometry.** The build does not keep the magnitudes that are already in a host JSON; it writes each JSON from scratch. With `skip_surveys`, only the literature tables are read, so every Pan-STARRS, DECaL, DES, SDSS, WISE, 2MASS and VISTA magnitude would be lost. That is 822 of the 1457 magnitudes in the repo, on 86 of the 148 hosts. (The build would still query IRSA for E(B-V).)

If you meant something else by "except for querying the surveys again", tell me. Otherwise the choices are:

| Option | What it does | Cost |
|---|---|---|
| (a) Patch in place | A script replaces the old reference codes in the host JSONs (7 codes) and changes nothing else. The FRB JSONs are rebuilt with `build_frbs.py` | No queries, and no need for the `$FRB_GDB` folders. Recommended |
| (b) Full rebuild with the surveys | `prompts/rebuild_pr_hosts.py` on `profx`, after the folder renames | Slow; survey values may shift; the driver flags hosts that lose bands |
| (c) Leave the host JSONs for now | They keep the old codes until the next full rebuild | Nothing now; the comparison still works |

The comparison does not need the rebuild: I can read the old codes in the JSONs through the crosswalk.

#### Questions

- **QL20. Host JSONs.** Which option: (a), (b) or (c)? For (a), I would put the script in `prompts/`, and you would run it and commit.
>A.
- **QL21. The comparison.** The linking is done from my side. Shall I go ahead with the comparison on the laptop, using the December export in `~/Astronomy/FRB/website/2026Dec28/` and the JSONs as they are in the repo? If you prefer option (b) first, I would wait for it.
>A.

### Planning

**Prompt 1 (2026-10-22, Claude Opus 5.5): proposed plan and questions.** Nothing was changed except this file.

#### What a first look shows

The sheet has 161 FRBs (one row each, plus a units row), with host position, E(B-V), z, P_host, morphology, *grizy JHKs* magnitudes with a reference per band, 9 line fluxes and notes. It has **no DM, RM, fluence or FRB localization**.

| Set | Count | Notes |
|---|---|---|
| In the sheet and in `public_hosts.csv` | 102 | The main comparison |
| In the sheet, not in `public_hosts.csv` | 59 | 16 are in `FRBs_base.csv` (no host entry); 43 are not in the repo at all |
| In `public_hosts.csv`, not in the sheet | 1 | 20231020A (CHIME, Leung2025, P_Ox 0.57, no z). Not 20231020B, which is a different FRB |

Spot checks of 4 hosts show that several columns differ **by convention**, not by error. A naive comparison would flag almost everything:
- **Magnitudes:** the repo stores them corrected for Galactic extinction; the sheet seems to store them as observed. Example: 20121102A, Bassa2017 r: repo `GMOS_N_r` = 23.68, sheet 25.46, with E(B-V) = 0.68.
- **Bands:** the sheet has generic bands (one value per band, chosen from one reference); the repo has instrument bands (`GMOS_N_r`, `DECaL_r`, `Pan-STARRS_r`, ...), often several per band.
- **Line fluxes:** the sheet uses units of 1e-17 erg/s/cm² from the cited paper; the repo values come from pPXF on our spectra, corrected for Galactic extinction (and flux scaling). Example: 20121102A Hα, repo 26.1, sheet 6.52.
- **Morphology:** the sheet gives semi-axes a, b, PA and Reff; the repo gives the Galfit/Galight `reff_ang`, `b/a`, `PA`, `n`. Example: 20121102A PA 24 vs 76.
- **Offsets:** the sheet `calc_ang_off` is computed by the sheet maintainers; the repo `ang_best` is computed from the FRB ellipse. Example: 20180301A 2.90″ vs 2.08″.
- **E(B-V):** the sheet uses Schlafly2011 and the repo uses the IRSA `meanValue`. They agree to about 0.01.
- **Host coordinates and z** agree closely in all 4 checks (z 0.3304 vs 0.33044 is rounding).

#### Proposed plan

1. **Column map (no code).** For each sheet column: the repo source (`public_hosts.csv`, `FRBs_base.csv`, host JSON key), units, convention, how to convert, and the tolerance. I write it as a table here for you to approve. Draft tolerances: position 0.5″ (or the larger quoted error); z 1e-4, or 3σ; P_host 0.01; E(B-V) 0.01; magnitudes 0.05 after converting to the same extinction convention; line fluxes 10%.
2. **Membership report.** List the 59 + 1 FRBs above, with the repo status of each (in `FRBs_base` or not, z, P(O|x), the reference in the sheet), and a recommendation: add to the repo, leave out (for example no z or low P_host), or a naming mismatch.
3. **Read-only comparison script** (`prompts/reconcile_website.py`, like `check_repo_csvs.py`). It reads the sheet, `public_hosts.csv`, `FRBs_base.csv` and the committed host JSONs. It writes one row per discrepancy: FRB, quantity, sheet value and reference, repo value and reference, difference, class. The classes:
   - **rounding**: within tolerance; reported in counts only;
   - **convention**: explained by the column map (extinction, units, definition);
   - **missing**: on one side only;
   - **conflict**: a real disagreement.
   It also checks the repo against itself (`public_hosts.csv` z and P_Ox against `FRBs_base.csv` z and `P(O|x)`, and against the JSON).
4. **Recommendations.** For each conflict: the most likely right value and why (newer paper, the reference we cite, a typo or a swapped column). I check the papers only where you ask. You decide.
5. **Apply the decisions** in a later prompt. Repo changes go through the usual path (the `public_hosts.csv` / `FRBs_base.csv` / literature tables, then a rebuild of the affected hosts). Sheet changes become an edit list for the sheet maintainers. You run all git write commands.

#### Questions

- **Q1. Direction.** Is the sheet the source for the website, with the repo checked against it? Or is the repo the reference, so that most fixes become edits to the sheet? Or each case on its merits (my default)?
>A. Neither is the gold-standard.  Each case on its merits
- **Q2. FRB-level data.** The sheet has no DM, RM, FRB coordinates or telescope, so `FRBs_base.csv` can be compared only on z and P(O|x). Does the Google Sheet have another tab (for example the FRBs) that you can export as CSV?
>A. Ignore the FRB level data for now
- **Q3. The 59 sheet-only FRBs.** Is adding them to the repo in scope (for example with the `add_frbs.md` workflow), or is a list with a recommendation enough for now? Do you want the 16 that are already in `FRBs_base.csv` treated first?
>A. We will generate a report before doing any work and we should include these 59 as potential hosts to add to the Repo.
- **Q4. 20231020A.** It is a repo host without a z and is not in the sheet. Expected (the website shows only hosts with a z)?
>A. This is fine
- **Q5. Magnitudes.** Do you agree that the sheet magnitudes are observed (not corrected for extinction)? My plan: match the sheet band to the repo filter with the same reference, apply the repo E(B-V) to the repo value, and compare. Where the sheet reference is not in the repo, report it as **missing**, not as a conflict. Should survey magnitudes (Pan-STARRS, DECaL, ...) that the sheet cites by survey name be matched the same way?
>A. This is a good plan
- **Q6. Line fluxes and morphology.** Since the definitions differ, should these be compared at all? My suggestion: compare line fluxes only where the sheet and the repo cite the same paper (literature values), and compare only morphology quantities defined the same way (PA, Reff in arcsec and kpc). Report the others side by side, unclassified.
>A. we wish to compare all of these properties.
- **Q7. Derived quantities.** The sheet has no stellar mass or SFR. Is the website meant to show repo-derived quantities (Mstar, SFR, Z, age, ...) that the sheet lacks? If so, the deliverable also needs an export of those.
>A. I have added those measurements to the Context now.
- **Q8. Output for the decisions.** A CSV plus a summary in this file? Or a private review page (claude.ai artifact) with one row per conflict, where you choose sheet / repo / other and add a note, and I read the choices back? The page could be shared with the sheet maintainers.
>A. We aren't ready to discuss output yet.
- **Q9. Which sheet copy.** The CSV is dated 2026-10-22 16:36. Is it the current one, and will you re-export it if the sheet changes during the work?
>A. Yes, that is the right one
- **Q10. Branch.** I am on `web_page_reconcile`. Is this the working branch, with the comparison script committed to `prompts/` like the earlier ones?
>A. Yes, that is the right branch

**Prompt 2 (2026-10-23, Claude Opus 5.5): the mapping document.** Written: `website/link_sheet_and_repo.md`, `website/link_sheet_and_repo.csv` (one row per sheet column, 110) and `website/link_sheet_refs.csv` (one row per sheet reference code, 157). Each mapping was tested on the 102 shared hosts; the agreement counts are in the CSV.

Findings that change what prompt 1 said:
- **Magnitudes:** the convention depends on the **reference**, not on the sheet. Sharma2024, Bassa2017 and Niu2022 sheet values are observed. Gordon2023, Heintz2020, Caleb2023 and Bhandari2023 values are extinction-corrected (they equal the repo JSON). The repo literature tables hold observed values, and the build corrects all of them.
- **Pan-STARRS:** in 32 of 39 matches the sheet is 0.2–1 mag fainter than the repo (Kron). The sheet probably uses a different magnitude type (doc Q4).
- **Line fluxes:** literature values mostly agree (11–12 of 12–14 per line). The exception is 20121102A: the repo `tendulkar2017_nebular.csv` holds values 4× the paper's, which looks like an extinction correction made when the table was entered. All other literature nebular tables are copied as they are. So prompt 1 was wrong to say the repo lines are all pPXF.
- **Offsets:** `calc_ang_off` is computed in the sheet from its own host and FRB positions. `Offset_ang` is the published value and matches `ang_best` better than `ang_avg`; the template uses `ang_avg`.
- **Morphology:** the sheet `Semiaxis_a/b` and `PosAngle` are not Galfit quantities (b/a 4/19, PA 2/18). Asked in the doc (Q6).
- **References:** 157 sheet codes vs 84 in the repo. Many differ by year (`Shannon2025`/`Shannon2024`, `Muller2026`/`Muller2025`, `Connor2024`/`Connor2023`) or by case.
- **`build_hosts_web.py`:** it multiplies `eellipse` `a`/`b` by 3600, but they are already in arcsec. It also writes the FRB `refs` list into `DM_ref`, `RM_ref` and `z_ref`, and has no source for `P_cc` or `offset_ref`.

Questions:
- **Q11. Two CSVs.** You asked for one CSV. I added a second (`link_sheet_refs.csv`), because the magnitude matching depends on the reference crosswalk and on each reference's extinction convention. Keep both, or merge them?
>A. Keep both
- **Q12. Location and sharing.** The three files are in the repo `website/` folder (not committed). How will Tarraneh and Matteo get them: the repo, Google Drive, or a private claude.ai page? If they edit the CSVs in Google Sheets, I will read back an export.
>A. I will deal with that
- **Q13. `tendulkar2017_nebular.csv`.** Was it corrected for Galactic extinction on purpose? If so, should other literature tables follow the same rule, or should this one be reverted to the published values?
>A. Examine how literature values are dealt with in `build_hosts.py` and react accordingly.
- **Q14. `build_hosts_web.py`.** Fix the `eellipse` ×3600 bug now (small, separate), or wait until the template is revised after the review?
>A. Fix it
- **Q15. Reference matching by bibcode.** The repo `all_refs.csv` has DOIs and the `References` tab has ADS links. Should I resolve the year-drift cases through the ADS API (needs an ADS token), or leave them to the reviewers?
>A. Leave to the reviewers
- **Q16. Scope of the doc.** It covers the 102 shared hosts and only mentions the 59 sheet-only FRBs. Should it also say which repo files a new host would need (a `public_hosts.csv` row, `FRBs_base.csv`, literature tables)?
>A. Yes, include the 59 sheet-only FRBs if there is useful host information for them.

## Logs

### Prompt 1: Planning (2026-10-22, Claude Opus 5.5)

Read-only. Read the three sources: the sheet CSV (161 rows plus a units row), `public_hosts.csv` (103) and `FRBs_base.csv` (183). Cross-matched the names (102 in common, 59 in the sheet only, of which 16 are in `FRBs_base.csv`, and 1 in the repo only: 20231020A). Compared 4 hosts (20121102A, 20180301A, 20190608B, 20240210A) with their committed JSONs. This showed the convention differences listed in the Q&A (extinction-corrected magnitudes, line-flux units and source, morphology definitions, offsets, E(B-V) map). Checked in `frb/builds/build_hosts.py` that the photometry and the spectra are corrected for Galactic extinction (lines 391-397, 447-449). Wrote the plan and Q1-Q10 under Q&A / Planning. No repo data, code or git state was changed.

### Prompt 2: Mapping document (2026-10-23, Claude Opus 5.5)

Read the four sheet CSVs (`FRBhosts`, `FRB_observed_parameters`, `Hosts_derived_parameters`, `References`), `frb_host_template.json`, `build_hosts_web.py`, and the 103 host JSONs and their FRB JSONs. Tested each candidate mapping on the 102 shared hosts with scratchpad scripts (`probe.py`, `probe_mag.py`, `probe_refs.py`), in the `astro` env (`/home/xavier/miniconda3/envs/astro/bin/python`; the default `python` has no `frb`). Matched the sheet magnitudes to repo filters by reference, or by survey name, and classified each match as observed or corrected using `frb.galaxies.photom.extinction_correction`. Checked the raw literature tables (`gordon2023_photom.csv`, `sharma2024_photom.csv`, `tendulkar2017_nebular.csv`) against the JSONs.

Wrote `website/link_sheet_and_repo.md`, and generated `website/link_sheet_and_repo.csv` and `website/link_sheet_refs.csv` (scratchpad `make_csv.py`, `make_refs.py`). Added Q11–Q16 under Q&A / Planning. No repo data or code was changed, and nothing was committed.

### Answers to Q11–Q16 (2026-10-23, Claude Opus 5.5)

- **Q11, Q12, Q15:** kept both CSVs; sharing and the bibcode matching are left to Xavier and the reviewers. Doc §1 now asks the reviewers to confirm the year-drift reference codes.
- **Q13 (literature line fluxes):** `build_hosts.py` corrects every **photometry** table (survey and literature) for Galactic extinction after the merge. It copies **nebular** tables as they are, with no correction, while the pPXF path dereddens the spectrum before the fit. So the repo rule is that all `neb_lines` are corrected, and literature nebular tables must be stored already corrected. Checked all four tables:
  - `fong2021`: the paper corrected the spectrum for Galactic extinction (A_V = 2.02), so the table is as published.
  - `heintz2020`: as published, Hβ only, for 2 hosts with low E(B-V). The pPXF values equal Heintz2020/Bhandari2022 exactly, so those papers are corrected too.
  - `tendulkar2017`: made by `frb/galaxies/convert_tables.py` from the old host JSON. `old_build_hosts.py` corrected the published fluxes with A_V = 2.42 and A_λ/A_V per line.
  - `marcote2020`: the paper's Extended Data Table 2 says "not corrected for extinction". The repo values are the core fluxes × 6.1 (Hα, [NII]) and × 15 ([OIII]), which is consistent with a Galactic correction at E(B-V) ≈ 0.8.

  The tables are consistent with the rule, so no data were changed. I added a comment stating the rule above the nebular loop in `frb/builds/build_hosts.py`, and rewrote doc §6 and the line-flux notes in the CSV. The Tendulkar2017 and Marcote2020 differences from the sheet are by convention. (Papers fetched from arXiv into the scratchpad and read with `pdftotext`.)
- **Q14:** fixed `frb/builds/build_hosts_web.py`. It no longer multiplies `eellipse` `a`/`b` by 3600; they are in arcsec (`FRB.set_ee`). Tested on FRB20190608B with the file write patched out: `a` = 0.19″ (it was 684″). No `_host_web.json` was written. Doc §9 updated.
- **Q16:** added doc §10, which lists what a new host needs in the repo, and the 59 sheet-only FRBs in four groups with their sheet host information:
  - A (38): spectroscopic z and P_host ≥ 0.9;
  - B (10): photometric z or P_host < 0.9;
  - C (10): no host z;
  - D (1): 20200428A, SGR 1935+2154.

  None of the 16 that are in `FRBs_base.csv` has a z there. Questions are renumbered to §11; a new Q11 asks about groups B, C and D.

Changed: `frb/builds/build_hosts.py` (comment only), `frb/builds/build_hosts_web.py`, `website/link_sheet_and_repo.md`, `website/link_sheet_and_repo.csv`. Nothing committed.

### Prompt 3: Instructions for the reviewers (2026-12-27, Claude Opus 5.6)

Wrote the Instructions section: how to fill in the two CSVs, which rows need a decision, the questions to answer in this file, and when to export the sheet again. Both CSVs were still unfilled. Worked on the laptop, where `/mnt/tank` (the sheet exports) is not available, so the checks used only the repo and the two CSVs.

Compared the draft reference matches with the codes in the FRB JSONs, `public_hosts.csv`, the host JSONs and `all_refs.csv`. Problems found in the prompt 2 draft:
- **Two-digit years were missed** (`Connor24`, `Sharma24`, `Muller25`, `Sherman23`). As a result, the proposal `Connor2024` = `Connor2023` is wrong, in `link_sheet_refs.csv` and in section 8 of the doc; it should be `Connor24`.
- **Several "year within 1" proposals look like different papers** (`Bhardwaj2024a`, `Ravi2022`, `Eftekhari2023`, `Gordon2025`, `Tian2025`), judging by their links or FRBs.
- **20230814B**, listed as sheet-only, may be the repo's 20230814A (`Connor24`). Not confirmed; asked in Step 3.

The suggested corrections are in the Step 1a table. The two CSVs and the doc were left unchanged, because the reviewers are editing the CSVs now. The papers were not opened. Only this file was changed; nothing was committed.

### Linking, prompt 1: Review of the filled link files (2026-12-28, Claude Fable 5.2)

Read-only, on the laptop. Read the two filled CSVs in `~/Astronomy/FRB/website/` (including the comments) and compared them with the October drafts in the repo `website/` folder. Compared the two sheet exports (`2026Oct23`, `2026Dec28`) tab by tab: rows, columns and changed cells. Listed every reference code now used in the repo (`FRBs_base.csv`, `public_hosts.csv`, `all_refs.csv`, and the FRB and host JSONs) and in the December sheet, and checked the uncommitted reference renames for consistency. Checked the sheet's paper links against the DOIs in `all_refs.csv` for the doubtful matches; no papers were opened. Read `search_for_file` in `frb/builds/build_hosts.py` to see how the `References` column of `public_hosts.csv` is used (as a folder name under `$FRB_GDB`).

Main results, all in Q&A / Linking:
- The mapping answers are clear; they remove the magnitudes, the morphology axes and the literature offsets from the comparison.
- The reference renames in the repo are half done (P1), and those in `public_hosts.csv` change the folders the build looks in (P2). `$FRB_GDB` is not available on the laptop, so the folders were not checked.
- Seven answers in the reference file look wrong or incomplete (P3).
- The December sheet has 11 new FRBs, 5 new columns and new `DM_MW` values. The overlap with the repo is now 146 hosts, with 26 FRBs only in the sheet.

Wrote QL1 to QL14 and three requests. Scratchpad scripts `l1.py` to `l6.py`. Nothing in the repo was changed except this file, and nothing was committed.

### Linking, prompt 2: Answers reviewed, renames finished (2026-12-28, Claude Fable 5.2)

On the laptop. Read the answers to QL1–QL14 and the new version of the filled `link_sheet_refs` file, and listed again every reference code in the repo.

Edits, all by script with token-exact matches (so `Bhandari2020b` or `Sharma2023` cannot be hit by mistake), line endings preserved:
- `frb/data/FRBs/FRBs_base.csv`: 66 code replacements in the `refs` column (8 codes), and `FRB20230814A` renamed to `FRB20230814B`.
- `frb/data/Galaxies/public_hosts.csv`: 39 code replacements in `References` (6 codes), and `20230814A` renamed to `20230814B`.
- `frb/data/Galaxies/Literature/all_refs.csv`: 4 `Reference` entries (`Moroianu2026` twice, `Ibik2024`, `Hewitt2024b`). Table file names unchanged.
- `frb/associate/frbs.py`: the folder name `Shannon2024` changed to `Shannon2025` (one line).
- `website/link_sheet_refs.csv` and `website/link_sheet_and_repo.csv`: replaced by the filled versions from `~/Astronomy/FRB/website/`.

Checked afterwards that every table in `all_refs.csv` exists, and that the old codes remain only in the FRB and host JSONs. Derived the list of `$FRB_GDB` folders to rename from the difference between `public_hosts.csv` now and at the last commit. Not done: no JSON was rebuilt, no file was renamed, nothing was run on `profx`, no tests were run, and nothing was committed.

Left open in Q&A / Linking: QL15 (how to update the JSONs), QL16 (`Hewitt2024c`), QL17 (`Ibik2024a` in the sheet), QL18 (nine more code pairs that differ), QL19 (line fluxes).

### Linking, prompt 3: Latest answers reviewed (2026-12-28, Claude Fable 5.2)

On the laptop. Read the answers to QL15–QL19 and R4, and the new `link_sheet_refs` file (one row changed since prompt 2: `Ibik2024`). Listed the reference codes in the repo again and checked the user's edits: `Hewitt2024` in `FRBs_base.csv`, the renamed Moroianu tables in `all_refs.csv`, and the name inside `FRB20230814B.json`. All consistent; the reference file is reconciled.

Read `run()` and `main()` in `frb/builds/build_hosts.py` to see what the `skip_surveys` option does. It skips the survey queries and writes the JSON from the literature tables only, so the survey magnitudes already in a JSON are not kept. Counted them in the committed host JSONs: 822 of 1457 magnitudes, on 86 of 148 hosts, have no `_ref` (survey values). Raised this in Q&A / Linking with three options (QL20), and asked whether to start the comparison (QL21).

Changed: `website/link_sheet_refs.csv` (copied again from `~/Astronomy/FRB/website/`), and this file (the Q&A entry, this log, and one duplicated `## Instructions` heading removed). No data, code or JSON was changed, and nothing was committed.

### Comparison, prompt 1: Plan (2026-12-28, Claude Fable 5.2)

On the laptop; read-only except for this file. To size the outputs, ran a rough count (scratchpad `dry.py`) on the 147 FRBs that are in both the December sheet and `public_hosts.csv`, with the draft tolerances and the rules agreed in Linking: 1576 values agree, 299 differ, 411 are only in the sheet and 36 only in the repo. The count is approximate: it does not yet use the reference crosswalk, group the dependent rows, or classify causes. It joins `20261031A`/`B` and treats the remaining sentinels as "no value".

Wrote the plan in Q&A / Comparison: four outputs in `website/` (a report, a CSV of differences with recommendations and decision columns, a CSV of one-sided values, and the script), the columns of the differences file, the cause classes behind the recommendations, and QC1 to QC8. No output file was written, no data or code was changed, and nothing was committed.

### Comparison, prompt 2: Plan, second round (2026-12-28, Claude Fable 5.2)

On the laptop; read-only except for this file. Read the answers to QC1–QC8. To see what the 0.1″ position tolerance does, counted the position separations again (scratchpad `dry2.py`), with an allowance for the rounding of each coordinate: 53 host and 21 FRB positions exceed 0.1″ (17 and 12 exceeded 0.5″), and 12 and 4 of them agree within rounding. Counted the links in the sheet's `References` tab (104 ADS, 7 ATel, about 24 arXiv records) to see how many DOIs are known. This was a sizing count; the comparison itself was not run and no output was written.

Wrote the second round in Q&A / Comparison: what is settled, the effect of the 0.1″ tolerance, the layout of the new paper list (`reconcile_papers.csv`), a `confidence` column, the default leanings, and QC9 to QC14. Nothing else was changed, and nothing was committed.

### Comparison, prompt 3: The comparison (2026-12-28, Claude Fable 5.2 with four Claude Opus agents)

- **Read** the answers to QC9 to QC14: the repo takes over, non-rounding host shifts within 0.5″ are `different measurement`, the ADS link is enough, the paper list covers both scopes, and PDFs go in `~/Astronomy/FRB/website/papers/`.
- **Wrote a shared helper** (loaders, sentinels, tolerances, reference crosswalk) and gave four Opus agents one part each: the host tab, the FRB tab, the derived tab with the repo self-check, and the paper catalogue with the one-sided FRBs. Each agent wrote a module, checked 8 to 13 records by hand against the raw files, and reported.
- **Fixed after the agents' reports:** the crosswalk paired the repo's `Connor2025` with `Connor2024`, but the December sheet uses `Connor2025`; added the old code `Muller25`.
- **Wrote (Fable)** `prompts/reconcile_website.py`, which turns the records into recommendations and writes `website/reconcile_report.md`, `reconcile_differences.csv` (271 rows), `reconcile_ingest.csv` (445 rows) and `reconcile_papers.csv` (80 rows). The agents' modules are in `prompts/reconcile_lib/`.
- **Result:** 1448 agree, 271 differ (7 repo should change, 95 open, 26 sheet-side errors, 143 nothing to do), 414 sheet-only values, 31 repo-only values.
- **Not done:** no paper was opened, so the 95 open rows stay `check paper`. No repo data, JSON or sheet was changed; nothing was rebuilt, tested or committed. `website/link_sheet_and_repo.md` still describes the October state.
- **Caveat:** some causes and the `OVERRIDE` table in the script are hand diagnoses for individual FRBs of this export.
- **New files for Xavier to add:** `prompts/reconcile_website.py`, `prompts/reconcile_lib/` (9 files), and the four files in `website/`.
- **Questions** QC15 to QC19 are in `Q&A/Comparison`.

### Comparison, prompt 4: New prompt doc for the differences (2026-12-28, Claude Fable 5.2)

- **Read** the answers to QC15 to QC19: no Priority 1 change yet (literature first); the Sharma2024 paper and the Marnoch2026 P_host values each become prompts; a first set of PDFs is downloaded; the 25 sheet-only FRBs wait.
- **Wrote** `prompts/reconcile_for_differences.md` with Goals, Context (what was done, the products, the priorities, decisions already made, papers, machine and git rules), prompts, and empty Q&A and Logs sections.
- **Prompts in the new doc:** Setup (1), Priority 1 (3), Priority 2 (9, one quantity at a time), Missing data (4), Wrap-up (1). Priority 3 and the sheet-only FRBs are left out.
- **Noted:** `reconcile_website.py` and `reconcile_lib/` now live in `website/`; they run from there, but their docstrings and the report still say `prompts/`. Running the script rewrites the CSVs, so the first prompt of the new doc sets up a separate decisions file.
- **PDFs in `~/Astronomy/FRB/website/papers/` today:** Glowacki2024, Gordon2023, Gordon2025, Marnoch2026, Scott2025, Shannon2025, Sharma2024, Sherman2024.
- **Changed:** only this file and the new doc. No data, script or output was touched.
