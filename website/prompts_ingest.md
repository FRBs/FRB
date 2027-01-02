# Ingest the Missing Data

## Goals

The Italian spreadsheet has values that the FRB Repo lacks, for hosts that are already in the Repo. This doc fills them in:

1. Settle the stellar masses of the DSA hosts.
2. Take the missing values from their papers, one paper at a time, into literature tables (hosts) and `FRBs_base.csv` (RMs).
3. Say what can be done with the values that have no usable source.

These prompts were Part 7 of `prompts_build.md`. They keep their numbers (7.1 to 7.7), because other docs refer to them.

**The main concern is the same as in the rebuild: a build must not change a part of a JSON that it should not touch.** So every step is small, nothing is written into the Repo before it has been compared with what we expect, and Xavier commits after each step.

Also, we are not to include any data that is not verified by a PDF of the paper
as published, not from `arxiv`.

## Context

### The other docs

| Doc | What it covers |
|---|---|
| `prompts_differences.md` | The comparison of the Repo with the sheet, and the decisions on the differences (questions QP…). Its Wrap-up prompt comes after this doc |
| `prompts_build.md` | The rebuild of all FRB and host JSONs from the tables (Parts 1 to 6, questions QB…), and the tools that this doc uses |

### State on 2026-12-30

| Item | State |
|---|---|
| `frb/data/FRBs/FRBs_base.csv` | 236 FRBs, with the approved values and the columns `Coord_ref`, `DM_ref` and `RM_ref` |
| `frb/data/Galaxies/public_hosts.csv` | 148 hosts, with the approved values and the columns `Coord_ref`, `P_Ox_ref`, `z_err`, `z_type` and `z_ref` |
| FRB JSONs (236) | Rebuilt: all agree with the table |
| Host JSONs (148) | 141 rebuilt. The 7 hosts that moved are in progress (Part 5 of `prompts_build.md`): 6 are built into staging and wait for the review (prompt 5.3), and 20211203C waits for the NOIRLab server |
| Final check of the rebuild | Not done yet (prompt 6.1 of `prompts_build.md`) |
| Missing data | Nothing ingested yet |

**When to start.** Prompts 7.1, 7.2, 7.3 and 7.6 change no data, and can run now. Finish the rebuild (prompt 6.1 of `prompts_build.md`) before the first prompt 7.4, so that each paper changes a few keys on top of a clean state (QP53).

### What is missing

From `website/reconcile_ingest.csv`: 443 values that only one side has. It has the FRB, the quantity, the value, the error, the reference and a `suggested_action` for each.

| `suggested_action` | Values | Where in this doc |
|---|---|---|
| ingest from paper | 256 | Prompts 7.2 to 7.5 |
| find the source first | 91 | Prompt 7.6 |
| ingest from repo table | 30 | Prompt 7.1 (stellar masses of the DSA hosts) |
| none: the build fills it (IRSA query) | 35 | Nothing to do: E(B-V) |
| none: the repo value goes to the website | 31 | Nothing to do: only the Repo has them |

The 256 values to ingest from papers:

| Quantity | Values |
|---|---|
| Line fluxes (Hα 31, Hβ 28, [NII] 29, [OIII] 28, [SII] 8, [OII] 3) | 127 |
| Stellar mass | 60 |
| SFR (nebular 20, SED 19) | 39 |
| RM | 32 |
| Gas metallicity | 22 |
| P(O\|x) | 4 |
| Redshift, and its photometric flag | 2 |

### Already known, from the earlier docs

- **20231230A:** its four line fluxes in the sheet belong to 20231230**D** (Muller2026, Table 2). They are listed under the wrong FRB in `reconcile_ingest.csv`.
- **Hβ of 20200906A** must not be ingested. The build leaves it out on purpose, through `Bad_EM_lines` (QP3).
- **RMs of repeaters:** take the latest burst in Ng2024 (code `Ng2025` in the Repo since prompt 7.4, QI60), with a note on the website that the RM varies (QP44). Four of the RMs to ingest come from that paper: 20190110C, 20190208A, 20190303A and 20200223B.
- **`Mstar` of 20220207C, 20220319D and 20221012A** does not agree with the sheet. The JSONs have the values of `sharma2024_derived.csv` until prompt 7.1 settles it.
- **20231229A** gets no survey photometry (QB7). Its paper gives r = 14.27 for the whole galaxy, which could be added as literature photometry.

### What can go wrong

| Risk | What happens | Guard |
|---|---|---|
| Two literature tables give the same quantity | The last one in `all_refs.csv` wins, and an existing value may be replaced | New tables go in a chosen place, and the audit shows the value that won |
| A literature table is matched by position, within 1″ | A wrong position in the table: the host does not get its values, with no warning | The audit flags every expected key that is missing |
| A build queries the surveys | A survey that is down is skipped with only a warning, and its bands are lost | Build with `keep_photom` or `skip_surveys`: no survey is queried |
| `$FRB_GDB` is missing or incomplete | The host loses `neb_lines`, `derived` or `morphology` | `check_gdb.py` before the build; the audit flags every lost key |
| A value is copied from the sheet with its error | A wrong number enters the Repo | Each value is checked against the PDF first (prompt 7.3) |
| Laptop and `profx` both change files | A pull overwrites work, or a commit has mixed changes | One machine at a time; commit and push before changing machine |

### The guards

Every build follows the same five rules as the rebuild.

1. **Staging.** A build writes its JSONs to a folder outside the Repo, with `--out_path`. The Repo is not touched.
2. **Expected changes.** Before a build, `website/build_expected.csv` lists what should change: for each FRB or host, the key, the old value and the new value. It is made from the tables and the paper, not from the build.
3. **Audit.** `website/build_audit.py` compares each staged JSON with the committed one, key by key, and writes a report to `website/build_reports/`.
4. **Promote.** Only JSONs with no `unexpected` and no `expected but missing` entry are copied into the Repo.
5. **Small batches, one commit each.** One paper is one batch. Xavier commits it after reading its report, so `git` can undo any paper on its own.

**Stop rule:** if an audit shows anything unexpected, the work stops. Claude explains it in the Q&A, and nothing is promoted until Xavier answers.

### Tools

| Tool | Use |
|---|---|
| `frb_build Hosts --frb … --options … --out_path …` | Builds host JSONs. The options that each host had in the rebuild are in `website/build_batches.csv` |
| `frb_build FRBs --frb … --out_path …` | Builds FRB JSONs (for the RMs) |
| `website/check_gdb.py` | Checks that the files a host needs are in `$FRB_GDB` |
| `website/build_audit.py` | Audits a staging folder; with `--promote` it copies the JSONs that passed |
| `website/reconcile_website.py` | Compares the Repo with the sheet. It rewrites `reconcile_report.md` and three CSVs, `reconcile_ingest.csv` among them, so do not type anything into those |

The options that matter here:
- **`keep_photom`** keeps the survey magnitudes of the JSON and queries no survey. It stops if the host moved by more than 0.5″.
- **`skip_surveys`** queries no survey and keeps no survey magnitudes. It is for the hosts that have none.
- **`keep_morphology`** keeps the morphology of the JSON, for the hosts whose Galfit file is missing.

So no build in this doc needs the survey servers (NOIRLab, Pan-STARRS, SDSS). A host with no E(B-V) in its JSON may need IRSA.

### Machines and rules

- **Laptop:** the Repo is at `~/Astronomy/FRB/FRB` (branch `web_page_reconcile`). The PDFs are in `~/Astronomy/FRB/website/papers/`. It has no `$FRB_GDB`, so it can only build hosts without their pPXF, CIGALE and Galfit products.
- **`profx`:** the Repo is at `/mnt/tank/Astronomy/FRBs/FRB`, the staging folders are in `/mnt/tank/Astronomy/FRBs/staging/`, and `$FRB_GDB` is `/mnt/tank/Astronomy/Galaxy_DB/`. The real host builds run here, and Xavier runs them. Use `conda activate astro` in every new terminal, or `frb_build` is not found.
- **Git:** Xavier runs all git write commands. Claude may run read-only git and `gh` commands, and opens the PR only when asked.
- **JSONs in the Repo:** Claude does not write them, on either machine. It writes to staging, and Xavier runs the promote step.
- **Tables:** Claude edits `FRBs_base.csv`, `public_hosts.csv` and the literature tables only in a prompt that says so.
- **Papers:** a value is taken only from a paper that Claude has read, in its published version. The only exceptions are Dong2026 and Dial2026, which are read on arXiv and may be revised later (QI5), and the RM of 20221022A, which is from the preprint of McKinven2025 (QI23). The RMs of Verdi2026 wait for the answer on their sign (QI6). No ATels (QI11).
- **Questions for authors** are collected in `website/questions_to_ask.md`. Xavier sends them.

## Prompts

Each prompt ends with "Log your work": answers and questions go in the matching `Q&A` section, and a short entry in `Logs`. Questions are numbered `QI1`, `QI2`, and so on.

7.1. **Stellar masses of the DSA hosts.** `sharma2024_derived.csv` has `Mstar` for all 30 hosts (prompt 8b of `prompts_differences.md`), and 27 agree with the sheet. Read Sharma2024 and Law2024 for the other three (20220207C, 20220319D, 20221012A), and say which value is right. Explain how the stellar mass, the total formed mass and their errors in the paper relate to `sharma2024_orig.csv` and `sharma2024_derived.csv`. Also say what to do with the notebook `Massage_Sharma2024.ipynb`, which would bring back the older fits of 20221027A and 20221029A. Change no data.
Use Opus. Log your work.

7.1b. **Repair the notebook.** I have answered QI1 to QI3. Repair `Massage_Sharma2024.ipynb`: make `Mstar` and its errors from `logMstar`, as for `Mtotal`, and add a cell that replaces the values of 20221027A and 20221029A by those of Suppl. Table 6 of Sharma2024, and says why. Run it in a temporary folder, and compare its table with `sharma2024_derived.csv`: all values must be equal. Put it in the Repo only then. Change no data: `sharma2024_orig.csv` and `sharma2024_derived.csv` stay as they are.
Use Opus. Log your work.

7.2. **Plan.** For the 256 values to ingest from papers: group them by paper and quantity, say which PDFs are needed, and propose the literature tables to create or extend, their place in `all_refs.csv`, and the changes to `FRBs_base.csv` for the RMs. For each table say which existing value it would replace in a JSON, if any. Flag the cases that need care: the RM sign in Verdi2026, upper and lower limits on the nebular SFR, values without an error, and the possible copy between 20230526A and 20231226A. Propose the order of the papers, the safest first. Change no data.
Use Opus. Log your work.

7.2b. **Line fluxes: code change.** I have answered QI4 to QI11. Change the build so that it can read tables of line fluxes with blank cells and upper limits. No table of values and no JSON changes in this prompt, except where (v) says so.
(i) **Blank cells.** In `build_hosts.py`, skip a line whose value is blank in a `_nebular.csv` table, as is done for the derived values. A value with a blank error gets −999 ("no error").
(ii) **Upper limits.** A line with an error of 999 is an upper limit (3σ), as for the derived values. Compute no `AV_nebular` if Hα or Hβ is a limit. If the SFR comes from a line that is a limit, set `SFR_nebular_err` = 999. Also check the other code that uses these errors: `calc_lum` and `calc_logOH` in `nebular.py`, and `frb/figures/galaxies.py`. An error of −999 keeps its meaning.
(iii) **[OII].** Add the key `[OII] total`, the sum of the doublet, to `valid_neb_lines` in `defs.py` (QI7).
(iv) **SFRs that a paper calls unreliable.** Add a column `Skip_SFR_nebular` to `public_hosts.csv`, `True` for 20200223B only, with the reason in `Comments`. For such a host the build does not compute `SFR_nebular` from the lines (QI10). It has no effect until the lines of Ibik2024 are in.
(v) **20190523A.** Prepare, but do not build into the Repo: in `heintz2020_nebular.csv`, change the error of its Hβ from −999 to 999, because Heintz2020 has < 3e-18. List the expected changes in `build_expected.csv`: `Hbeta_err` from −999 to 999, and a new `SFR_nebular_err` = 999. The SFR itself (0.085) must not change. Do this last, after (vi).
(vi) **Proof that nothing else changes.** Update `build_expected.py`, which predicts the lines, A_V and SFR with its own code. Then build all 148 hosts on the laptop into two staging folders, with the old and the new code, as in prompt 3.4 of `prompts_build.md`, with every query blocked. The two sets must be identical. The laptop has no pPXF products, so cover those hosts with tests or with stand-in files.
(vii) **Tests** in `frb/tests/test_build.py`: a blank cell, a limit on Hα, a limit on Hβ, a value without an error, `[OII] total`, and `Skip_SFR_nebular`. Run the offline tests.
(viii) Update the comments in `defs.py` and the notes on the table format in `website/link_sheet_and_repo.md`, and write the commands for 20190523A in prompt 7.2c.
If a step would change any other JSON, stop and tell me.
Use Opus. Log your work.

7.2c. **Xavier builds 20190523A.** (The commands are written by prompt 7.2b. They run on `profx`, because this host has CIGALE and Galfit files.) Audit, promote, commit and push. Commit and push the edits of prompt 7.2b on the laptop first.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB
python website/check_gdb.py 5

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/limit_20190523A
ls $FRB_STAGE
frb_build Hosts --frb 20190523A --options keep_photom --out_path $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20190523A
```

Expected:
- (a) Nothing from `git status`; `/mnt/tank/Astronomy/Galaxy_DB/`; then `18 of 18 hosts have all their files` (20190523A is in batch 5).
- (b) `ls` says that the folder does not exist; then `All done!`. If an IPython prompt opens, the Galfit file is missing: type `exit`, and stop.
- (c) `1 JSONs: 1 passed`. The report `website/build_reports/limit_20190523A.md` has 2 expected changes, and 0 unexpected and missing. **If it does not pass, do not promote.**

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20190523A --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies/20190523A website/build_reports/limit_20190523A.md
git commit -m "20190523A: Hbeta and SFR_nebular are upper limits"
git push
```

Expected (d): `Promoted: 1`; the JSON and the new report; and a diff with `Hbeta_err` from -999.0 to 999.0 and a new `SFR_nebular_err` of 999.0. The last digit of other numbers may differ by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies/20190523A`.

Do not run the audit again after the commit.

7.3. **One paper: check.** I have approved the plan and downloaded the PDF of [paper]. Check the sheet values of [paper] against the PDF, value by value. List the ones that agree, the ones that differ, and the ones that are not in the paper. Change no data.
Use Opus. Log your work.

7.4. **One paper: table and trial.** I have answered your questions on [paper]. Write its literature table and its entry in `all_refs.csv`, and add the new keys to `build_expected.csv`. Build the affected hosts into a staging folder on the laptop, as in prompt 3.4 of `prompts_build.md`, and run the audit: only the new keys of these hosts may change. Add a test if the table has a new kind of value. Write the commands for `profx` in prompt 7.5.
Use Opus. Log your work.

7.5. **Xavier builds the hosts of the paper.** (The commands are written by prompt 7.4.) Audit, promote, commit and push.

**Gordon2025** (17 hosts). On `profx`, in one terminal. Commit and push the edits of prompt 7.4 on the laptop first. Prompt 7.2c can run before or after this, but commit one before starting the other. 20240312D is one of the hosts that moved, so it is built with `skip_surveys` (prompt 5.1 of `prompts_build.md`).

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/gordon2025
export HOSTS=20220725A,20220918A,20221106A,20230902A,20231226A,20231230D,20240117B,20240201A,20240203C,20240210A,20240304A,20240310A,20240318A,20240525A,20240615B,20241027B
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
frb_build Hosts --frb 20240312D --options skip_surveys --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS,20240312D
```

Expected:
- (a) Nothing from `git status`; `/mnt/tank/Astronomy/Galaxy_DB/`. These hosts need no file from it.
- (b) `ls` says that the folder does not exist; then `All done!` twice, and `17`.
- (c) `17 JSONs: 17 passed`. The report `website/build_reports/gordon2025.md` has 79 expected changes, and 0 unexpected and missing: 4 for each host (`Mstar`, `Mstar_loerr`, `Mstar_uperr`, `Mstar_ref`), and 11 for the move of 20240312D. If its move is committed before, there are 68. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell me.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS,20240312D --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/gordon2025.md
git commit -m "Stellar masses of Gordon2025 (17 hosts)"
git push
```

Expected (d): `Promoted: 17`; only `?? website/build_reports/gordon2025.md`; then `17 files changed`. The last digit of some magnitudes may change too, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Pastor-Marazuela2026** (1 host, 20230503E). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/pastormarazuela2026
ls $FRB_STAGE
frb_build Hosts --frb 20230503E --options keep_photom --out_path $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20230503E
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!`. `No pPXF file to read` is normal: this host has none.
- (c) `1 JSONs: 1 passed`. The report `website/build_reports/pastormarazuela2026.md` has 8 expected changes, all in `redshift`, and 0 unexpected and missing. If anything else appears, stop and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20230503E --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies/20230503E/FRB20230503E_host.json website/build_reports/pastormarazuela2026.md
git commit -m "Photometric redshift of 20230503E (Pastor-Marazuela2026)"
git push
```

Expected (d): `Promoted: 1`; then only the host JSON and the report. The diff has the new `redshift` section, and perhaps the last digit of the four offsets, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies/20230503E`.

Do not run the audit again after the commit.

**Bhardwaj2024** (4 hosts). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/bhardwaj2024
export HOSTS=20181220A,20181223C,20190418A,20190425A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!`, and `4`. These hosts have no pPXF, CIGALE or Galfit file.
- (c) `4 JSONs: 4 passed`. The report `website/build_reports/bhardwaj2024.md` has 12 expected changes, 3 for each host (`SFR_nebular`, `SFR_nebular_err`, `SFR_nebular_ref`), and 0 unexpected and missing. If anything else appears, stop and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/bhardwaj2024.md
git commit -m "Nebular SFRs of Bhardwaj2024 (4 hosts)"
git push
```

Expected (d): `Promoted: 4`; then only the four host JSONs and the report. The diff has the three new keys in each host, and the last digits of some offsets, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Rajwade2022, Gordon2024 and Glowacki2024** (3 hosts, one batch). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first. This can run before or after the build of Bhardwaj2024, but commit one before starting the other.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB
ls $FRB_GDB/MeerTRAP/rajwade2022/HG20201123A_Goodman_ppxf.ecsv

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/rajwade_gordon_glowacki
export HOSTS=20201123A,20220610A,20230718A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`; `/mnt/tank/Astronomy/Galaxy_DB/`; and the name of the pPXF file. If `ls` does not find it, stop: 20201123A would lose its line fluxes.
- (b) `ls` says that the folder does not exist; then `All done!`, and `3`.
- (c) `3 JSONs: 3 passed`. The report `website/build_reports/rajwade_gordon_glowacki.md` has 16 expected changes (4 for 20201123A, 8 for 20220610A, 4 for 20230718A), and 0 unexpected and missing. If anything else appears, stop and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/rajwade_gordon_glowacki.md
git commit -m "Derived values of Rajwade2022, Gordon2024 and Glowacki2024 (3 hosts)"
git push
```

Expected (d): `Promoted: 3`; then only the three host JSONs and the report. The diff has the new keys in `derived`, and the last digits of some offsets and magnitudes, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**McKinven2025** (20221022A: its FRB JSON and its host JSON). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, and commit any other build before starting this one.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build both JSONs into one staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/mckinven2025
ls $FRB_STAGE
frb_build FRBs --frb 20221022A --out_path $FRB_STAGE
frb_build Hosts --frb 20221022A --options skip_surveys --out_path $FRB_STAGE
ls $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20221022A
```

Expected:
- (a) Nothing from `git status`.
- (b) The first `ls` says that the folder does not exist; then `All done!` twice; then `FRB20221022A.json` and `FRB20221022A_host.json`.
- (c) `2 JSONs: 2 passed`. The report `website/build_reports/mckinven2025.md` has 12 expected changes (5 for the FRB, 7 for the host), and 0 unexpected and missing. If anything else appears, stop and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20221022A --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/FRBs/FRB20221022A.json frb/data/Galaxies/20221022A/FRB20221022A_host.json website/build_reports/mckinven2025.md
git commit -m "RM, stellar mass and SFR of 20221022A (McKinven2025)"
git push
```

Expected (d): `Promoted: 2`; then only the two JSONs and the report. The diff has the RM in the FRB JSON, the new `derived` section in the host JSON, and the last digits of some offsets, by rounding. To undo (d) before the commit: `git restore frb/data`.

Do not run the audit again after the commit.

**Tendulkar2017** (1 host, 20121102A). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, and commit any other build before starting this one.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB
ls $FRB_GDB/*/*/HG20121102A_*

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/tendulkar2017
ls $FRB_STAGE
frb_build Hosts --frb 20121102A --options keep_photom --out_path $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20121102A
```

Expected:
- (a) Nothing from `git status`; `/mnt/tank/Astronomy/Galaxy_DB/`; and a list with `HG20121102A_CIGALE.fits` and `HG20121102A_WFC3_F160W_galfit.fits`, perhaps among others. This host needs both files.
- (b) `ls` says that the folder does not exist; then `All done!`.
- (c) `1 JSONs: 1 passed`. The report `website/build_reports/tendulkar2017.md` has 13 expected changes, and 0 unexpected and missing: 3 new keys for each of the 4 lines, and the error of [NII] 6584. If anything else appears, stop and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20121102A --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies/20121102A/FRB20121102A_host.json website/build_reports/tendulkar2017.md
git commit -m "Four more lines of 20121102A (Tendulkar2017), and [NII] 6584 as an upper limit"
git push
```

Expected (d): `Promoted: 1`; then only the host JSON and the report. The diff has the 13 changes, and the last digits of some other values, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies/20121102A`.

Do not run the audit again after the commit.

**Rajwade2024** (1 host, 20220717A). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the two new `rajwade2024_*.csv` tables, and commit any other build before starting this one.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/rajwade2024
ls $FRB_STAGE
frb_build Hosts --frb 20220717A --options keep_photom --out_path $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20220717A
```

Expected:
- (a) Nothing from `git status`. This host needs no CIGALE, pPXF or Galfit file.
- (b) `ls` says that the folder does not exist; then `All done!`.
- (c) `1 JSONs: 1 passed`. The report `website/build_reports/rajwade2024.md` has 6 expected changes, and 0 unexpected and missing: the value, error and reference of `Halpha` and of `SFR_nebular`. If anything else appears, stop and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20220717A --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies/20220717A/FRB20220717A_host.json website/build_reports/rajwade2024.md
git commit -m "Halpha flux and SFR of 20220717A (Rajwade2024)"
git push
```

Expected (d): `Promoted: 1`; then only the host JSON and the report. The diff has the 6 new keys, and perhaps the last digits of some offsets, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies/20220717A`.

Do not run the audit again after the commit.

**Muller2026** (12 hosts). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the three new `muller2026_*.csv` tables, and commit any other build (Rajwade2024 too) before starting this one.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/muller2026
export HOSTS=20220105A,20220610A,20220725A,20220918A,20221106A,20230526A,20230708A,20230902A,20231226A,20231230D,20240117B,20240201A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`. These hosts need no CIGALE, pPXF or Galfit file.
- (b) `ls` says that the folder does not exist; then `All done!`, and `12`. Two warnings are normal: a negative A_V for 20230526A (−1.72) and for 20230708A (−2.30).
- (c) `12 JSONs: 12 passed`. The report `website/build_reports/muller2026.md` has 204 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/muller2026.md
git commit -m "Line fluxes and derived values of Muller2026 (12 hosts)"
git push
```

Expected (d): `Promoted: 12`; only `?? website/build_reports/muller2026.md`; then `12 files changed`. The last digits of some offsets and magnitudes change too, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Ibik2024** (3 hosts). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the two new tables `ibik2024_nebular.csv` and `chang2015_derived.csv`, and commit any other build (Muller2026 too) before starting this one.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/ibik2024
export HOSTS=20190110C,20191106C,20200223B
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`. These hosts need no CIGALE, pPXF or Galfit file.
- (b) `ls` says that the folder does not exist; then `All done!`, and `3`. The message `Skip_SFR_nebular is True for HG20200223B` is normal.
- (c) `3 JSONs: 3 passed`. The report `website/build_reports/ibik2024.md` has 49 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/ibik2024.md
git commit -m "Line fluxes of Ibik2024 (3 hosts), and nebular SFRs computed from them"
git push
```

Expected (d): `Promoted: 3`; only `?? website/build_reports/ibik2024.md`; then `3 files changed`. The last digits of some offsets change too, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Dong2026 and Dial2026** (9 hosts, and the FRB JSONs of 20220529A and 20250227A). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the three new `dong2026_*.csv` tables.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into one staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/dong2026
export HOSTS=20220529A,20250206A,20250227A,20250316A,20250410E,20250507A,20250515A,20250704A,20250613A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options skip_surveys --out_path $FRB_STAGE
frb_build FRBs --frb 20220529A,20250227A --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`. These hosts have no survey photometry, and need no CIGALE, pPXF or Galfit file.
- (b) `ls` says that the folder does not exist; then `All done!` twice, and `11`. The message `Upper limit on ['Hbeta'] for HG20250704A: no AV from its lines` is normal.
- (c) `11 JSONs: 11 passed`. It also says `Not built (7)`, for the FRB JSONs of the other 7: that is right, because they do not change. The report `website/build_reports/dong2026.md` has 379 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies frb/data/FRBs website/build_reports/dong2026.md
git commit -m "Line fluxes, derived values and RMs of Dong2026, and Z_gas of Dial2026"
git push
```

Expected (d): `Promoted: 11`; then 9 host JSONs, 2 FRB JSONs and the report; then `11 files changed`. The last digits of some offsets change too, by rounding. To undo (d) before the commit: `git restore frb/data`.

Do not run the audit again after the commit.

**Lee-Waddell2023** (1 host, 20171020A). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the new table `leewaddell2023_derived.csv`, and commit any other build (Dong2026 and Dial2026 too) before starting this one.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/leewaddell2023
ls $FRB_STAGE
frb_build Hosts --frb 20171020A --options skip_surveys --out_path $FRB_STAGE
ls $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20171020A
```

Expected:
- (a) Nothing from `git status`. This host needs no CIGALE, pPXF or Galfit file.
- (b) `ls` says that the folder does not exist; then `All done!`, and `FRB20171020A_host.json`.
- (c) `1 JSONs: 1 passed`. It also says that the FRB JSON is not built: that is right, because it does not change. The report `website/build_reports/leewaddell2023.md` has 12 expected changes, and 0 unexpected and missing. **If the JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20171020A --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/leewaddell2023.md
git commit -m "Stellar mass, SFR and Z_gas of 20171020A (Lee-Waddell2023)"
git push
```

Expected (d): `Promoted: 1`; then only the host JSON and the report. The diff has the new mass, `SFR_photom` and `Z_gas`, and perhaps the last digits of some offsets, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Bhardwaj2021b** (1 host, 20181030A). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the new table `bhardwaj2021b_nebular.csv`. This build uses `keep_photom`, and not `skip_surveys`, because this host has photometry from the literature, which must stay as it is.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/bhardwaj2021b
ls $FRB_STAGE
frb_build Hosts --frb 20181030A --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20181030A
```

Expected:
- (a) Nothing from `git status`. This host needs no CIGALE, pPXF or Galfit file.
- (b) `ls` says that the folder does not exist; then `All done!`, and `FRB20181030A_host.json`.
- (c) `1 JSONs: 1 passed`. The report `website/build_reports/bhardwaj2021b.md` has 25 expected changes, and 0 unexpected and missing. **If the JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20181030A --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/bhardwaj2021b.md
git commit -m "Line fluxes and Z_gas of 20181030A (Bhardwaj2021b)"
git push
```

Expected (d): `Promoted: 1`; then only the host JSON and the report. The diff has the new `neb_lines` and `Z_gas`, and perhaps the last digits of some offsets, by rounding. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Ng2025 and McKinven2023** (12 FRB JSONs: nine new RMs, and the new code `Ng2025` in three others). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into one staging folder (which must not exist yet). No host is built
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/ng2025_mckinven2023
export FRBS=20190110C,20190208A,20190303A,20200223B,20191106C,20180814A,20181030A,20190417A,20181119A,20180916B,20200120E,20201124A
ls $FRB_STAGE
frb_build FRBs --frb $FRBS --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing
python website/build_audit.py $FRB_STAGE --kind frb --names $FRBS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!`, and `12`.
- (c) `12 JSONs: 12 passed`. The report `website/build_reports/ng2025_mckinven2023.md` has 60 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --kind frb --names $FRBS --promote
git status --short
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/FRBs website/build_reports/ng2025_mckinven2023.md
git commit -m "RMs of nine repeaters (Ng2025, McKinven2023), and the code Ng2025"
git push
```

Expected (d): `Promoted: 12`; then 12 FRB JSONs and the report; then `12 files changed`. To undo (d) before the commit: `git restore frb/data/FRBs`.

Do not run the audit again after the commit.

**Jahns-Schindler2026** (20240312D: its FRB JSON and its host JSON). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, with the two new `jahnsschindler2026_*.csv` tables. The FRB is built too, because its redshift changes.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build both JSONs into one staging folder (which must not exist yet). No survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/jahnsschindler2026
ls $FRB_STAGE
frb_build FRBs --frb 20240312D --out_path $FRB_STAGE
frb_build Hosts --frb 20240312D --options skip_surveys --out_path $FRB_STAGE
ls $FRB_STAGE

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names 20240312D
```

Expected:
- (a) Nothing from `git status`. This host has no photometry, and needs no CIGALE, pPXF or Galfit file.
- (b) The first `ls` says that the folder does not exist; then `All done!` twice; then `FRB20240312D.json` and `FRB20240312D_host.json`.
- (c) `2 JSONs: 2 passed`. The report `website/build_reports/jahnsschindler2026.md` has 19 expected changes (1 for the FRB, 18 for the host), and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names 20240312D --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/FRBs/FRB20240312D.json frb/data/Galaxies/20240312D/FRB20240312D_host.json website/build_reports/jahnsschindler2026.md
git commit -m "Redshift, P(O|x), SFRs and Halpha flux of 20240312D (Jahns-Schindler2026)"
git push
```

Expected (d): `Promoted: 2`; then only the two JSONs and the report. To undo (d) before the commit: `git restore frb/data`.

Do not run the audit again after the commit.

**The five RM papers** (Kumar2023, AnnaThomas2023, Tian2024, Zhang2026, Abbott2025: 5 FRB JSONs, no host). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first. The build of Jahns-Schindler2026 above is independent: it can run before or after.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into one staging folder (which must not exist yet). No host is built
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/five_rms
export FRBS=20180301A,20190520B,20240114A,20240209A,20250316A
ls $FRB_STAGE
frb_build FRBs --frb $FRBS --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing
python website/build_audit.py $FRB_STAGE --kind frb --names $FRBS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!`, and `5`.
- (c) `5 JSONs: 5 passed`. The report `website/build_reports/five_rms.md` has 32 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --kind frb --names $FRBS --promote
git status --short
git diff -- frb/data

# (e) Commit and push
git add frb/data/FRBs website/build_reports/five_rms.md
git commit -m "RMs of 20180301A, 20190520B, 20240114A, 20240209A and 20250316A"
git push
```

Expected (d): `Promoted: 5`; then only the 5 FRB JSONs and the report. To undo (d) before the commit: `git restore frb/data/FRBs`.

Do not run the audit again after the commit.

**The last seven papers** (Panther2023, Ravi2023b, Caleb2023, Caleb2026, Rao2027, Bruni2025, Eftekhari2025: 7 host JSONs, no FRB JSON). On `profx`, in one terminal. Commit and push the edits of prompts 7.3 and 7.4 on the laptop first, **with the six new tables** in `frb/data/Galaxies/Literature/`.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into one staging folder (which must not exist yet). No survey query.
#     keep_morphology is for 20200120E (M81), which has no Galfit file (QB6)
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/last_seven
export HOSTS=20190425A,20220912A,20210410D,20240304B,20200120E,20240114A,20240209A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom,keep_morphology --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --kind host --names $HOSTS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!`, and `7`.
- (c) `7 JSONs: 7 passed`. The report `website/build_reports/last_seven.md` has 61 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --kind host --names $HOSTS --promote
git status --short
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/last_seven.md
git commit -m "Lines, SFRs and metallicities of seven hosts (the last papers of the ingest)"
git push
```

Expected (d): `Promoted: 7`; then only the 7 host JSONs and the report. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

**Galfit sizes, the last lines, and Cassanelli2024** (26 host JSONs, and the FRB JSON of 20210603A). On `profx`, in one terminal. Commit and push the edits on the laptop first: seven new tables in `frb/data/Galaxies/Literature/`, and `cassanelli2023_derived.csv` renamed to `cassanelli2024_derived.csv` (`git add -A frb docs website` takes both).

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB

# (b) Build into two staging folders (which must not exist yet). No survey query.
#     20180301A needs its pPXF and CIGALE files in $FRB_GDB
export STAGE_H=/mnt/tank/Astronomy/FRBs/staging/sizes_lines
export STAGE_F=/mnt/tank/Astronomy/FRBs/staging/cassanelli2024
export HOSTS=20180301A,20181220A,20190417A,20210117A,20210320C,20210603A,20211203C,20220105A,20220725A,20220918A,20221106A,20230526A,20230708A,20230902A,20231226A,20231230D,20240117B,20240201A,20240203C,20240209A,20240304A,20240310A,20240318A,20240525A,20240615B,20250613A
ls $STAGE_H $STAGE_F
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $STAGE_H
frb_build FRBs --frb 20210603A --out_path $STAGE_F
ls $STAGE_H | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $STAGE_H --kind host --names $HOSTS
python website/build_audit.py $STAGE_F --kind frb --names 20210603A
```

Expected:
- (a) Nothing from `git status`; then the path of the data folder.
- (b) `ls` says that the folders do not exist; then `All done!` twice, and `26`. If an IPython prompt opens, type `exit`, and stop.
- (c) `26 JSONs: 26 passed`, with 183 expected changes, and `1 JSONs: 1 passed`, with 4. Both have 0 unexpected and missing. The reports are `sizes_lines.md` and `cassanelli2024.md` in `website/build_reports/`. **If a JSON does not pass, do not promote.** Commit and push the reports only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $STAGE_H --kind host --names $HOSTS --promote
python website/build_audit.py $STAGE_F --kind frb --names 20210603A --promote
git status --short
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies frb/data/FRBs website/build_reports/sizes_lines.md website/build_reports/cassanelli2024.md
git commit -m "Published Galfit sizes of 23 hosts, lines of three hosts, and Cassanelli2024"
git push
```

Expected (d): `Promoted: 26` and `Promoted: 1`; then only these 27 JSONs and the two reports. To undo (d) before the commit: `git restore frb/data/Galaxies frb/data/FRBs`.

Do not run the audit again after the commit.

**E(B-V) of the hosts without photometry** (QI87; 36 host JSONs, no FRB JSON). On `profx`, in one terminal. Commit and push the edits on the laptop first.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB

# (b) Build into a staging folder (which must not exist yet). No survey query, but IRSA is asked for each host
export STAGE=/mnt/tank/Astronomy/FRBs/staging/ebv
export HOSTS=20171020A,20181220A,20181223C,20190418A,20190425A,20210603A,20220529A,20220717A,20220831A,20221022A,20230521B,20230814B,20231007B,20231025C,20231202A,20231220A,20231229A,20240119A,20240123A,20240203C,20240213A,20240215A,20240229A,20240312D,20240318A,20240525A,20240615B,20241027B,20250206A,20250227A,20250316A,20250410E,20250507A,20250515A,20250613A,20250704A
ls $STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $STAGE
ls $STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $STAGE --kind host --names $HOSTS
```

Expected:
- (a) Nothing from `git status`; then the path of the data folder.
- (b) `ls` says that the folder does not exist; then `All done!`, and `36`. If IRSA does not answer, the build stops with an error: run the `frb_build` line again.
- (c) `36 JSONs: 36 passed`, with 36 expected changes (`photom.EBV`, one for each host), and 0 unexpected and missing. The report is `website/build_reports/ebv.md`. **If a JSON does not pass, do not promote.** Commit and push the report only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $STAGE --kind host --names $HOSTS --promote
git status --short
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports/ebv.md
git commit -m "Galactic E(B-V) of the 36 hosts without photometry"
git push
```

Expected (d): `Promoted: 36`; then only the 36 host JSONs and the report. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit. Then, on the laptop: `git pull`, and `python website/reconcile_website.py`, so that the report has the new values.

Repeat 7.3 to 7.5 for each paper. RMs go to `FRBs_base.csv` with their `RM_ref`, and only those FRB JSONs are rebuilt, as in Part 2 of `prompts_build.md`.

### Finishing up

7.6. **Values with no usable source (91).** For the sizes (`Reff`, `Reff_kpc`), the line fluxes with no reference, and the three SFRs marked `?`, say what can be traced to a paper and what should be dropped.
Use Opus. Log your work.

7.7. **Close.** Run `reconcile_website.py` and report what is still only in the sheet, and why. Then I go to the Wrap-up prompt of `prompts_differences.md`.
Use Opus. Log your work.


## Q&A

### Stellar masses of the DSA hosts (7.1)

#### Answers to prompt 7.1 (2026-12-30, Claude Fable 5.2)

**Result.** For all three hosts the Repo has the value of Sharma2024, and I recommend that it stays. The sheet has an older fit of the same group: Law2024 for two hosts, and Ravi2023 for the third. No number in the sheet is a typing error. No data are changed.

**The three hosts**

| Host | Repo (`sharma2024_derived.csv`) | Sharma2024, Suppl. Table 6 | Law2024, Table 3 | Sheet | Where the sheet value is from |
|---|---|---|---|---|---|
| 20220207C | 9.948 (+0.031, −0.033) | 9.95 (+0.03, −0.03) | 9.91 (+0.03, −0.02) | 9.91 ± 0.03, `Law2024` | Law2024 |
| 20220319D | 10.101 (+0.002, −0.004) | 10.10 (+0.00, −0.00) | 10.16 (+0.03, −0.06) | 9.93 ± 0.07, no reference | Ravi2023 (the discovery paper of this FRB), in its table of host properties: 9.93(7) |
| 20221012A | 10.959 (+0.020, −0.016) | 10.96 (+0.02, −0.02) | 10.99 (+0.02, −0.02) | 10.99 ± 0.02, `Law2024` | Law2024 |

All values are log M* in solar masses.

**Why Sharma2024**
- **It is the latest fit, by the same group.** Sharma2024 fits all 30 hosts again with one method. The 11 hosts of Law2024 are among them, and all 11 masses changed, by 0.01 to 0.24 dex.
- **The sheet already uses Sharma2024 for the other eight hosts of Law2024.** For example 20220914A: the sheet has 9.24 (Sharma2024), not 9.48 (Law2024). So with Law2024 for two hosts the sheet mixes two fits.
- **The JSON stays consistent.** `SFR_SED` and `AV_old` of these hosts are from the fit of Sharma2024. The mass should be from the same fit.
- **The differences are small:** 0.04, 0.17 and 0.03 dex. Only 20220319D differs by more than the errors.

**What differs between the fits.** All three use Prospector with a non-parametric star formation history.

| Paper | Hosts | Sampler | IMF | Data |
|---|---|---|---|---|
| Ravi2023 | 20220319D | `emcee` | not checked | Its own photometry of this galaxy |
| Law2024 | 11 | `emcee` | Chabrier | Mostly PS1, 2MASS and WISE. The paper says that the lack of UV data limits some fits |
| Sharma2024 | 30 | `dynesty` | Kroupa | More bands, with GALEX and WIRC where available |

**How the masses in the paper relate to the two tables**

| Quantity | Sharma2024 (paper) | `sharma2024_orig.csv` | `sharma2024_derived.csv` | Host JSON |
|---|---|---|---|---|
| Stellar mass now (the mass that survives) | log M* in Suppl. Table 6: median and 68% interval, two decimals | `logMstar`, `logMstar_errl`, `logMstar_erru`, four decimals | `Mstar`, `Mstar_loerr`, `Mstar_uperr`, linear | `Mstar`, with `Mstar_ref` = `Sharma2024` |
| Total mass formed | Not given. It is only a fit parameter (log M_f, Suppl. Table 4, prior 8 to 12) | `logmass`, `logmass_errl`, `logmass_erru` | `Mtotal`, `Mtotal_loerr`, `Mtotal_uperr`, linear | `Mtotal`, with `Mtotal_ref` = `Sharma2024` |

- **The paper's definition** (Methods): Prospector gives the mass formed. The stellar mass is that mass times the surviving fraction, which accounts for the mass lost in winds and supernovae.
- **`sharma2024_orig.csv`** is the table of the authors, with more digits than the paper. For 28 hosts its `logMstar` and errors round to the values of Suppl. Table 6; I checked all 30. The two others are 20221027A and 20221029A (older fits, QP51).
- **The mass formed is higher by 0.15 to 0.23 dex** (median 0.20). So 59% to 72% of the mass formed survives.
- **From log to linear:** `Mstar` = 10^`logMstar`. The errors are M × (10^`erru` − 1) and M × (1 − 10^−|`errl`|), both positive. The lower errors of the original table are negative. I converted the table back, and it returns the original values for all 28 hosts. `Mtotal` is made in the same way from `logmass`.
- **20221027A and 20221029A:** `Mstar` is from Suppl. Table 6, with two decimals, and `Mtotal` is blank.
- **All 30 host JSONs** already have the `Mstar` of the table. So the 30 "ingest from repo table" rows are done, and the next run of `reconcile_website.py` should list these three hosts as differences, not as missing values.

**Two things to know about these numbers**
- **The errors are statistical only, and some are tiny.** 20220319D has ±0.003 dex, which the paper prints as +0.00, −0.00. Real errors of SED masses are 0.1 dex or more. The website should not show them as the full error.
- **`Mtotal` cannot be checked against a published PDF,** because the paper does not give it. The same holds for the extra digits (QI2).

**The notebook `Massage_Sharma2024.ipynb`**

It makes `sharma2024_derived.csv` from `sharma2024_orig.csv`. I ran its steps in memory, without writing a file. If it is run today, it:
1. brings back the older fits of 20221027A and 20221029A: `SFR_SED` (2.55 and 44.9), `AV_old` of 20221029A (1.50) and `Mtotal` (1.4e10 and 1.7e11);
2. removes the three `Mstar` columns for all 30 hosts, because it does not make them.

All other numbers are the same as in the table of today. The outputs that are stored in the notebook are old (from before two of its fixes), so they do not show what it does now.

**I recommend to repair it, not to remove it** (QI3). It is the only record of how the table is made. The repair is small:
- make `Mstar` and its errors from `logMstar`, as for `Mtotal`;
- add one cell that replaces the values of the two hosts by those of Suppl. Table 6, and says why;
- run it into a temporary folder, and commit it only if the result is equal to the present table.

`sharma2024_orig.csv` stays as the authors sent it. Until the repair, the notebook should not be run.

**Papers**
- **Sharma2024:** the PDF in the folder, and its Supplementary Information from the Nature site. The supplement has Suppl. Table 6 and was not in the folder.
- **Law2024:** the published version (ApJ 967, 29), from the journal site. It was not in the folder.
- **Ravi2023** ([arXiv:2301.01000](https://arxiv.org/abs/2301.01000)): read on arXiv only. It only explains where the sheet value comes from; no Repo value depends on it.
- **I copied two PDFs into `~/Astronomy/FRB/website/papers/`:** `Law2024.pdf` and `Sharma2024_supplement.pdf`. Please remove them if you prefer your own downloads.

#### Questions

- **QI1. The three hosts.** Do you agree to keep the Sharma2024 values for 20220207C, 20220319D and 20221012A? I recommend yes. Then no table and no JSON changes, and the Wrap-up can report these three sheet cells to the Italian team (20220319D also has no reference there).
>A.  Yes

- **QI2. Values that are not in the published PDF.** Your new rule allows only data that are verified by the published paper. For the DSA hosts two things do not pass it strictly: `Mtotal` of 28 hosts (not in the paper at all), and the third and fourth decimals of `Mstar`, `SFR_SED` and `AV_old` (from the authors' table). I recommend to keep both, because they come from the authors and agree with the paper where it gives a value, and to keep `Mtotal` away from the website. The strict option is to blank `Mtotal` for all 30 hosts, as for the two of QP51. Which do you want?
>A. Keep both as you recommend

- **QI3. The notebook.** Shall I repair it as described above, in a short extra prompt (7.1b)? It changes the notebook only; `sharma2024_derived.csv` must come out the same. The other options are to remove the notebook, or to leave it with a warning in its first cell.
>A. Repair it as you recommend

#### Answers to prompt 7.1b (2026-12-30, Claude Opus 5.6)

**Done.** The notebook now makes the present `sharma2024_derived.csv`. In a run in a temporary folder, all 30 rows and 15 columns are equal, with the same column order. There are no new questions, and no table or JSON changed.

| Cell | Change |
|---|---|
| Names of the columns | `logMstar` and its errors become `Mstar`, `Mstar_loerr` and `Mstar_uperr` |
| Log to linear | `Mstar` is converted in the same way as `Mtotal` |
| New, with a note above it | The published values of 20221027A (`Mstar`, `SFR_SED`) and 20221029A (`Mstar`, `SFR_SED`, `AV_old`), and a blank `Mtotal` for both. It also rounds `Mstar` to six significant digits, as in the table |
| Choice of the columns | `Mstar` goes last, as in the table |

- **The notebook is safe to run again.** It writes over `sharma2024_derived.csv` in its folder. The values stay the same, but `git` will show all 30 rows as changed, because some numbers are written in another form (`12609600000.0` for `1.26096e+10`).
- **The stored outputs are new,** from this run.
- **Your answers QI1 and QI2 need no change in the Repo.** For the Wrap-up: report the stellar masses of 20220207C, 20220319D and 20221012A to the Italian team, and keep `Mtotal` away from the website.

### Plan (7.2)

#### Answers to prompt 7.2 (2026-12-30, Claude Opus 5.6)

**Result.** 118 of the 256 values can be checked now. 70 must wait, because their papers are only on arXiv. No planned value replaces one that is in a JSON today. The build needs a small code change first, because it cannot handle blank cells and upper limits in the tables of line fluxes.

| Status | Values | Papers |
|---|---|---|
| Ready to check: the published PDF is in the folder | 118 | Muller2026 (68), Gordon2025 (18), Ibik2024 (13), Tendulkar2017 (4), Bhardwaj2024 (3), McKinven2025 (3), Pastor-Marazuela2026, Rajwade2024 and Ryder2023 (2 each), Bhandari2022, Glowacki2024 and Rajwade2022 (1 each) |
| Published, PDF needed | 56 | 20 papers, listed below |
| Not published: only on arXiv | 70 | Dong2026 (54), Verdi2026 (15), Dial2026 (1) |
| Telegrams (ATels), not refereed papers | 2 | McKinven2022 (RM of 20220912A), Wang2025b (RM of 20250613A) |
| Do not ingest | 10 | See below |

**The plan for each value** is in a new file, `website/reconcile_ingest_decisions.csv`: one row per value, with `status`, `target_table`, `column_name`, `unit` and `note` (your answer to QS4). Prompt 7.3 fills in `paper_value` and `verdict`; `decision` and `decided_by` are yours. `reconcile_website.py` now reads this file and never writes it.

**1. The ten values not to ingest**

| Value | Why |
|---|---|
| 20230718A, stellar mass 8.9 (Glowacki2024) | It is the H I mass, 8.28e8 (Table 2). The paper gives no stellar mass |
| 20200906A Hβ, 20191228A Hβ, 20181112A Hα | Left out on purpose, with `Bad_EM_lines` |
| 20191228A, metallicity | It rests on the Hβ that is not detected, and has no error |
| 20190425A, P(O\|x) = 0.79 | It is from Panther2023, for the older localization of about 10′. Bhardwaj2024 only quotes it |
| 20181030A, P(O\|x) = 1 | The paper did not run PATH |
| 20181030A and 20190303A, SFR from the SED | The same quantity is in the JSON as `SFR_photom` |
| 20180301A, Hβ | Already in the JSON (QP50) |

**2. Tables, in the proposed order**

The safest come first: those that add few keys and need no code change. "New" is a new table. The place in `all_refs.csv` only matters where two tables have the same quantity.

| Step | Paper | Values | Tables | Place in `all_refs.csv` | Also changes |
|---|---|---|---|---|---|
| 1 | Gordon2025 | 18 M* | New: `gordon2025_kband_derived.csv` (17), `gordon2025_derived.csv` (20241027B) | After `gordon2023_photom.csv`, so that any later mass wins | Nothing |
| 2 | Pastor-Marazuela2026 | z and its type of 20230503E | `public_hosts.csv` | – | Nothing (corrected on 2026-12-31: a photometric redshift gives no offset in kpc, QB3) |
| 3 | Bhandari2022 | P(O\|x) of 20190614D (2026-12-31: it is for another galaxy, QI16) | `public_hosts.csv` | – | Nothing |
| 4 | Bhardwaj2024 | 3 SFR (4 with 20190425A, QI19) | Extend `bhardwaj2024_derived.csv` | No change | Nothing |
| 5 | Ryder2023 (replaced by Gordon2024, QI22), Rajwade2022, Glowacki2024 | 2, 1, 1 | New: one `_derived.csv` each | At the end | Nothing |
| 6 | McKinven2025 | M*, SFR; RM | New: `mckinven2025_derived.csv`; `FRBs_base.csv` | At the end | Nothing |
| 7 | **Code change** (point 4) | – | – | – | No JSON may change |
| 8 | Tendulkar2017 | 4 lines | Extend `tendulkar2017_nebular.csv` | No change | Nothing |
| 9 | Rajwade2024 | Hα, SFR | New: `rajwade2024_nebular.csv`, `rajwade2024_derived.csv` | At the end | Nothing |
| 10 | Muller2026 | 48 lines, 20 others | New: `muller2026_nebular.csv`, `muller2026_derived.csv` | After `muller2026_photom.csv` | New `AV_nebular` |
| 11 | Ibik2024 | 12 lines, 1 SFR | New: `ibik2024_nebular.csv`; extend `ibik2024a_derived.csv` | Next to `ibik2024a_derived.csv` | New `AV_nebular`; see point 5 |
| 12 | The RMs whose PDFs are needed | 12 | `FRBs_base.csv` | – | Only FRB JSONs |
| 13 | The other papers, as their PDFs arrive | 44 | New or extended, see the CSV file | At the end | – |
| 14 | Dong2026, Verdi2026, Dial2026 | 70 | See the CSV file | – | When they are published |

**3. What would be replaced in a JSON: nothing.** I compared every planned key with the present host JSONs and `FRBs_base.csv`. Two cases to keep in mind:
- **20220105A:** Muller2026 also has a metallicity for it, which the sheet does not list. The JSON has `Z_gas` from Gordon2023. I would leave it out of the table, or it would replace that value.
- **The published nebular SFRs stay.** The build computes an SFR from new line fluxes, but the tables of derived values are read later and win: Ibik2024 (20190110C, 20191106C), Bhardwaj2021b, Niu2022 (20190520B), Mahony2018 (20171020A) and Ravi2023b.

**4. The code change (step 7).** I read `build_hosts.py` and tested the first point:
- **A blank cell in a `_nebular.csv` table is written to the JSON as `NaN`,** which is not valid JSON. The tables of derived values skip blanks; the line fluxes do not.
- **An upper limit counts as a detection.** The build computes A_V and the SFR from it. This already happens for 20190523A: Hβ < 3e-18 gives an SFR of 0.085 without a flag.
- **Proposal:** skip blanks; use error = 999 for upper limits of lines, as for the derived values; compute no A_V when Hα or Hβ is a limit; and mark an SFR from a limit as a limit. `heintz2020_nebular.csv` stays as it is, so that no JSON changes in this step. 20190523A is QI9.

**5. Cases that need care**

- **The RM sign in Verdi2026: change it.** 17 FRBs are in both Sherman2024 (which the Repo uses) and Verdi2026. All 17 have the same size and the opposite sign. The sheet has the 15 new values as printed in Verdi2026, so they do not match the signs in the Repo or in the rest of the sheet. I read this on arXiv, and the paper does not mention it. Which of the two follows the usual convention is a question for the authors (QI6).
- **Limits on the nebular SFR:** upper limits for 20220610A (< 0.3), 20220918A (< 0.09) and 20240117B (< 1.2): `SFR_nebular_err` = 999. Lower limit for 20220717A (0.65): −998.
- **Values without an error:** in the sheet, 64 of the 246 values have no error, or 0. Some of them are upper limits, which the sheet does not mark for the lines. The 18 masses of Gordon2025 have none in the paper. They get −999 ("no error"), and I would not invent one. For M* of 20221022A (± 0.90) the sheet has an error that I did not find in the paper. (Corrected on 2026-12-31: the one of 20201123A, ± 0.30, is in Rajwade2022, Section 5.3.2.)
- **20230526A and 20231226A: not a copy.** Muller2026 prints both, with different errors and different Hβ, [NII] and [OIII]. Hα is almost the same (88.01 ± 0.71 and 88.0 ± 1.2) and so is the redshift, so the same SFR (0.359) follows. But two things about 20230526A look odd: Hα/Hβ = 1.6, where 2.9 is the minimum without dust, and a larger mass in Gordon2025 (10.73, against 10.34) although it is 2 mag fainter in *R*. 20230708A has a low Hα/Hβ too (1.3). You are a coauthor of Muller2026, so you may be able to ask (QI8).
- **The SFRs of Muller2026 are close to those without a correction for dust in the host.** The Repo's own SFRs have that correction. For 20221106A the Repo method gives 4.9 (A_V = 3.1), and the paper 0.54. (Added on 2026-12-31: they also seem to use the wrong distance, see the answers to prompt 7.3 for Muller2026.)
- **20200223B:** the paper says that its SFR is not reliable ("N/A"). With its lines in the table, the build would compute one (2.9). The same happens for 20210410D (Caleb2023) and the Dong2026 hosts.
- **Gordon2025, method of the masses:** 17 of the 18 are from the *K* band with one mass-to-light ratio (0.6). Only 20241027B is from Prospector. So I propose two tables, with the references `Gordon2025_Kband` and `Gordon2025`, as for `Leung2025b_CIGALE`.
- **[OII]:** the three values (20171020A, 20181030A, 20190520B) seem to be the sum of the doublet. The Repo has only the two single lines (QI7).
- **Metallicity:** the sheet has log(Z/Z☉), and the JSONs have Z/Z☉ (linear). The papers give 12 + log(O/H), with 8.69 for the Sun. The methods differ between papers, so the values are not one uniform set.
- **SFR from radio data:** 20230718A and 20221022A go to `SFR_radio`, not `SFR_SED`.
- **Extinction:** the line fluxes of Muller2026 and Ibik2024 are corrected for the Milky Way. Those of Tendulkar2017 and Rajwade2024 are not, and need it when the table is made.

**Errors in the sheet that I have already seen** (prompt 7.3 will check every value):

| Host | Quantity | Sheet | Paper |
|---|---|---|---|
| 20231230D | log Z (Muller2026) | +0.29 | −0.29 (8.4 − 8.69) |
| 20220918A | SFR limit | 0.009 | 0.09 |
| 20220610A | [OIII] limit | 2.0e-17 | 5.3e-17 |
| 20230708A | Hα | 1.42e-16 | 1.402e-16 |
| 20231230A | four lines | listed here | they belong to 20231230D |
| 20240304B | "nebular" SFR 0.15, gas metallicity | Caleb2025 | On arXiv: an SFR from the SED, and the metallicity of the stars |
| 20250515A | log M* | 9.74 | On arXiv: 9.53; 9.74 is the mass formed |

**6. RMs in `FRBs_base.csv` (32).** For each: `RM`, `RM_err` and `RM_ref`, and the paper is added to `refs` where it is missing. None of the 32 has an RM now.

| Status | FRBs |
|---|---|
| PDF in the folder | 20221022A (McKinven2025) |
| Published, PDF needed | 20190110C, 20190208A, 20190303A, 20200223B (Ng2024); 20180814A, 20181030A, 20190417A (McKinven2023); 20180301A (Kumar2023); 20190520B (AnnaThomas2023); 20240114A (Tian2024); 20240209A (Zhang2026); 20250316A (Cook2025) |
| ATels | 20220912A, 20250613A |
| Not published | The 15 of Verdi2026; 20220529A and 20250227A (Dong2026) |

Several of these are repeaters whose RM changes. The sheet gives 20000 without an error for 20190520B, whose RM changes sign, so one number says little.

**7. PDFs to download, with the most values first**

| Values | Papers |
|---|---|
| 8 to 11 each | Lee-Waddell2023 (10.1017/pasa.2023.27), Chen2025 (10.3847/1538-4357/adb84d), Bhardwaj2021b (10.3847/2041-8213/ac223b) |
| 2 to 4 each | Ng2024 (10.3847/1538-4357/adb0bc), Jahns-Schindler2026 (10.1093/mnras/stag2241), Panther2023, McKinven2023, Ravi2023b, Caleb2025 (10.1126/science.adz2675) |
| 1 each | Caleb2023, Kumar2023, AnnaThomas2023, Tian2024 (10.1093/mnras/stae2013), Zhang2026 (10.3847/1538-4357/aeb940), Cook2025, Rao2026 (10.3847/1538-4357/aec4cd), Li2025 (10.1126/science.adq3225), Ibik2024a, Bruni2025 (10.1051/0004-6361/202453233), Eftekhari2025 |

The names are those of the `pdf` column of `reconcile_papers.csv`, which also has the ADS links. Four of these papers were on arXiv when the sheet was made, and are published now: Ng2024, Jahns-Schindler2026, Rao2026 and Zhang2026.

#### Questions

- **QI4. The plan.** Do you approve the tables, the order, and the ten values not to ingest? With a yes I start with Gordon2025 (prompt 7.3).
>A.  Yes, I agree.

- **QI5. Papers that are not published.** Dong2026 and Verdi2026 are submitted to ApJ, and Dial2026 to MNRAS. I found no published version of any of them. By your rule their 70 values wait. I recommend this. The Repo already uses values from them (for example the DMs of Verdi2026, `dial2026_derived.csv`), and P(O|x) of Marnoch2026, also on arXiv. I would leave those as they are, and check them when the papers come out. Agreed?
>A.  Let's add these in but no others;  and we may revise them later.

- **QI6. The RM sign.** When Verdi2026 is published, shall I store its RMs with the sign changed, to match Sherman2024? I recommend yes. Before that, could you ask Vikram Ravi or Myles Sherman which sign is right? If it is that of Verdi2026, the 18 RMs of Sherman2024 in the Repo are the ones to change.
>A.  Do not put the RMs in yet, but do hold a separate file of "questions_to_ask.md" that I will ask later.

- **QI7. [OII].** Shall I add a key `[OII] 3727` for the sum of the doublet? I recommend yes. The alternative is to leave out the three values.
>A.  Yes, include this key

- **QI8. 20230526A and 20230708A.** Do you want to ask A. Muller about the low Hα/Hβ before we ingest these fluxes? I recommend to ingest them as published, and to ask in parallel.
>A.  Add this to the `questions_to_ask.md` file that I will ask later.

- **QI9. The code change.** Do you approve point 4? It would be a small prompt of its own (7.2b), with tests, before Tendulkar2017. Shall it also fix 20190523A, so that its Hβ and SFR are marked as upper limits? I recommend yes to both, with 20190523A as a separate batch, because it changes a JSON.
>A. Yes to both

- **QI10. SFRs that the paper does not give.** For 20200223B, 20210410D and later the Dong2026 hosts, shall the build keep the SFR that it computes from the published lines? I recommend no for 20200223B, because the paper calls it unreliable, and yes for the others. This needs a small switch in the build, in the same prompt as QI9.
>A. Agreed as you suggest

- **QI11. ATels.** Do the two RMs from ATels pass your rule? They are published, but not refereed. I recommend to look for the same RMs in a refereed paper first, and to leave them out until then.
>A.  No ATels. Leave them out 

#### What follows from your answers (2026-12-31, Claude Opus 5.6)

- **The code change** is now prompt 7.2b, and the build of 20190523A is prompt 7.2c. I have only written them; no code is changed.
- **QI5:** I read "add these in but no others" as: the values of Dong2026 (54) and Dial2026 (1) are ingested from arXiv, and no other paper gets this exception. Verdi2026 has only RMs, and by QI6 those wait. So 173 values are ready to check, 56 need a PDF, 15 wait and 12 are dropped.
- **QI6 and QI8:** `website/questions_to_ask.md` has both questions, ready to send. The fluxes of 20230526A and 20230708A go in as published, as I recommended.
- **The order of point 2** stays. Dong2026 and Dial2026 come after Ibik2024, because Dong2026 also needs the code change.
- **`reconcile_ingest_decisions.csv`** has the new status of these values. The 12 dropped ones are signed `reject`, `JXP` (QI4, QI11).
- **Another upper limit without a flag:** [NII] 6584 of 20121102A (< 0.030 in Tendulkar2017, before the correction for extinction) also has the error −999. Your answer to QI9 covers 20190523A only, so I left it out of 7.2b. It fits in the step of Tendulkar2017, which changes the same table.

#### Answers to prompt 7.2b (2026-12-31, Claude Opus 5.6)

**Done.** The build now reads line-flux tables with blank cells and upper limits. With the old and the new code, all 148 host JSONs are identical. No JSON in the Repo changed, and there are no new questions.

| Point | What changed |
|---|---|
| (i) Blank cells | A line with a blank flux (or −999) is skipped. A blank error becomes −999 |
| (ii) Upper limits | No `AV_nebular` if Hα or Hβ has an error of 999. An SFR from a limit gets `SFR_nebular_err` = 999 |
| (iii) [OII] | New key `[OII] total`. `reconcile_ingest_decisions.csv` has the new name for its three values, and the comparison with the sheet reads the key |
| (iv) `Skip_SFR_nebular` | New last column of `public_hosts.csv`, `True` for 20200223B only. The reason in `Comments` is AGN contamination, from Ibik2024 |
| (v) 20190523A | The error of its Hβ in `heintz2020_nebular.csv` is now 999. Two rows are added to `build_expected.csv` |
| (vii) Tests | 7 new ones. All 78 offline tests pass |
| (viii) Notes | `defs.py`, and a table of the format in section 6 of `link_sheet_and_repo.md` |

**The proof (vi).** I built all 148 hosts with both codes, with every network call blocked.

| Check | Result |
|---|---|
| Old code against new code, before (v) | All 148 JSONs are identical |
| After (v) | Only 20190523A differs: `Hbeta_err` from −999 to 999, and the new `SFR_nebular_err` = 999. The SFR stays 0.0854 |
| `build_expected.py`, old against new | Same list before (v). Only the two rows are new after it |
| Audit of the staged 20190523A, without its CIGALE and Galfit files | Passed, with the 2 expected changes |

- **What the trial could not use:** the real files of `$FRB_GDB`. The 12 hosts with pPXF lines used stand-in files with the fluxes of their JSONs. CIGALE was left out of both sets, and the morphology was kept from the JSONs.
- **Moved hosts:** six hosts were built with `skip_surveys`, and two of these (20211203C and 20220610A) with the same invented E(B-V) in both sets.

**Choices that the prompt does not cover**
- **Hα is a limit and Hβ is detected:** the SFR still comes from Hα, so it is a limit.
- **Only Hβ is a limit:** the SFR from Hα is a value without a dust correction, as for a host without Hβ.
- **`Spec_scaled` = `False` and an SFR from a limit:** it stays an upper limit, with a warning. Before, it would have become a lower limit. No host has this now.
- **A word other than True or False** in `Spec_scaled` or `Skip_SFR_nebular` stops the build.
- **`calc_logOH`** returns nothing if one of its lines is a limit, and errors of −999 if a line has no error. **`calc_lum`** gives an error of 999 for a limit.
- **Figures:** the SFR-mass plot and the BPT plot draw limits with arrows. The BPT plot leaves out a galaxy whose Hα or Hβ is a limit.

**Seen, and not changed**
- **Two older problems in `frb/figures/galaxies.py`:** `sub_bpt` stops with an error unless it is given the SDSS data (`bptdat`), because `resource_filename` is not imported. `sub_sfms` cannot build the path of the PRIMUS files, which are not on the laptop either. I tested my edits with stand-in data.
- **`nebular.py` does not import `dust_extinction.parameter_averages`.** The build is not affected, because `photom.py` loads it. A script that only loads a host and computes a luminosity with dust stops with an error.
- **The SFR-mass plot draws a lower limit (−998) with a down arrow,** as if it were an upper limit. This concerns 20181030A, 20191228A and 20220912A.

**Until prompt 7.2c is done,** the JSON of 20190523A does not agree with its table.

### One paper at a time (7.3 to 7.5)

#### Gordon2025: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** All 18 stellar masses of the sheet are those of the paper (ApJ 993, 119, Table 3). None differs, and none is missing. But the paper's mass of 20230526A looks about 0.8 dex too high, so I recommend to leave it out for now (QI12). No data are changed.

| Agree | FRBs (log M* in solar masses) |
|---|---|
| From the *K* band (17) | 20220725A 11.26, 20220918A 9.85, 20221106A 11.27, 20230526A 10.73, 20230902A 10.25, 20231226A 10.34, 20231230D 10.96, 20240117B 10.85, 20240201A 10.22, 20240203C 9.50, 20240210A 10.33, 20240304A 9.99, 20240310A 9.97, 20240312D 10.69, 20240318A 10.31, 20240525A 10.82, 20240615B 11.11 |
| From Prospector (1) | 20241027B 11.55 |

- **These 18 are all the masses that are new in the paper** ("This Work" in Table 3). It takes the other 19 from Gordon2023, Bhardwaj2021, Eftekhari2025 and Muller2026.
- **Errors:** the paper gives none for a single host. It says that the method has a scatter of 0.1 to 0.3 dex. The plan was −999 ("no error"); Xavier then chose 0.3 dex for all of them (see the answers to prompt 7.4).
- **Method:** a *K*-band mass-to-light ratio of 0.6. For ten hosts the *K* magnitudes are those of Shannon2025, and for seven they are the paper's own, which it does not print.

**Check of the method.** I computed the masses again from the published *K* magnitudes, with the redshifts of the Repo.

| Hosts | *K* magnitude | Paper − mine |
|---|---|---|
| The ten with Shannon2025 | Shannon2025 | −0.02 to 0.00 dex |
| 20240117B | Muller2026 | −0.01 |
| 20231230D | Muller2026 | −0.10 |
| 20240203C, 20240318A, 20240615B | Not published | Not checked |
| 20240312D, 20240525A | Not published, and Tables 1 and 2 list no *K* image | Not checked |

So the masses are what the paper says they are. They are only as good as the *K* magnitudes, and two of those do not fit the other photometry in the JSONs:

| Host | HAWK-I Ks | VISTA Ks | Other bands | log M*, paper | log M* with VISTA |
|---|---|---|---|---|---|
| 20230526A | 17.13 ± 0.15 | 19.08 ± 0.19 | z = 19.90, J = 19.24 | 10.73 | 9.96 |
| 20240310A | 18.51 ± 0.07 | 19.36 ± 0.18 | J = 19.28, H = 19.27 | 9.97 | 9.64 |

- **20230526A:** the other bands follow a smooth curve down to the VISTA value, so the HAWK-I value is the odd one. The difference of 1.95 mag is close to the Vega to AB offset in Ks (1.85), but I cannot prove that this is the cause. It also explains why this mass is larger than that of 20231226A, although the galaxy is 2 mag fainter in *R* (prompt 7.2).
- **20240310A:** the difference in mass, 0.33 dex, is about the scatter of the method. I would ingest the published value.
- **20221106A** differs in the same direction (0.21 dex), within the scatter.
- **20230708A** has the same problem in its photometry: HAWK-I Ks = 18.75, and z = 22.32. Its mass is from Prospector in Muller2026, so I will look at it with that paper.

I also tried to check the five masses without a published *K* magnitude against 2MASS and VISTA, but the VizieR service did not work.

**For prompt 7.4:** two new tables, `gordon2025_kband_derived.csv` (17 hosts, or 16 without 20230526A; reference `Gordon2025_Kband`) and `gordon2025_derived.csv` (20241027B; reference `Gordon2025`). None of the 18 JSONs has a derived quantity now, so nothing is replaced.

#### Gordon2025: questions

- **QI12. The mass of 20230526A.** Shall I leave it out until the authors answer? I recommend yes. The other option is to ingest 10.73 as published, as for the fluxes of Muller2026, and revise it later. I have added the question to `questions_to_ask.md` (number 3). You are a coauthor of this paper.
>A.  Yes, leave it out for now.  Add it to the `questions_to_ask.md` file.

- **QI13. The HAWK-I Ks magnitudes of 20230526A and 20230708A.** They are already in the JSONs, from `shannon2025_photom.csv`. Shall I remove them with `Bad_photom` in `public_hosts.csv`? I recommend to wait for the answer of the authors, and to change nothing now. Until then they should not be used in an SED fit.
>A.  Agreed, leave them for now

#### Gordon2025: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** All 17 hosts pass the audit. Each one gets a stellar mass, and nothing else changes. As you answered, 20230526A is left out (QI12), and the HAWK-I magnitudes stay (QI13). There are no new questions.

| Table | Hosts | `Mstar_ref` |
|---|---|---|
| `gordon2025_kband_derived.csv` (new) | 16 | `Gordon2025_Kband` |
| `gordon2025_derived.csv` (new) | 20241027B | `Gordon2025` |

- **Values:** `Mstar` is linear. Turned back into log M*, the 17 staged masses are those of Table 3 of the PDF.
- **Errors: 0.3 dex for all 17, as you asked afterwards (2026-12-31).** In linear units that is −50% (`Mstar_loerr`) and +100% (`Mstar_uperr`), as in `leung2025b_nedlvs_derived.csv`. It is our choice, not a published error: the paper only says that the *K*-band method has a scatter of about 0.1 to 0.3 dex. 20241027B is from Prospector, so that scatter does not apply to it directly. Question 4 of `questions_to_ask.md` asks the author.
- **Place in `all_refs.csv`:** after the two tables of Gordon2023, so that any later mass wins.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 17 hosts, without `--no-gdb` | 17 passed. 79 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, with and without the new tables | Only these 17 differ, and only by the four `Mstar` keys |
| Offline tests | 78 pass. No new test: the tables have no new kind of value |

**20240312D** is one of the seven hosts that moved, and its new position is not committed yet. Its build here has both the move (11 changes) and the mass. So after this step:
- its older staging folder (`moved_20240312D`) is out of date. The audit would reject it, because it has no mass;
- six hosts are left for prompt 5.3 of `prompts_build.md`.

The plan was to finish the rebuild before the first paper (QP53). For the other 16 hosts the order makes no difference. If you prefer to keep the two steps apart, leave out the second `frb_build` line of prompt 7.5 and `,20240312D` in the two audit lines (then expect 16 JSONs and 64 changes), and build 20240312D after prompt 5.3.

#### Pastor-Marazuela2026: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** Both values of the sheet are in the paper (MNRAS 545, staf2144). But the paper gives a second photometric redshift for the same galaxy, so please choose one (QI14). No data are changed.

| 20230503E | Sheet | Paper | |
|---|---|---|---|
| z | 0.32 ± 0.15 | 0.32 (+0.15, −0.15), Tables 1 and D1 | Agrees |
| Photometric? | y | Yes: it is in the `zphot` column, and `zspec` is empty | Agrees |

**The two redshifts in the paper**

| Value | Where | Origin |
|---|---|---|
| 0.32 ± 0.15 | Tables 1 and D1 | Not explained. For the other hosts this column has the photometric redshifts of DESI-DR10. But Section 4.1.4 says that DESI-DR10 masks this region, so the galaxy is not in its catalogue |
| 0.29 ± 0.26 | Section 4.1.4 and Table D3 | CIGALE, with the redshift left free. The paper calls it "loosely constrained" |

The two agree within their errors. The paper has no spectroscopic redshift of this host.

**What a redshift changes in the Repo**
- **Host JSON:** it gets a `redshift` section (`z`, `z_phot`, `z_FRB`, their errors, `z_type` = `phot`, `z_ref` = `PastorMarazuela2025`). It has none now.
- **No offset in kpc:** the build gives none for a photometric redshift (QB3). The plan (7.2) said that there would be one; I have corrected it.
- **FRB JSON:** it changes only if the redshift also goes into `FRBs_base.csv` (QI15).

**For prompt 7.6:** the paper is the source of the sheet's sizes (`Reff`) of its eight hosts that are in the Repo. All eight equal the half-light radii in arcsec of Table D1 (1.37″ for 20230503E). In `reconcile_ingest.csv` they are listed without a source.

#### Pastor-Marazuela2026: questions

- **QI14. Which redshift for 20230503E?** I recommend 0.32 ± 0.15: it is in the two main tables of the paper, and the sheet has it too. The other option is 0.29 ± 0.26, whose origin is explained. I added the question to `questions_to_ask.md` (number 5), and the value can be revised later. You are a coauthor of this paper.
>A.  Yes, use 0.32 for now;  I will ask the author later, as per the questions

- **QI15. Also in `FRBs_base.csv`?** The FRB JSON has only `z`, with no error and no type, so a reader cannot see that it is photometric. Of the three FRBs with a photometric redshift, 20240119A and 20240229A have it there, and 20190614D does not. I recommend to leave it out for 20230503E, because its error is large. Then only the host JSON changes.
>A.  Agreed, leave it out for now

#### Pastor-Marazuela2026: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** 20230503E passes the audit. It gets a `redshift` section, and no other value changes. There are no new questions.

- **Value:** 0.32 ± 0.15, photometric, as you answered (QI14). Question 5 of `questions_to_ask.md` asks the author, and the value is revised if needed.
- **Where:** the row of 20230503E in `public_hosts.csv`. This paper needs no literature table and no entry in `all_refs.csv`.
- **Reference:** `PastorMarazuela2025`, the code that the Repo already uses for this paper. The sheet calls it Pastor-Marazuela2026.
- **Not in `FRBs_base.csv`** (QI15), so the FRB JSON does not change.

| Trial, with the network blocked | Result |
|---|---|
| Audit of 20230503E, without `--no-gdb` | 1 passed. 8 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only 20230503E differs |
| Offline tests | 78 pass. No new test: `test_host_refs` already covers a photometric redshift with an error |

The 8 keys are `z`, `z_phot` and `z_FRB`, their three errors, `z_type` and `z_ref`. In `build_expected.csv` they replace two old rows, which said that `z` and `z_FRB` (then `NaN`) should go.

#### Bhandari2022: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** The number is in the paper, but it belongs to another galaxy. I recommend not to ingest it (QI16). No data are changed.

| 20190614D | Sheet | Paper (AJ 163, 69), Table A2 | |
|---|---|---|---|
| P(O\|x) | 0.583 | 0.5825 | The number agrees, but the galaxy is not the host in the Repo or in the sheet |

**Two candidate hosts.** Law et al. (2020) found two galaxies near this FRB, A and B, 1.68″ apart. The Repo and the sheet have A as the host. Table A2 has B:

| | Galaxy A (Repo host) | Galaxy B | Table A2 |
|---|---|---|---|
| Position (deg) | 65.07380, 73.70636 | 65.07447, 73.70678 | 65.0743, 73.7068 |
| Distance from the position of Table A2 | 1.68″ | 0.18″ | – |
| I (observed) | 23.09 ± 0.10 | 24.00 ± 0.18 | 24.01 |
| Distance from the FRB | 2.22″ | 1.07″ | 1.3″ |

Positions and magnitudes of A and B are from `law2020_photom.ascii` in the Repo. There is no PDF of Law2020 in the papers folder.

- **The paper gives no P(O|x) for A.** The probabilities of all candidates add up to at most 1, so A has at most 0.42.
- **The papers do not agree on the host.** Heintz2020 has the position, offset and magnitude of A in its Table 1, but its Appendix A.4 says that it adopted J042017.87+734224.4, which is B. Bhandari2022 (Section 3) leaves this FRB out of its sample, because its P(O|x) is low.
- **Correction:** `prompts_differences.md` called this value "confirmed". That check compared only the number. I have added a note there.
- **The other 15 rows of Table A2:** 14 positions are within 0.9″ of the Repo host. The other one is 20191001A (1.6″ away), which has two candidates too. Its P(O|x) in the Repo is from Marnoch2026, so nothing follows from this. The one value that the Repo takes from this table (20190523A, 0.8154) is for the right galaxy.

#### Bhandari2022: questions

- **QI16. Leave P(O|x) of 20190614D blank?** I recommend yes. With 0.583 the website would give galaxy A a probability that was computed for B. Then this paper has nothing to ingest, and needs no prompts 7.4 and 7.5.
>A. Agreed, leave it out

- **QI17. Keep galaxy A as the host?** B has the higher P(O|x), and is closer to the FRB. But the redshift, the photometry and the stellar mass in the Repo are all those of A, and so is the host position in the sheet. I recommend to keep A for now, and to ask the authors: I added question 6 to `questions_to_ask.md`. To change to B, the host would have to be rebuilt as a whole. The Repo still has old values for B (`frb/data/Galaxies/190614/G190614_B.json`).
>A.  Agreed, keep A for now.  This putative host is too uncertain to consider further.
No need to ask the authors.

#### Bhardwaj2024: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** All three SFRs agree with Table 2 of the published paper (ApJL 971, L51), errors included. I recommend to ingest them as published. The source of one of them is unclear (QI18), and the same table has a better SFR for a fourth host (QI19). No data are changed.

| Host | Sheet | Table 2, "SFR (Hα)", in Msun/yr | | SFR from the SED, already in the Repo |
|---|---|---|---|---|
| 20181220A | 3.000 ± 0.3 | 3.0 ± 0.3 | Agrees | 2.9 |
| 20181223C | 0.054 ± 0.002 | 0.054 ± 0.002 | Agrees | 0.15 |
| 20190418A | 0.150 ± 0.04 | 0.15 ± 0.04 | Agrees | 0.8 (+1.1, −0.6) |

**Check of the numbers.** The paper gives the Hα flux of two hosts, and its formula (footnote e). I computed their SFRs again, with the Repo cosmology:

| Host | Without host extinction | With the E(B−V) of footnote e | Paper |
|---|---|---|---|
| 20181220A | 1.99 | 3.1 to 3.6 | 3.0 ± 0.3 |
| 20190418A | 0.152 | 0.175 to 0.18 | 0.15 ± 0.04 |

The range is for two values of the extinction curve at Hα (2.53 and 3.33). The paper says that both are corrected for host extinction, but the one of 20190418A looks uncorrected. The difference is smaller than its error.

**20181223C: footnotes f and g look swapped.** The paper takes two of its four SFRs from other papers:

| Host | SFR (Hα) | Source in the footnote | What I found |
|---|---|---|---|
| 20181223C | 0.054 ± 0.002 | f: Panther2023 | That paper is about the host of 20190425A (UGC 10667). I did not find this galaxy or this number in it |
| 20190425A | 1.5 ± 0.5 | g: Duarte Puertas et al. (2022) | Panther2023 gives 1 to 2 for UGC 10667, which is the same as 1.5 ± 0.5 |

So 0.054 is probably from Duarte Puertas et al. (2022). I could not confirm it: VizieR and SDSS did not answer for this galaxy. I read Panther2023 on arXiv, only for this check; no value is taken from it.

#### Bhardwaj2024: questions

- **QI18. Ingest the three SFRs as published, with `SFR_nebular_ref` = `Bhardwaj2024`?** I recommend yes, also for 20181223C: the number is in Table 2 under the right galaxy, and only the footnote is in doubt. Shall I also add a question to M. Bhardwaj on the two footnotes to `questions_to_ask.md`? It is optional, because no value depends on it. You are a coauthor of this paper.
>A. Yes, ingest the three SFRs.  No need to ask Bhardwaj

- **QI19. Also take the SFR (Hα) of 20190425A, 1.5 ± 0.5, from the same table?** The Repo has none. The sheet has 0.154 ± 0.02 from Panther2023, which waits for its PDF. In the arXiv version that number is the sum of four small regions of the galaxy (0.018 + 0.086 + 0.018 + 0.032), so it is not the SFR of the whole galaxy. The paper itself gives about 1 to 2 for the whole. I recommend to take 1.5 ± 0.5 from Bhardwaj2024, and to drop 0.154.
>A.  Agreed, take 1.5 ± 0.5 from Bhardwaj2024, and drop 0.154.

#### Bhardwaj2024: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** All four hosts pass the audit. Each one gets an SFR from Hα, and no other value changes. There are no new questions.

| Host | `SFR_nebular` (Msun/yr) | `SFR_nebular_ref` |
|---|---|---|
| 20181220A | 3.0 ± 0.3 | `Bhardwaj2024` |
| 20181223C | 0.054 ± 0.002 | `Bhardwaj2024` |
| 20190418A | 0.15 ± 0.04 | `Bhardwaj2024` |
| 20190425A | 1.5 ± 0.5 (QI19) | `Bhardwaj2024` |

- **Where:** two new columns in `bhardwaj2024_derived.csv`, which has these four hosts already. Its entry in `all_refs.csv` does not change.
- **20190425A:** 0.154 from Panther2023 is dropped. If the two line fluxes of Panther2023 are ingested later, this SFR stays: the build reads the literature tables after it computes an SFR from the lines.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 4 hosts, without `--no-gdb` | 4 passed. 12 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only these 4 differ |
| Offline tests | 78 pass. No new test: other tables already have `SFR_nebular` with an error |

#### Ryder2023, Rajwade2022 and Glowacki2024: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** All four values of the sheet are in the papers. Two can go in (QI20, QI21). The two of 20220610A are for three galaxies together, not for the host in the Repo, and I recommend to leave them out (QI22). No data are changed.

| Host | Quantity | Sheet | Paper | |
|---|---|---|---|---|
| 20201123A | log M* | 11.2 ± 0.30 | About 11.2, with an error of 0.3 dex (Rajwade2022, Sect. 5.3.2) | Agrees |
| 20230718A | SFR | 1.69 ± 0.5 | 1.69 (+0.49, −0.50) (Glowacki2024, Sect. 3.1) | Agrees, but it is from the radio continuum, not from the SED |
| 20220610A | log M* | 10 ± 0.10 | 9.98 (+0.14, −0.07) (Ryder2023, Table 1) | Agrees when rounded, but it is for the whole system |
| 20220610A | SFR (0 to 100 Myr) | 0.42 ± 0.80 | 0.42 (+0.83, −0.37) (Ryder2023, Table 1) | Agrees, errors rounded, but it is for the whole system |

**20201123A: the Repo already has this mass under another name.** The paper fitted the spectrum with pPXF. The JSON has the result of that fit as `Mstar_spec` = 1.50e11, which is log M* = 11.18. What is missing is `Mstar`, the key for the published mass. The plan (7.2) said that this error is not in the paper. That was wrong, and I have corrected it: the paper says "We estimate 0.3 dex errors for each quantity".

**20230718A:** the paper assumes that all of the radio flux (0.97 mJy) is from star formation. With that flux and the relation of Molnár et al. (2021) I get 1.5, consistent with 1.69.

**20220610A: one galaxy or three?** Ryder2023 says: "We use the photometry and a stellar population model to estimate the total mass of the three components combined". HST later showed that they are separate galaxies. The host in the Repo is one of them, G1 (QP28). Gordon2024 fits G1 alone:

| | Ryder2023, three components | Gordon2024, G1 only |
|---|---|---|
| log M* | 9.98 (+0.14, −0.07) | 9.69 ± 0.11 |
| SFR, 0 to 100 Myr (Msun/yr) | 0.42 (+0.83, −0.37) | 1.67 (+2.41, −0.95) |

I read Gordon2024 in its arXiv version (2311.10815), only for this comparison. The papers folder does not have the published PDF.

#### Ryder2023, Rajwade2022 and Glowacki2024: questions

- **QI20. 20201123A: write log M* = 11.2 ± 0.3 dex as `Mstar`, with `Mstar_ref` = `Rajwade2022`?** I recommend yes: it is the published value, and `Mstar_spec` stays as it is. One caution: for the 11 other hosts that have both, the pPXF mass differs from the SED mass by up to 1.9 dex. But this paper first scaled its spectrum to the r magnitude of the galaxy.
>A. Yes, do as you recommend

- **QI21. 20230718A: write 1.69 (+0.49, −0.50) as `SFR_radio`, with `SFR_radio_ref` = `Glowacki2024`?** I recommend yes. The sheet has it in its SED column, which is for Prospector fits. So the website would show it under another name than the sheet.
>A. Yes, do as you recommend

- **QI22. 20220610A: use Gordon2024 instead of Ryder2023?** I recommend yes, so that the mass and the SFR are for G1, like the host position. For this I need the published PDF of Gordon2024 in `~/Astronomy/FRB/website/papers/`. Until then both values stay blank. The other option is to ingest Ryder2023 for the whole system: you kept P(O|x) = 1 (QP34), which is for the whole system too.
>A. Yes. I have put the Gordon2024 PDF in the papers folder.

#### Rajwade2022, Gordon2024 and Glowacki2024: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** All three hosts pass the audit, and no other value changes. There are no new questions.

| Host | New values | Table (new) | Reference |
|---|---|---|---|
| 20201123A | log M* = 11.2 ± 0.3 dex | `rajwade2022_derived.csv` | `Rajwade2022` |
| 20220610A | log M* = 9.69 ± 0.11; `SFR_SED` = 1.67 (+2.41, −0.95) | `gordon2024_derived.csv` | `Gordon2024` |
| 20230718A | `SFR_radio` = 1.69 (+0.49, −0.50) | `glowacki2024_derived.csv` | `Glowacki2024` |

- **Gordon2024:** I checked the values in Table 2 of your PDF (ApJL 963, L34). They are for source 1, which is G1, and its position there is the `Coord` of the Repo.
- **Units:** the SFRs are in Msun/yr. `Mstar` is linear, so its errors are asymmetric (`Mstar_loerr`, `Mstar_uperr`).
- **Photometry of 20220610A:** its magnitudes in the JSON are still those of the whole system, from Shannon2025, while the mass and the SFR are now those of G1.
- **Place in `all_refs.csv`:** at the end, as planned. No earlier value is replaced.
- **Comparison with the sheet:** the SFR of 20230718A will still be listed as only in the sheet, because the sheet has it as an SED value. The list now adds that the Repo has it as `SFR_radio`.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 3 hosts, without `--no-gdb` | 3 passed. 16 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only these 3 differ |
| Offline tests | 78 pass. No new test: the tables have no new kind of value |

The laptop does not have the pPXF file of 20201123A. For the trial I made a stand-in from the values in its JSON; the build on `profx` reads the real one.

#### McKinven2025: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** The published paper (Nature 637, 43) has all three quantities of 20221022A, but only as approximate values without errors. The mass and the SFR of the sheet agree with it. The RM of the sheet, with its two decimals and its error, is from the preprint. No data are changed.

| Quantity | Sheet | Published paper, Table 1 | |
|---|---|---|---|
| RM (rad/m²) | −40.39 ± 0.03 | ~−40, no error | Agrees when rounded. The preprint (arXiv 2402.09304) has −40.39 (+0.03, −0.02) |
| log M* | 9.6 ± 0.90 | ~9.6, no error | The value agrees; the error is not in the paper or in the preprint |
| SFR (Msun/yr) | 0.47 ± 0.05 | ~0.47, no error | The value agrees; the error is not in the paper or in the preprint. It is from the radio continuum (NVSS, 1.4 GHz), not from the SED |

**RM.** The preprint has the precise value both in the text and in its Table 1. In both places the published version has "about −40". It does not say why.

**Check of the other two.** I computed both again from the numbers in the Methods:
- **SFR:** 1.5 ± 0.3 mJy at 65.2 Mpc gives 0.48 ± 0.10. The error is only that of the flux density.
- **Mass:** the (g−r) relation of the paper gives 9.54 for its r = 15.30, and 9.62 for r = 15.1 ± 0.3, the other value in its Methods. Both include the Galactic extinction (E(B−V) = 0.21, from the sheet). The error of the magnitude alone is 0.12 dex.

**Also in the paper:** g = 15.7 ± 0.2 and r = 15.1 ± 0.3, measured with the bright star masked. The JSON has no photometry for this host, and the sheet does not list these magnitudes.

#### McKinven2025: questions

- **QI23. Which RM?** I recommend −40 with no error, and `RM_ref` = `McKinven2025`. This follows your rule that values come from the published version. The build accepts an RM without an error, but this would be the only one: the 67 RMs in `FRBs_base.csv` all have one. The other option is −40.39 ± 0.03 from the preprint, as an exception like those of QI5. You are a coauthor, so you may know why the decimals were removed.
>A. Let us take the value from the preprint

- **QI24. Error of the stellar mass?** I recommend 9.6 ± 0.3 dex, set by us, as you chose for Gordon2025. The 0.90 of the sheet has no source. The other option is no error (−999).
>A. Use 9.6 ± 0.3 dex

- **QI25. SFR: 0.47 ± 0.10 as `SFR_radio`?** I recommend yes. The 0.10 is the error of the NVSS flux density, which the paper gives, carried over to the SFR by us. The other option is no error (−999).
>A. Yes, use 0.47 ± 0.10 as `SFR_radio`

#### McKinven2025: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** The FRB JSON and the host JSON of 20221022A pass the audit, and no other value changes. There are no new questions.

| Quantity | Value | Where | Source |
|---|---|---|---|
| RM | −40.39 ± 0.03 rad/m² | `FRBs_base.csv` | The preprint, arXiv 2402.09304 (QI23) |
| `Mstar` | log M* = 9.6 ± 0.3 dex | `mckinven2025_derived.csv` (new) | The paper; the error is set by us (QI24) |
| `SFR_radio` | 0.47 ± 0.10 Msun/yr | `mckinven2025_derived.csv` (new) | The paper; the error is from its flux density (QI25) |

- **Error of the RM:** the preprint has +0.03 and −0.02. `FRBs_base.csv` has one column for the error, so I used the larger, as the sheet does.
- **Reference of the RM:** `RM_ref` = `McKinven2025`, the same code as for the published paper. That version gives only "about −40", so a reader will not find the decimals there. I added this exception to the rule on papers in the Context.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 2 JSONs, without `--no-gdb` | 2 passed. 12 expected changes, 0 unexpected, 0 missing |
| All 236 FRBs, compared with the JSONs in the Repo | Only 20221022A differs |
| All 148 hosts, before and after the edit | Only 20221022A differs |
| Offline tests | 78 pass. No new test: the values are of known kinds |

#### Tendulkar2017: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** All four line fluxes of 20121102A agree with Table 1 of the published paper (ApJL 834, L7). One of them, [NII] 6549, is an upper limit, which the sheet does not say. I recommend to ingest all four, corrected for Galactic extinction like the other lines of this host (QI26). No data are changed.

| Line | Sheet | Table 1, as observed | | For our table, corrected with A_V = 2.42 |
|---|---|---|---|---|
| [OIII] 4959 | 1.71e-17 ± 1e-18 | 0.171(10)e-16 | Agrees | 1.332e-16 ± 7.8e-18 (× 7.79) |
| [NII] 6549 | 2.1e-18, no error | < 0.021e-16 (3σ) | Agrees, but it is an upper limit | < 8.46e-18 (× 4.03) |
| [SII] 6717 | 4e-18 ± 6e-19 | 0.040(6)e-16 | Agrees | 1.510e-17 ± 2.3e-18 (× 3.78) |
| [SII] 6731 | 2.4e-18 ± 6e-19 | 0.024(6)e-16 | Agrees | 9.00e-18 ± 2.3e-18 (× 3.75) |

All fluxes are in erg/s/cm².

- **Extinction:** the paper gives A_λ/A_V for each line, and A_V = 2.42. You kept this correction for the lines that the Repo already has (QP2). With it I get the four fluxes in `tendulkar2017_nebular.csv` back, to four digits. So the new lines follow the same rule.
- **Check:** [OIII] 5007/4959 is 3.3 ± 0.2 after the correction. The expected ratio is 3.0, so they are consistent.
- **Nothing else follows:** A_V and the SFR of the host use only Hα and Hβ, so they do not change.
- **Also in Table 1:** [OI] 6300 < 0.009e-16. The sheet does not have it, and it is not one of the lines that the Repo accepts.

#### Tendulkar2017: questions

- **QI26. Ingest the four lines, corrected with A_V = 2.42?** I recommend yes, with [NII] 6548 as an upper limit (error 999). The Repo names of the lines are [OIII] 4959, [NII] 6548, [SII] 6716 and [SII] 6731.
>A. Yes, ingest the four lines

- **QI27. Mark [NII] 6584 of this host as an upper limit too?** The Repo has it as 1.19e-17 with the error −999 ("no error"), so it looks like a detection. In Table 1 it is an upper limit (< 0.030e-16, as observed). I recommend to change the error to 999, in the same step. The flux stays. This would change a value that is already in the JSON, so the audit would list one change besides the new keys.
>A. Use your recommendation

#### Tendulkar2017: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** 20121102A passes the audit. It gets four more lines, and [NII] 6584 is now marked as an upper limit. No other value changes. There are no new questions.

| Line | Flux (erg/s/cm²) | Error | |
|---|---|---|---|
| [OIII] 4959 | 1.332e-16 | 7.8e-18 | New |
| [NII] 6548 | 8.46e-18 | 999 (upper limit, 3σ) | New |
| [SII] 6716 | 1.510e-17 | 2.3e-18 | New |
| [SII] 6731 | 9.00e-18 | 2.3e-18 | New |
| [NII] 6584 | 1.192e-17, as before | 999 (upper limit, 3σ) instead of −999 | Changed (QI27) |

- **Where:** new columns in `tendulkar2017_nebular.csv`. Its entry in `all_refs.csv` does not change.
- **The SFR and A_V of the host** do not change.

| Trial, with the network blocked | Result |
|---|---|
| Audit of 20121102A, without `--no-gdb` | 1 passed. 13 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only 20121102A differs |
| Offline tests | 78 pass. No new test: 20190523A already has a line with an upper limit |

For the trial I used copies of the CIGALE and Galfit files of this host, left on the laptop by an earlier session. The build on `profx` reads the originals.

#### Rajwade2024: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** Both values of 20220717A agree with the published paper (MNRAS 532, 3881, Section 3.3). The paper calls both of them too low, which the sheet does not say. I recommend to ingest Hα, corrected for Galactic extinction (QI28), and to let the build compute the SFR from it instead of taking the published 0.65 (QI29). No data are changed.

| Value | Sheet | Paper | |
|---|---|---|---|
| Hα flux (erg/s/cm²) | 1.708e-16 ± 3.7e-17 | (17.08 ± 3.7)e-17, "uncorrected for Galactic extinction" | Agrees. "Likely" an underestimate |
| SFR from Hα (Msun/yr) | 0.65 ± 0.14 | 0.65 ± 0.14 | Agrees, but it is a lower limit |

- **Why too low:** Hα falls on a skyline, which was masked. The flux is the integral of a Gaussian fitted to the rest of the line, and [NII] 6584 shows that the real profile is double-peaked (Fig. 6). The spectrum is from Keck/DEIMOS, through a 1.0″ slit. The paper mentions no correction for slit losses.
- **Extinction:** IRSA gives E(B-V) = 0.0788 at the host (the sheet has 0.079). With the extinction curve of the Repo, Hα at 8947 Å goes up by a factor 1.117, to **1.907e-16 ± 4.1e-17**.
- **How the paper gets 0.65:** I get 0.645 from the uncorrected flux, with the relation of Kennicutt et al. (1994), 7.9e-42 × L(Hα). So the published SFR has no correction for dust, and it is for a Salpeter IMF.
- **What the build would compute:** 0.45 ± 0.10 from the corrected flux, because the Repo uses a Chabrier IMF (× 0.63).
- **Not in the sheet:** the paper shows [NII] 6584 in Fig. 6, but gives no flux for it.

#### Rajwade2024: questions

- **QI28. Ingest Hα as 1.907e-16 ± 4.1e-17, corrected with E(B-V) = 0.0788?** I recommend yes, with the measured error. The Repo has no lower limits on line fluxes: 20191228A, whose SFR is a lower limit, also keeps the measured error on its Hα.
>A. Yes, do so

- **QI29. Which SFR for 20220717A?** In both cases it is marked as a lower limit (error −998).
  - **(a) Computed by the build: > 0.45.** I recommend this one. It has the IMF and the extinction correction of the other SFRs that the build computes. The published 0.65 is higher only because of its IMF, so it is not a safe lower limit next to them. It needs `Spec_scaled` = False for this host in `public_hosts.csv`, as for 20191228A, and no `rajwade2024_derived.csv`. That flag stands for slit losses, which fits here too, but the main reason is the masked line.
  - **(b) Published: > 0.65,** in a new `rajwade2024_derived.csv`. It would replace the computed value, and it would not match the Hα flux in the same JSON.
>A. Let's go with the published value.  It is unfortunate the SFR is IMF dependent..

#### Rajwade2024: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** 20220717A passes the audit. It gets an Hα flux and an SFR, and no other value changes. There are no new questions.

| Key | Value | Error | Table |
|---|---|---|---|
| `Halpha` (erg/s/cm²) | 1.907e-16 | 4.13e-17 | `rajwade2024_nebular.csv` |
| `SFR_nebular` (Msun/yr) | 0.65 | −998 (lower limit) | `rajwade2024_derived.csv` |

- **The published SFR is the one in the JSON (QI29).** The build also computes one from Hα, 0.45, and the table then replaces it. So `public_hosts.csv` does not change.
- **The IMF is not recorded.** 0.65 is for a Salpeter IMF, and the host JSONs have no key that says so. For Chabrier, multiply by 0.63.
- **Where:** both tables are at the end of `all_refs.csv`.

| Trial, with the network blocked | Result |
|---|---|
| Audit of 20220717A, without `--no-gdb` | 1 passed. 6 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only 20220717A differs, by these 6 keys |
| Offline tests | 78 pass. No new test: both kinds of value are already in other tables |

#### Muller2026: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** All 68 sheet values have a counterpart in the published paper (ApJ 1001, 118), and 63 agree. The other 5 are errors in the sheet, or a range that the sheet turned into one value. But there is a problem in the paper itself: **its 12 nebular SFRs seem to use the comoving distance instead of the luminosity distance, so they are too low by (1+z)².** I recommend not to ingest them as published (QI31). No data are changed.

| Values | Where | Agree | Differ |
|---|---|---|---|
| 48 line fluxes, 12 hosts | Table 2 | 46 | 2 |
| 12 nebular SFRs | Table 3 | 11 | 1 |
| 6 gas metallicities | Table 3 | 4 | 2 |
| M* and SFR from the SED, 20230708A | Section 3.2 | 2 | 0 |

**The five that differ:**

| Host | Quantity | Sheet | Paper |
|---|---|---|---|
| 20220610A | [OIII] 5007 (erg/s/cm²) | 2.0e-17 | < 5.3e-17 |
| 20230708A | Hα (erg/s/cm²) | 1.42e-16 | 1.402e-16 |
| 20220918A | Nebular SFR (Msun/yr) | 0.009 | < 0.09 |
| 20231230D | log(Z/Z☉) | +0.29 | 8.4 ± 0.2, so −0.29 |
| 20230708A | log(Z/Z☉) | −0.54 ± 0.15 | Only a range: 12 + log(O/H) = 8.0 to 8.3 |

- **Wrong FRB:** the four lines that the sheet lists under 20231230A belong to 20231230D. They agree with the paper once they are moved.
- **Upper limits:** 14 of the 48 fluxes and 3 of the 12 SFRs are upper limits. The sheet does not say so. The paper does not give their confidence level.
- **Extinction:** the fluxes are corrected for the Milky Way and not for dust in the host, as the Repo needs them.
- **Errors of 20230708A:** the paper has log M* = 7.97 +0.09 −0.08 and SFR = 0.04 +0.02 −0.01. The sheet has only the larger error of each.
- **Not in the sheet:** for 20230708A the paper also gives log sSFR = −9.62 +0.27 −0.24 and a mass-weighted age of 5.82 +0.94 −1.25 Gyr, both from Prospector. The Repo has keys for both.

**The SFRs.** The paper names no relation and no formula, but it says that it uses the WMAP9 cosmology. I computed the SFR from the Hα fluxes of Table 2, with 7.94e-42 × L(Hα) (Salpeter IMF, no dust), in two ways. The last column is what the Repo's build would compute: luminosity distance, Chabrier IMF (× 0.63), and A_V from Hα/Hβ where both are detected.

| Host | z | Paper | With the comoving distance | With the luminosity distance | The build (A_V) |
|---|---|---|---|---|---|
| 20240201A | 0.0427 | 0.106 | 0.106 | 0.115 | 0.256 (1.66) |
| 20230708A | 0.1050 | 0.0262 | 0.0262 | 0.0320 | 0.0210 (0) |
| 20230526A | 0.1570 | 0.359 | 0.359 | 0.481 | 0.314 (0) |
| 20231226A | 0.1570 | 0.359 | 0.359 | 0.481 | 0.324 (0.04) |
| 20220725A | 0.1926 | 3.97 | 3.98 | 5.66 | 4.83 (0.36) |
| 20221106A | 0.2043 | 0.535 | 0.535 | 0.776 | 4.87 (3.07) |
| 20220105A | 0.2784 | 0.425 | 0.425 | 0.694 | 0.663 (0.52) |
| 20230902A | 0.3619 | 0.72 | 0.72 | 1.34 | 1.04 (0.24) |
| 20220918A | 0.491 | < 0.09 | < 0.07 | < 0.17 | < 0.107 |
| 20231230D | 0.505 | 2.00 | 2.00 | 4.53 | 2.93 |
| 20240117B | 0.643 | < 1.2 | < 1.17 | < 3.15 | < 2.03 |
| 20220610A | 1.017 | < 0.3 | < 0.29 | < 1.17 | < 0.744 |

- **All nine measured SFRs follow the comoving distance,** to 0.5% or better. No other choice of constant or cosmology can do that, because the offset from the luminosity distance grows with z: a factor 1.09 for the nearest host, and about 4 for the farthest. Only the limit of 20220918A does not fit well (0.07, printed as 0.09).
- **Two A_V values are not physical:** 20230526A (−1.7) and 20230708A (−2.3), because of their low Hα/Hβ (QI8). The build then uses 0 and prints a warning.
- **Two hosts are AGN** in the BPT diagram of the paper: 20220725A and 20221106A. Their Hα is not only from star formation. The A_V of 20221106A also rests on a weak Hβ (4σ).

**The metallicities.** I computed them again from Table 2 with the calibrations of Marino et al. (2013). The five single values agree with the paper. For 20230708A, [NII] is an upper limit, so both methods give upper limits: < 8.28 (N2) and < 8.19 (O3N2). I found no lower limit, so the 8.0 of the paper does not follow from its fluxes. The two limits that Section 3.1 quotes (O3N2 ≥ 0.6, N2 ≤ −0.4) do not match Table 2 either: I get ≥ 1.6 and ≤ −1.0.

**For the table:** the JSONs have Z/Z☉, linear. With 8.69 for the Sun, as in the sheet, 8.4 ± 0.2 is 0.513 +0.300 −0.189, 8.5 ± 0.1 is 0.646 +0.167 −0.133, and 8.6 ± 0.1 is 0.813 +0.210 −0.167.

#### Muller2026: questions

- **QI30. Ingest the 48 line fluxes with the values of the paper?** I recommend yes, with error 999 for the 14 upper limits, and the four lines of "20231230A" under 20231230D. As you decided in QI8, 20230526A and 20230708A go in as published. The build also adds `AV_nebular` to the 8 hosts where both Hα and Hβ are detected.
>A. Yes for all of this.

- **QI31. Which nebular SFRs?** For Rajwade2024 you chose the published value. Here the published values seem to be wrong, so I recommend differently.
  - **(a) Computed by the build,** last column of the table. I recommend this one. The three limits are marked as limits automatically.
  - **(b) Published, × (1+z)².** This keeps the method of the paper (Salpeter, no dust), but these numbers are in no paper.
  - **(c) Published, as printed.** I recommend against it until the authors answer.
>A.  Go with (a)

- **QI32. If (a): an SFR for the two AGN hosts, 20220725A (4.83) and 20221106A (4.87)?** I recommend none, with `Skip_SFR_nebular` = True in `public_hosts.csv`, as for 20200223B. The paper leaves out their metallicities for the same reason, but it does print their SFRs.
>A. Yes, use Skip_SFR_nebular = True for these

- **QI33. Shall I add the SFRs to `questions_to_ask.md`, for A. Muller?** I recommend yes. You are a coauthor, and the paper may need an erratum. The question on the metallicity limits of 20230708A can go with it.
>A. Yes, add to the questions

- **QI34. The metallicity of 20230708A.** I recommend an upper limit, 12 + log(O/H) < 8.3, so `Z_gas` = 0.407 with error 999. The alternative is the middle of the range, as in the sheet: 0.288 +0.119 −0.084. The other five metallicities go in as published.
>A. Use an upper limit

- **QI35. For 20230708A, add the sSFR and the age too?** I recommend yes, as `lg_sSFR` and `age_mass`, next to `Mstar` and `SFR_SED`. They come from the same fit, and the Gordon2023 hosts have them.
>A. Sure, add those

#### Muller2026: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** The 12 hosts pass the audit, with 204 new keys. No other value changes. There are no new questions.

| Table | Contents |
|---|---|
| `muller2026_nebular.csv` | Hα, Hβ, [NII] 6584 and [OIII] 5007 of 12 hosts. 14 of the 48 are upper limits (error 999) |
| `muller2026_derived.csv` | `Z_gas` of 20230526A, 20230902A, 20231226A, 20231230D and 20240201A |
| `muller2026_20230708a_derived.csv` | 20230708A: `Mstar`, `SFR_SED`, `age_mass`, `lg_sSFR`, and `Z_gas` < 0.407 |

**What the build computes from the lines** (QI31, QI32). `SFR_nebular` is in Msun/yr, for a Chabrier IMF:

| Host | `AV_nebular` | `SFR_nebular` |
|---|---|---|
| 20220105A | 0.52 | 0.663 |
| 20220610A | – | < 0.744 |
| 20220725A | 0.36 | none (AGN) |
| 20220918A | – | < 0.107 |
| 20221106A | 3.07 | none (AGN) |
| 20230526A | 0 | 0.314 |
| 20230708A | 0 | 0.0210 |
| 20230902A | 0.24 | 1.04 |
| 20231226A | 0.04 | 0.324 |
| 20231230D | – | 2.93 |
| 20240117B | – | < 2.03 |
| 20240201A | 1.66 | 0.256 |

- **Why 20230708A has its own table:** its metallicity is a limit (`Z_gas_err`), and the others have `Z_gas_loerr` and `Z_gas_uperr`. When one table has both kinds of columns for a quantity, the build loses the errors without a warning. I did not change the code, but a new test now stops such a table.
- **AGN hosts:** `Skip_SFR_nebular` = True, with a comment, in `public_hosts.csv` for 20220725A and 20221106A.
- **20220105A:** the metallicity of Muller2026 is not in the table, so `Z_gas` of Gordon2023 stays.
- **Questions for A. Muller (QI33):** number 6 in `questions_to_ask.md`, ready to send.
- **`build_expected.py`** now also gives a source to the A_V and SFR that follow from ingested lines.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 12 hosts, without `--no-gdb` | 12 passed. 204 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only these 12 differ |
| Offline tests | 79 pass: the 78 of before and the new one. I updated `test_skip_SFR_nebular`, which lists the hosts with the flag |

#### Ibik2024: answers to prompt 7.3 (2026-12-31, Claude Opus 5.6)

**Result.** All 13 sheet values agree with Table 3 of the published paper (ApJ 961, 99): 12 line fluxes, and one SFR that the paper quotes from Chang et al. (2015). But two statements of the paper do not follow from its own fluxes, and one of them affects two SFRs that are already in the Repo (QI37). No data are changed.

| Line (erg/s/cm²) | 20200223B (A) | 20190110C (B) | 20191106C (C) |
|---|---|---|---|
| Hα | 8.63e-15 | 4.8042(8)e-16 | 6.09e-15 |
| Hβ | 1.17e-15 | 6.43(8)e-17 | 8.88e-16 |
| [OIII] 5007 | 2.94e-15 | 2.93(7)e-17 | 1.27e-16 |
| [NII] 6584 | 4.17e-15 | 1.703(9)e-16 | 2.09e-15 |
| Spectrum | LAMOST | Gemini/GMOS, 1.0″ slit | SDSS |

- **Extinction:** all are corrected for the Milky Way, as the Repo needs them.
- **Errors:** A and C have none in the paper. It says that [OIII] is in a noisy region in both, and Hβ too in A, and it tries an error of 30%.
- **The error of Hα in B, 0.02%, is probably a misprint.** The paper gives its luminosity to 0.35%, and its SFR to 0.4%.
- **SFR of C:** the paper has 4.75 +1.29 −1.27. The sheet has only the larger error.

**1. The paper says that the hosts have no dust, but its fluxes say that they do.** Without dust, Hα/Hβ is 2.86. Section 3.2 finds no "significant additional extinction", so the SFRs in Table 3 have no dust correction. From the fluxes of Table 3 I get:

| Host | Hα/Hβ | A_V | SFR in the paper and the Repo | SFR that the build would compute | SFR from the photometry, in the paper |
|---|---|---|---|---|---|
| 20190110C | 7.5 | 2.72 | 0.1575 | 0.746 | 0.54 |
| 20191106C | 6.9 | 2.48 | 1.53 | 6.00 | 4.75 |
| 20200223B | 7.4 | 2.69 | N/A (AGN) | none (flag) | 0.59 |

The published SFRs are for a Salpeter IMF, and those of the build for Chabrier. Otherwise the paper's calculation is right: I get 0.159 and 1.53, with the luminosity distance. For both hosts, the SFR with the dust correction is much closer to the one from the photometry.

**2. The metallicities in the paper seem to miss a logarithm.** It uses 12 + log(O/H) = 8.90 + 0.57 × N2, and defines N2 as [NII]/Hα. In Pettini & Pagel (2004), N2 is the log of that ratio.

| Host | Paper | With the ratio itself | With its log |
|---|---|---|---|
| 20190110C | 9.102 | 9.102 | 8.64 |
| 20191106C | 9.10 | 9.10 | 8.64 |

- So they are about solar, and not 2.7 times solar. The sheet and the Repo do not have these two values.
- **20190417A has the same problem.** The sheet has log(Z/Z☉) = +0.22 from Ibik2024b, which is 8.91. Its arXiv version uses the same formula, also without the log. Then [NII]/Hα is about 0.018, and the right value would be about 7.9. That fits its low mass (7.6e7 Msun) much better.

#### Ibik2024: questions

- **QI36. Ingest the 12 line fluxes?** I recommend yes, with error −999 ("no error") for the eight of 20200223B and 20191106C, and the errors as printed for 20190110C. The build then adds `AV_nebular` to the three hosts. One caution: as far as I know, LAMOST calibrates only the relative flux, so the line ratios of 20200223B are safer than the fluxes. It gets no SFR, because of its flag.
>A.  Yes, do your recommendation.

- **QI37. Which `SFR_nebular` for 20190110C and 20191106C?** The JSONs have the published 0.1575 and 1.53 now.
  - **(a) Computed by the build: 0.746 and 6.00.** I recommend this one. It agrees with the `AV_nebular` in the same JSON, and with the method of QI31. It means that I empty these cells of `ibik2024a_derived.csv`, so **two values that are already in the JSONs change**.
  - **(b) Published,** as now. Then the JSONs have A_V of about 2.5 next to an SFR without a dust correction.
>A. Yes, do your recommendation.

- **QI38. The SFR of 20191106C, 4.75 +1.29 −1.27.** Ibik2024 only quotes it: it is from a fit to SDSS and WISE photometry by Chang et al. (2015, ApJS 219, 8).
  - **(a) Ingest it with the reference `Chang2015`,** in its own small table, as `SFR_photom`. I recommend this one. `SFR_SED` is for Prospector.
  - **(b) Leave it out.**
>A. Use (a)

- **QI39. Shall I add these points to `questions_to_ask.md`, for A. Ibik?** I recommend yes: the dust, the logarithm (for 20190417A too), and the error of Hα in 20190110C.
>A. Yes, do your recommendation.

- **QI40. The metallicity of 20190417A (Ibik2024b).** I recommend to leave it out until the author answers. It was waiting for the published PDF anyway.
>A. Ok, leave it out for now.

#### Ibik2024: answers to prompt 7.4 (2026-12-31, Claude Opus 5.6)

**The trial is clean.** The 3 hosts pass the audit, with 49 expected changes: 43 new keys, and 6 changes to the published `SFR_nebular` of two hosts, as you decided in QI37. There are no new questions.

| Table | Contents |
|---|---|
| `ibik2024_nebular.csv` (new) | Hα, Hβ, [NII] 6584 and [OIII] 5007 of the 3 hosts. Error −999 for 20200223B and 20191106C |
| `chang2015_derived.csv` (new) | `SFR_photom` of 20191106C, 4.75 +1.29 −1.27, with the reference `Chang2015` |
| `ibik2024a_derived.csv` (edited) | The two `SFR_nebular` columns are gone. So is the row of 20191106C, which had nothing else |

**What changes in the JSONs,** besides the line fluxes and `SFR_photom`:

| Host | `AV_nebular` (new) | `SFR_nebular` before | `SFR_nebular` after |
|---|---|---|---|
| 20190110C | 2.72 | 0.1575 ± 0.0006, Ibik2024 | 0.746 |
| 20191106C | 2.48 | 1.53, no error, Ibik2024 | 6.00 |
| 20200223B | 2.69 | none | none (AGN) |

- **The computed SFRs have no error and no reference,** like all the SFRs that the build computes. So `SFR_nebular_err` and `SFR_nebular_ref` are removed for the two hosts.
- **`build_expected.csv`:** two older rows, for the rename of the code in `SFR_nebular_ref`, are replaced, because that key is now removed.
- **DOI of Chang2015:** 10.1088/0067-0049/219/1/8, checked at Crossref. The value is verified only in Ibik2024, which quotes it. We have no PDF of Chang et al. (2015).
- **Questions for A. Ibik (QI39):** number 7 in `questions_to_ask.md`, ready to send.
- **20190417A (QI40):** its metallicity stays out, and waits for the author.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 3 hosts, without `--no-gdb` | 3 passed. 49 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only these 3 differ |
| Offline tests | 79 pass. No new test: the tables have no new kind of value |

#### Dong2026 and Dial2026: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** Of the 55 sheet values, 53 agree with the papers (two of them have a wrong error), 1 differs, and 1 is not in the paper. No data are changed. Both PDFs are arXiv v1 (2609.28629 and 2607.00505), as you allowed in QI5. arXiv has no newer version of either, and lists no journal.

| Source | Sheet values | Agree | Exceptions |
|---|---|---|---|
| Dong2026, Table 3: line fluxes | 29 | 28 | [NII] 6548 of 20250206A is not in the paper |
| Dong2026, Table 2: M* | 7 | 6 | 20250515A |
| Dong2026, Table 2: SFR over 100 Myr | 8 | 8 | |
| Dong2026, Table 2: log(Zgas/Z☉) | 8 | 8 | The error of 20250410E is wrong |
| Dong2026, Table 4: RM | 2 | 2 | |
| Dial2026, Section 2.2.4: log(Zgas/Z☉) of 20250613A, −0.65 +0.23 −0.25 | 1 | 1 | |

**Errors in the sheet**

| Host | Quantity | Sheet | Paper |
|---|---|---|---|
| 20250515A | log M* | 9.74 | 9.53 +0.04 −0.03. 9.74 is the mass formed |
| 20250515A | error of [NII] 6584 | 1e-18 | 9.9e-18 |
| 20250410E | error of log(Zgas/Z☉) | 0.26 | +0.15 −0.13. The 0.26 is in the next column, A_V |
| 20250206A | [NII] 6548 | 3e-19 | Not there. The sheet lacks [OIII] 5007 of this host, 2.98e-17 |

**In the paper, but not in the sheet:** [OIII] 5007 of 20250206A, and three 3σ upper limits: Hβ < 3e-17 and [NII] < 9e-18 for 20250704A, and [NII] < 6.1e-18 for 20250410E. The note of Table 3 can be read as if Hβ of 20250410E were a limit too. But the table prints a value with errors, 6.6e-18 ± 0.9e-18, which is 7σ. So I take it as a detection.

The fluxes are corrected for the Milky Way, as the Repo needs them. The four RMs of Dong2026 that the Repo already has agree with Table 4.

**1. Table 2 and Table 3 give different gas metallicities.** Table 2 has the one of the Prospector fit, and the sheet uses it. Table 3 has the one from the O3N2 line ratio. I get the values of Table 3 again from the fluxes, to 0.002.

| Host | Table 2 (Prospector), as 12+log(O/H) | Table 3 (lines) | Difference |
|---|---|---|---|
| 20220529A | 8.20 | 8.504 | 0.30 |
| 20250206A | 8.31 | 8.400 | 0.09 |
| 20250227A | 8.51 | 8.600 | 0.09 |
| 20250316A | 8.25 | 8.639 | 0.39 |
| 20250410E | 7.93 | < 8.640 | – |
| 20250507A | 8.37 | 8.505 | 0.14 |
| **20250515A** | **7.18** | **8.612** | **1.43** |
| 20250704A | 7.68 | < 8.699 | – |

- **20250515A cannot be right in Table 2.** Its gas would have 3% of the solar metallicity, while its stars have 70%, and its [NII]/Hα is 0.27.
- **20250410E:** Appendix C says that its fit was made without the nebular lines, so it is not clear where its Zgas and its line fluxes come from.
- **The errors of Table 3 are very small** (0.001 to 0.012). From the flux errors I get 0.006 to 0.017, and the calibration adds more.

**2. What the build would compute from the lines** (you agreed to this for these hosts in QI10):

| Host | Hα/Hβ | `AV_nebular` | `SFR_nebular` | SFR over 100 Myr, Table 2 |
|---|---|---|---|---|
| 20220529A | 5.71 | 1.96 | 0.354 | 0.87 |
| 20250206A | 3.61 | 0.65 | 0.0379 | 0.03 |
| 20250227A | 3.04 | 0.16 | 0.0497 | **0.51** |
| 20250316A | 3.55 | 0.60 | 0.0419 | 0.04 |
| 20250410E | 3.56 | 0.61 | 0.186 | 0.26 |
| 20250507A | 3.11 | 0.23 | 0.274 | 0.17 |
| 20250515A | 3.25 | 0.35 | 0.0728 | **0.42** |
| 20250704A | > 0.8 | – | 0.0040, without a dust correction | 0.02 |

For 20250227A and 20250515A the lines give 10 and 6 times less than the fit. Star formation that has fallen in the last 100 Myr could explain it, but so could light lost outside the slit, if the fluxes are not scaled to the photometry. The fit matches the spectrum to the photometry (Appendix C), but the paper does not say whether the fluxes of Table 3 are scaled in this way.

**3. The RM of 20220529A, −0.4 ± 22.6,** is not one measurement. It is a median over many bursts of this repeater, without its RM flare, and the "error" is the standard deviation. Note a also says that it is the median of the absolute values, which cannot be negative.

**4. For step 12: the RM of 20250316A.** Dong2026 quotes +16.79 ± 0.85 from CHIME/FRB Collaboration 2025b (ApJL 989, L48, 10.3847/2041-8213/adf62f). The sheet has the same number, but cites Cook2025. So that is the PDF to download. `CHIME2025.pdf` in the folder is another paper (ApJS 280, 6).

#### Dong2026 and Dial2026: questions

- **QI41. The line fluxes: ingest 32?** I recommend yes: the 28 that agree, and the 4 that the sheet lacks ([OIII] of 20250206A, and the three limits, with error 999). [NII] 6548 of 20250206A is dropped. The errors are asymmetric in the paper, and the Repo has one error for a line, so I would take the larger one, as the sheet does.
>A. Yes, do so.  And take the larger error

- **QI42. M\* and SFR: the values of Table 2, with both errors?** I recommend yes, with 9.53 for 20250515A. `SFR_SED` goes in for all 8 hosts, and `Mstar` for 7. 20220529A keeps the `Mstar` of Li2025 (9.43), as you decided before; Dong2026 has 9.12. Shall I also add the other columns of Table 2 (`Mtotal`, `Z_stellar`, `AV_young`, `AV_old`, `age_mass`) for the 7 hosts? The Repo has these for the hosts of Gordon2023. I recommend yes, but not for 20220529A, because they belong to another mass.
>A. Yes, follow your recommendations.  And, I've changed my mind.  Use Dong2026 instead of Li2025 for 20220529A.

- **QI43. Which `Z_gas` for the 8 hosts of Dong2026?**
  - **(a) Table 3, from the lines.** I recommend this one. It agrees with the fluxes in the same JSON, and the paper uses it for its conclusions. 20250410E and 20250704A get upper limits, in a small table of their own.
  - **(b) Table 2, from Prospector,** as in the sheet and in Gordon2023. Then I would leave out 20250515A until the author answers.

  20250613A (Dial2026) has only the Prospector value, −0.65, and it goes in as it is.
>A. Agreed, use the lines.

- **QI44. The RMs.** 5.08 ± 0.07 for 20250227A is a normal value, and I recommend to ingest it. For 20220529A I recommend to ingest −0.4 ± 22.6 too, because the Repo already has the DM of Dong2026 for it, which is the same kind of median. The other choice is to leave it out, because the RM of this source changes.
>A. Do as you recommend.

- **QI45. Shall I add these points to `questions_to_ask.md`, for Y. Dong?** I recommend yes: the metallicity of 20250515A, the fit of 20250410E, the scaling of the line fluxes, the small errors of 12+log(O/H), whether Hβ of 20250410E is a detection, and note a of Table 4. You are a coauthor, and the paper is not published yet, so it can still be corrected.
>A. Yes, do so.

#### Dong2026 and Dial2026: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** The 9 host JSONs and 2 FRB JSONs pass the audit, with 379 expected changes: 375 new keys, and the stellar mass of 20220529A (4 keys). There is one new question, QI46, which does not hold up the build.

| Table | Contents |
|---|---|
| `dong2026_nebular.csv` (new) | Hα, Hβ, [NII] 6584 and [OIII] 5007 of 8 hosts. The larger of the two errors; three upper limits with error 999 |
| `dong2026_derived.csv` (new) | `Mtotal`, `Mstar`, `SFR_SED`, `Z_stellar`, `AV_young`, `AV_old` and `age_mass` of 8 hosts (Table 2), and `Z_gas` of 6 (Table 3) |
| `dong2026_limits_derived.csv` (new) | `Z_gas` < 1.02 for 20250704A, and < 0.891 for 20250410E |
| `dial2026_derived.csv` (extended) | `Z_gas` of 20250613A, 0.224 +0.156 −0.098 |
| `FRBs_base.csv` | The RMs of 20220529A and 20250227A |

- **20220529A:** its `Mstar` changes from 2.7e9 (Li2025) to 1.32e9 (Dong2026). My only reason to leave out its other columns of Table 2 was that they belong to the mass of Dong2026. Now that this is the mass in use, **I added those columns for it too.** The row in `li2025_derived.csv` stays, but Dong2026 comes later in `all_refs.csv` and wins.
- **Computed by the build:** `AV_nebular` and `SFR_nebular`, with the values in the table of prompt 7.3. 20250704A gets no `AV_nebular`, because its Hβ is a limit, so its SFR of 0.0040 has no dust correction.
- **The errors of `Z_gas`** are those of Table 3. They are probably too small (QI45), and have no calibration error.
- **Questions for Y. Dong (QI45):** number 8 in `questions_to_ask.md`, ready to send.
- **When the papers are published,** these values must be checked again. The reference in `all_refs.csv` is the arXiv number for both.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 11 JSONs, without `--no-gdb` | 11 passed. 379 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only these 9 differ |
| All 236 FRBs, against the Repo | Only these 2 differ |
| Offline tests | 79 pass. No new test: the tables have no new kind of value |

#### Dong2026: a question from prompt 7.4

- **QI46. The nebular SFR of 20220529A from Li2025.** The sheet has 0.130, and it waits for the PDF of Li2025. The build now computes 0.354 from the lines of Dong2026, with A_V = 1.96. If I ingest the 0.130 later, it replaces the 0.354. I recommend to drop it, as for the published SFRs of Muller2026 and Ibik2024 (QI31, QI37). Then the PDF of Li2025 is not needed any more.
>A. Yes, drop the Li2025 value. (Given in the chat, 2027-01-01)

#### Lee-Waddell2023: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** The nine line "fluxes" of 20171020A in the sheet are not fluxes, and I recommend to drop them (QI47). The SFR and the metallicity agree with the paper. The PDF is the published version (PASA 40, e029, 10.1017/pasa.2023.27). No data are changed.

**1. The lines are ratios.** Table 7 gives "dereddened line fluxes (Hβ=100)", for three H II regions. The sheet has the numbers of region A, which is close to the nucleus, multiplied by 1e-17. So its Hβ is 1e-15, but the paper gives no flux in erg/s/cm² for any line.

| Line | Table 7, region A (Hβ = 100) | Sheet (erg/s/cm²) |
|---|---|---|
| [OII] 3726 | 109.4 | 1.094e-15, as "[OII]" |
| [OII] 3729 | 157.3 | – |
| Hβ | 100.0 | 1e-15 |
| [OIII] 4959 | 152.9 | 1.529e-15 |
| [OIII] 5007 | 449.0 | 4.49e-15 |
| [NII] 6548 | 4.7 | 4.7e-17 |
| Hα | 285.7 | 2.857e-15 |
| [NII] 6584 | 13.9 | 1.39e-16 |
| [SII] 6716 | 18.3 | 1.83e-16 |
| [SII] 6731 | 15.9 | 1.59e-16 |

- **The numbers agree, but the unit is invented.** The Hα of the sheet would give an SFR of 0.0025. The JSON has 0.13, from Mahony2018.
- **All dust is already removed,** also that of the host: Hα/Hβ was set to 2.86. The lines of the Repo are corrected for the Milky Way only. The build would compute `AV_nebular` = 0, although the paper finds dust (c(Hβ) = 0.375 in region A).
- **They are one region, not the galaxy.** The slit is 1″ wide, on a host that is 37 Mpc away.
- **[OII] in the sheet is only the 3726 line.** The sum of the doublet is 266.7. The plan had assumed a sum (QI7).

**2. The other two values agree.**

| Quantity | Sheet | Paper |
|---|---|---|
| SFR (M☉/yr) | 0.09 ± 0.01 | 0.09 ± 0.01, Section 3.6 |
| log(Z/Z☉) | −0.24 ± 0.05 | 12+log(O/H) = 8.45 ± 0.05 in region A, Table 7 |

- **SFR:** it is from a fit of the photometry with ProSpect. This is not the Prospector code. `SFR_SED` in the Repo is for Prospector.
- **Metallicity:** it is from the R23 ratio, with the calibration of Kobulnicky & Kewley (2004). I get 8.40 to 8.48 again from the ratios, so the paper's calculation is right. But this calibration gives higher values than others. From the same lines I get 8.24 with O3N2 as in Dong2026, and 8.25 from the electron temperature ([OIII] 4363). Region B has 8.43 ± 0.02.

**3. The stellar mass.** It is not among the values to ingest, because the Repo has one: 9e8 ± 5e8 (Mahony2018), which is 8.95 in log. Lee-Waddell2023 has 8.64 +0.03 −0.15, from the same fit as the SFR, and about 8.5 from the colour. The sheet has 8.6 ± 0.15.

#### Lee-Waddell2023: questions

- **QI47. Drop the nine lines?** I recommend yes. The JSONs have fluxes in erg/s/cm², and these cannot be converted.
>A. Agreed, drop them.

- **QI48. The SFR of 0.09, and the stellar mass.**
  - **(a) Ingest the SFR as `SFR_photom`, and replace `Mstar` by 8.64 +0.03 −0.15.** I recommend this one. Both are from the same fit, which uses photometry from GALEX to WISE. You chose the newer mass for 20220529A too (QI42). It changes a value that is in the JSON now.
  - **(b) Ingest the SFR only,** and keep the mass of Mahony2018.

  In both cases `SFR_nebular` stays 0.13 (Mahony2018).
>A. Use (a)

- **QI49. `Z_gas` from 8.45 ± 0.05?** I recommend yes, as published: it is the value for the region at the nucleus, and the JSON has none. The method is 0.2 dex higher than that of Dong2026 and Muller2026, and I would say so in the comment on `Z_gas` in `defs.py`.
>A. Ok, do so.

#### Lee-Waddell2023: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** The host JSON of 20171020A passes the audit, with 12 expected changes. There are no new questions.

| Quantity | Before | After |
|---|---|---|
| `Mstar` (M☉) | 9e8 ± 5e8, Mahony2018 | 4.365e8 +0.31e8 −1.27e8, LeeWaddell2023 |
| `SFR_photom` (M☉/yr) | – | 0.09 ± 0.01, LeeWaddell2023 |
| `Z_gas` (linear, Z☉) | – | 0.575 +0.070 −0.063, LeeWaddell2023 |
| `SFR_nebular`, `M_r` | Mahony2018 | no change |

- **The table** is `leewaddell2023_derived.csv`, at the end of `all_refs.csv`. So its mass wins over the one in `mahony2018_derived.csv`, which stays as it is.
- **The reference** is written `LeeWaddell2023`, as in the other files of the Repo.
- **The nine lines** are dropped (QI47).
- **`defs.py`:** the comments on `Mstar`, `SFR_photom` and `Z_gas` now name this paper and its methods.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the host, without `--no-gdb` | 1 passed. 12 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only this one differs |
| Offline tests | 79 pass. No new test: the table has no new kind of value |

#### Chen2025: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** All nine sheet values of 20190520B agree with Table 1 of the published paper (ApJ 982, 203, 10.3847/1538-4357/adb84d). But the fluxes of Table 1 seem to be corrected for the dust of the host too, and those of the Repo must not be. I recommend to wait for the authors (QI50). No data are changed.

| Line (1e-16 erg/s/cm²) | Table 1 | Sheet |
|---|---|---|
| [OII] 3728, the blended doublet | 17.0 ± 2 | 17 ± 2 |
| Hβ | 2.5 ± 0.3 | 2.5 ± 0.3 |
| [OIII] 4959 | 4.8 ± 0.3 | 4.8 ± 0.3 |
| [OIII] 5007 | 16.2 ± 0.4 | 16.2 ± 0.4 |
| [NII] 6548 | 0.3 ± 0.1 | 0.3 ± 0.1 |
| Hα | 7.0 ± 0.1 | 7 ± 0.1 |
| [NII] 6584 | 0.2 ± 0.1 | 0.2 ± 0.1 |
| [SII] 6716 | 0.3 ± 0.1 | 0.3 ± 0.1 |
| [SII] 6731 | 0.2 ± 0.1 | 0.19 ± 0.1 |

- **[OII] is the sum** of the doublet here, as the plan assumed, so it is `[OII] total` (QI7).
- **Not in the sheet:** an upper limit, Hγ < 2.1e-16 (3σ). He I 5875 and [OIII] 4363 have no key in the Repo.
- **The weak lines are only 2 to 3σ.** [NII] 6548 is brighter than [NII] 6584, but it must be three times fainter.

**1. The fluxes do not fit the text on the dust.** Section 4.1 says that Table 1 is corrected for the Milky Way, and that Hα/Hβ then gives A_V = 1.24 ± 0.31 in the host. But Hα/Hβ in Table 1 is 2.8, which means no dust. An A_V of 1.24 needs a ratio of about 4.2.

Three checks say that Table 1 is already corrected for the host, or that the paper never made this correction:

| Check | From Table 1, with no further correction | In the paper, "extinction-corrected" |
|---|---|---|
| Hα luminosity (erg/s) | 1.305e41 | 1.305e41 (Table A1) |
| SFR of the paper's relation (M☉/yr) | 0.70 | 0.70 |
| Hα surface brightness (erg/s/cm²/arcsec²) | 2.61e-15 | 2.61e-15 |

- **The first case is the more likely one.** The flux divided by the equivalent width gives the continuum. At [OIII] 5007 it is 2 to 2.6 times that of the whole galaxy in the r band, after the correction for the Milky Way. An A_V of 1.24 would explain a factor of 3.6, and with no correction it should be 1 or less. At Hα it is 1.4 to 1.8 times that of the i band.
- **What the build would do with these fluxes:** `AV_nebular` = 0, in a JSON for a host whose paper says 1.24.

**2. The SFR.** The JSON has `SFR_nebular` = 0.4 ± 0.2 (Niu2022), and this stays, because the derived tables win. Chen2025 has 0.70 ± 0.01. Its error is only that of the flux, and leaves out the one of A_V. From the lines of Table 1 the build would get 0.65, for a Chabrier IMF and with no dust.

**3. The stellar mass in the paper has two values:** 6.2e8 ± 0.8e8, which is 8.79 in log, and "8.9 ± 0.1". The sheet has 8.8. The Repo keeps the one of Gordon2023 (9.08).

#### Chen2025: questions

- **QI50. The line fluxes.**
  - **(a) Wait for the answer of the authors.** I recommend this one. We need the fluxes corrected for the Milky Way only, and the paper does not print enough to get them back safely.
  - **(b) Ingest Table 1 as printed,** with Hγ as an upper limit. All ratios of lines that are close in wavelength are right, so the BPT diagram is fine. But `AV_nebular` = 0 would be wrong, and the fluxes too high by about 2.5 (Hα) to 5.8 ([OII]).
>A. Agree, let us contact the authors.

- **QI51. `SFR_nebular`: keep 0.4 ± 0.2 of Niu2022 for now?** I recommend yes. When we have the right fluxes, the build can compute it, as for the other hosts (QI31, QI37).
>A. Ok, keep it for now

- **QI52. Shall I add this to `questions_to_ask.md`, for X.-L. Chen and C.-W. Tsai?** I recommend yes: which correction Table 1 has, the fluxes without the one for the host, the [NII] lines, and the two stellar masses.
>A. Yes

#### Chen2025: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**Result.** By your answers, nothing of Chen2025 is ingested now. So there is no table, no build, and **no prompt 7.5 to run** for this paper.

- **The nine line fluxes of 20190520B wait** for the authors (QI50). In `reconcile_ingest_decisions.csv` they are `wait: dust correction`.
- **`SFR_nebular` stays** at 0.4 ± 0.2 of Niu2022 (QI51).
- **Questions for X.-L. Chen and C.-W. Tsai (QI52):** number 9 in `questions_to_ask.md`, ready to send.
- **When they answer:** repeat prompt 7.4 with the right fluxes, in `chen2025_nebular.csv`. [OII] is `[OII] total`, and Hγ is an upper limit. The SFR of Niu2022 must then be removed, or it hides the computed one.

#### Bhardwaj2021b: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** All eight sheet values of 20181030A (NGC 3252) follow from the published paper (ApJL 919, L24, 10.3847/2041-8213/ac223b). The metallicity is ready. But the seven line fluxes are corrected for **all** the dust, also that of the host, and those of the Repo must not be. Here, unlike in Chen2025, the paper prints enough to undo this (QI53). No data are changed.

**1. The lines.** Table 9 gives ratios to Hβ = 100, and log F(Hβ) = −13.50 ± 0.11, "extinction-corrected". The sheet multiplies the two. In 1e-15 erg/s/cm², for the integrated spectrum:

| Line | Ratio in Table 9 | Flux from Table 9 | Sheet | My error | Sheet error |
|---|---|---|---|---|---|
| [OII] 3727, the sum of the doublet | 437.0 ± 4.5 | 138.2 | 138.3 | 35.0 | **4.12** |
| Hβ | 100 | 31.6 | 31.62 | 8.0 | 9.0 |
| [OIII] 5007 | 77.4 ± 1.0 | 24.5 | 24.48 | 6.2 | 7.37 |
| Hα | 287.0 ± 32.2 | 90.8 | 90.76 | 25.1 | **3.89** |
| [NII] 6584 | 80.6 ± 7.0 | 25.5 | 25.49 | 6.8 | 10.1 |
| [SII] 6716 | 60.6 ± 3.7 | 19.2 | 19.16 | 5.0 | 6.96 |
| [SII] 6731 | 45.0 ± 0.3 | 14.2 | 14.23 | 3.6 | 4.17 |

- **The sheet errors of Hα and [OII] are ten times too small.** The sheet takes the upper end of both errors together, and this rule gives its error for all seven lines. But for these two it gives 38.9 and 41.2, so the exponent is a typo. My errors add the two in quadrature.
- **Hα/Hβ = 2.87 by construction:** the paper corrects with its own A_V = 1.3 ± 0.2. As printed, the fluxes would give `AV_nebular` ≈ 0.

**2. The dust can be undone.** The paper prints A_V, the law (Cardelli et al. 1989) and R_V = 3.1. Two checks:

- **With Figure 7:** its continuum at Hβ (about 0.97e-15, read by eye) times the equivalent width (5.8 Å, plus the 2 Å for stellar absorption) gives 7.6e-15. Undoing the correction gives 7.85e-15.
- **What remains open:** the paper does not say if the spectrum was corrected for the Milky Way first. It says so for the photometry, but not for the spectrum. So I assume that A_V = 1.3 includes the Milky Way, which is 0.30 with the E(B−V) of the JSON (0.0955). If this is wrong, the right fluxes are those of the middle column.

| Line (1e-15) | As printed | All dust put back | Corrected for the Milky Way only |
|---|---|---|---|
| [OII] total | 138.2 | 21.9 | **33.3** |
| Hβ | 31.6 | 7.85 | **10.8** |
| [OIII] 5007 | 24.5 | 6.40 | **8.69** |
| Hα | 90.8 | 34.1 | **42.6** |
| [NII] 6584 | 25.5 | 9.61 | **12.0** |
| [SII] 6716 | 19.2 | 7.41 | **9.20** |
| [SII] 6731 | 14.2 | 5.52 | **6.84** |

**3. The metallicity agrees:** log(Z/Z☉) = −0.25 ± 0.07 (Table 6), from 12+log(O/H) = 8.44 ± 0.06. In linear units `Z_gas` = 0.562 −0.084 +0.098. I computed it again from the ratios, with both relations of Pilyugin & Grebel (2016): 8.45 and 8.44. Table 9 has an error of 0.05 and not 0.06, which makes no difference here. The relation is another one than in most papers: O3N2 and N2 of Pettini & Pagel (2004) both give 8.59.

**4. Already in the JSON, and right:** `Mstar`, `SFR_photom` = 0.36, `SFR_nebular` = 0.033 (lower limit, as the slit covers only a part of the galaxy) and `AV_nebular` = 1.3 ± 0.2. From the fluxes of the last column the build would get `SFR_nebular` = 0.015 and `AV_nebular` = 0.9. The SFR is lower mainly because the paper has no Chabrier IMF (a factor of 0.63) and takes 20 Mpc, where the Repo gets 17.3 Mpc from the redshift (0.75).

#### Bhardwaj2021b: questions

- **QI53. The seven line fluxes.**
  - **(a) Ingest the last column above,** corrected for the Milky Way only, with a note in the table on how it was made. I recommend this one. The numbers are not printed in the paper, but follow from it. The open point changes them by 25% (Hα) to 52% ([OII]), and the errors are 25 to 28%.
  - **(b) Wait for the author,** as for Chen2025.
  - **(c) Ingest them as printed.** I do not recommend it: they would be too high by 2.1 (Hα) to 4.2 ([OII]).
>A. Agree, correct for Milky Way only and add a note.

- **QI54. The errors of the lines: the ratio and the 0.11 dex of Hβ in quadrature?** I recommend yes, as a fraction of the flux: 25 to 28%. This is cautious, because the 0.11 dex also includes the error of A_V. The errors of the sheet would not be used.
>A. Yes

- **QI55. Keep the published `SFR_nebular` (0.033, lower limit) and `AV_nebular` (1.3)?** I recommend yes. They are not wrong, unlike those of QI31 and QI37, and the distance of 20 Mpc is better than one from such a low redshift. The drawback is that 1.3 probably includes 0.3 of the Milky Way. The other option is to empty both cells, and let the build compute 0.015 (lower limit) and 0.9.
>A. Yes, keep the paper values

- **QI56. Shall I add a question for M. Bhardwaj to `questions_to_ask.md`?** I recommend yes: was the spectrum corrected for the Milky Way before A_V was measured, and what are the measured fluxes? With (a), nothing waits for the answer.
>A. Yes, add that question

#### Bhardwaj2021b: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** The host JSON of 20181030A passes the audit, with 25 expected changes, all of them new keys. There are no new questions.

| Quantity | New value |
|---|---|
| Hα | 4.26e-14 ± 1.2e-14 |
| Hβ | 1.08e-14 ± 2.7e-15 |
| [NII] 6584 | 1.20e-14 ± 3.2e-15 |
| [OII] total | 3.33e-14 ± 8.4e-15 |
| [OIII] 5007 | 8.69e-15 ± 2.2e-15 |
| [SII] 6716 | 9.20e-15 ± 2.4e-15 |
| [SII] 6731 | 6.84e-15 ± 1.7e-15 |
| `Z_gas` (linear, Z☉) | 0.562 +0.098 −0.084 |
| `SFR_nebular`, `AV_nebular` | no change: 0.033 (lower limit) and 1.3 ± 0.2 (QI55) |

- **The lines** are in `bhardwaj2021b_nebular.csv`, in erg/s/cm², corrected for the Milky Way only. The last column, `Note`, says how they were made (QI53). The build does not read it, so the note is in the table and not in the JSON.
- **The metallicity** is in the table that was already there, `bhardwaj2021b_derived.csv`.
- **Do not correct these lines with the `AV_nebular` of the JSON.** It probably includes the 0.3 of the Milky Way, which the lines no longer have. Use 1.0 for the host.
- **The question for M. Bhardwaj (QI56)** is number 10 in `questions_to_ask.md`, ready to send.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the host, without `--no-gdb` | 1 passed. 25 expected changes, 0 unexpected, 0 missing |
| All 148 hosts, before and after the edit | Only this one differs |
| Offline tests | 80 pass. One is new: a `Note` column does not reach the JSON |

#### Ng2024: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** All four RMs of the sheet agree with the published paper (ApJ 982, 154, 2025, 10.3847/1538-4357/adb0bc), with their errors and signs. They can go in. No data are changed.

| FRB | RM of the sheet (rad/m²) | In the paper | Burst | RMs of this source in the paper |
|---|---|---|---|---|
| 20190110C | 118.5 ± 0.2 | +118.5 ± 0.2, Table 2 | 2019-01-10 | This one only |
| 20190208A | 26.3 ± 1 | +26.3 ± 1.0, Table 3 | 2023-03-06 | This one only. Seven older ones in McKinven2023: +11 to +36 |
| 20190303A | 287.8 ± 0.2 | +287.8 ± 0.2, Table 3 | 2023-12-04 | Also +371.7 ± 0.3 on 2023-09-13. It was about −700 in 2019 (McKinven2023) |
| 20200223B | 70.4 ± 0.4 | +70.4 ± 0.4, Table 2 | 2020-07-02 | This one only. A later burst (2021-01-15) has no RM |

- **The rule of QP44 holds:** each value is the latest RM of its source in this paper.
- **They are observed RMs,** not corrected for the Milky Way or the ionosphere, like the three that the Repo already has from this paper. The ionosphere adds a few rad/m² at most. The errors are 1σ and do not include it.
- **The three in the Repo also agree** with the published version: 20180916B −56.14 ± 0.06, 20200120E −24.45 ± 0.13 and 20201124A −602.01 ± 0.05.
- **The reference stays `Ng2024`,** as in those three JSONs, although the paper came out in 2025. Your PDF is `Ng2025.pdf`, and that is fine.

**Two more FRBs of the Repo have no RM, but are in this paper.** The sheet does not have them:

| FRB | Latest RM in Ng2024 | Remark |
|---|---|---|
| 20191106C | **−1044.43 ± 0.17**, 2022-01-18 (Table 2) | It went from −263 to −1044 in 13 months. A later burst has no RM |
| 20181119A | +355.2 ± 1.1, 2021-06-08 (Table 3) | McKinven2023 has a **later** one: +480.95 ± 0.59, 2021-06-24. Ng2024 also says that the signs of this source are somewhat uncertain |

#### Ng2024: questions

- **QI57. Shall I ingest the four RMs as in the sheet?** I recommend yes: they agree with the paper.
>A. Yes

- **QI58. Shall I also add the RM of 20191106C, −1044.43 ± 0.17?** I recommend yes. It is not in the sheet, but it is the same table and the same rule, and the host of this FRB is in the Repo.
>A. Yes

- **QI59. And the RM of 20181119A?** I recommend yes, with the later value, +480.95 ± 0.59 of McKinven2023. I would check it in prompt 7.3 for that paper, which is the next one. This FRB has no host in the Repo.
>A. Yes

- **QI60. One build for the RMs of Ng2024 and McKinven2023 together?** I recommend yes. All of them go into `FRBs_base.csv`, so after prompt 7.3 for McKinven2023, one prompt 7.4 and one prompt 7.5 can do both.
>A. Yes.  And, I would like to modify the reference code to be Ng2025.  Please do so

#### McKinven2023: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** The three RMs of the sheet are right within their errors, but they do not all come from the same column of the published paper (ApJ 951, 82, 10.3847/1538-4357/acd188). I recommend one column for all, which changes two of them slightly (QI61). No data are changed.

Table 2 has two RMs for each burst: `RM_FDF`, from the peak of the Faraday dispersion function, and `RM_QU`, from a fit to Stokes Q and U. In rad/m², for the latest burst with an RM:

| FRB | Burst | `RM_FDF` | `RM_QU` | Sheet | The sheet value is |
|---|---|---|---|---|---|
| 20180814A | 4, 2019-10-29 | **+699.8 ± 1.0** | +700.1 ± 1.3 | 700.1 ± 1.3 | `RM_QU` |
| 20181030A | 5, 2020-01-22 | **+37.08 ± 0.51** | +36.60 ± 0.58 | 37 ± 0.6 | Not in the paper as such. `RM_QU`, rounded |
| 20190417A | 1, 2020-07-26 | **+4429.8 ± 3.5** | +4429.3 ± 4.1 | 4429.8 ± 3.5 | `RM_FDF` |
| 20181119A (QI59) | 4, 2021-06-24 | **+480.95 ± 0.59** | +479.20 ± 0.81 | not in the sheet | – |

- **20181030A** has three bursts with an RM, all from the same day: +36.39, +37.67 and +37.08 (`RM_FDF`). The text gives an average of +36.6 ± 0.2.
- **20181119A** changes a lot: +606, +1344 and +481 within one year. For the same month, Ng2024 has +355.
- **20190417A** may have a later RM in the papers on its EVN position, which I have not read. The value here is the one of the sheet.
- **The errors are statistical only,** at 1σ. The paper estimates a further systematic error of 0.85, which is not in its table. I would leave it out, as for the RMs of Ng2024, which do not have it either.
- **They are observed RMs,** not corrected for the Milky Way or the ionosphere (0.2 to 1.0 here), like the others in the Repo.

**The new code `Ng2025` (QI60).** I will do this in prompt 7.4, in the same build, because it changes data: the three rows of `FRBs_base.csv` that have `Ng2024` now, and the JSONs of 20180916B, 20200120E and 20201124A (`RM_ref` and `refs`). The five new RMs of this paper get `Ng2025` at once. The sheet keeps its code `Ng2024`, so I will also tell the comparison script that the two are the same paper. The older docs and decisions stay as they are.

#### McKinven2023: questions

- **QI61. `RM_FDF` for all four?** I recommend yes. Ng2024 gives only this kind, because the fit to Q and U can give the wrong sign for weak or narrow bursts. So all RMs of the two papers would be of the same kind. Two values would differ from the sheet, within the errors: 699.8 ± 1.0 for 20180814A, and 37.08 ± 0.51 for 20181030A. The other option is to take the sheet values as they are.
>A. Yes, keep the RM_FDF values for all
>A. yes, that is fine

#### Ng2025 and McKinven2023: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** The 12 FRB JSONs pass the audit, with 60 expected changes. All four RMs of McKinven2023 are `RM_FDF`, as you confirmed (QI61). There are no new questions.

| FRB | New RM (rad/m²) | `RM_ref` |
|---|---|---|
| 20190110C | 118.5 ± 0.2 | Ng2025 |
| 20190208A | 26.3 ± 1.0 | Ng2025 |
| 20190303A | 287.8 ± 0.2 | Ng2025 |
| 20200223B | 70.4 ± 0.4 | Ng2025 |
| 20191106C | −1044.43 ± 0.17 | Ng2025 |
| 20180814A | 699.8 ± 1.0 (QI61) | McKinven2023 |
| 20181030A | 37.08 ± 0.51 (QI61) | McKinven2023 |
| 20190417A | 4429.8 ± 3.5 | McKinven2023 |
| 20181119A | 480.95 ± 0.59 | McKinven2023 |

- **The code `Ng2024` is now `Ng2025`** in `FRBs_base.csv`, for 20180916B, 20200120E and 20201124A too. Their RMs do not change.
- **The comparison script** knows that `Ng2025` of the Repo is `Ng2024` of the sheet (`reconcile_lib/common.py`).
- **`refs`** of each FRB has the new paper too.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 12 FRBs | 12 passed. 60 expected changes, 0 unexpected, 0 missing |
| All 236 FRBs, before and after the edit | Only these 12 differ |
| All 148 hosts, before and after the edit | None differs |
| Offline tests | 80 pass. No new test: there is no new kind of value |

#### Jahns-Schindler2026: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** All three sheet values of 20240312D agree with the published paper (MNRAS 554, stag2241, 10.1093/mnras/stag2241). P(O|x) can go in as it is. One SFR needs another column, and the other uses another IMF than the Repo (QI63). No data are changed.

| Quantity | Sheet | Paper | Where |
|---|---|---|---|
| P(O\|x) | 0.99 | 0.99 | Table 1, "PATH probability" |
| SFR, "SED" in the sheet | 2 ± 0.06 | 2 ± 0.06 | Table 1 and Section 4.1.4 |
| SFR, nebular | 2.622 ± 0.003 | 2.622 ± 0.003 | Equation 14 |

**1. The SFR of 2 ± 0.06 is not from an SED fit.** It is from the GALEX near-UV flux alone, with the relation of Kennicutt & Evans (2012). So its column is `SFR_photom`, and not `SFR_SED`, which is for Prospector. The paper does not mention a correction for dust.

**2. The nebular SFR** is 7.9e-42 × L(Hα) of Kennicutt (1998), which is for a Salpeter IMF. The nebular SFRs that the build computes are for a Chabrier IMF, 0.63 times lower.
- **The paper also gives the flux:** Hα = 5281 ± 6 in 1e-17, so 5.281e-14 ± 6e-17 erg/s/cm², summed over the whole galaxy (MUSE). The sheet does not have it. I get 2.63 from it with the relation of the paper, which agrees.
- **From this flux the build would get 1.65,** and no `AV_nebular`, because the paper gives no Hβ flux.
- **The paper does not say** if the flux is corrected for the Milky Way. This is a small effect: 7%, with the E(B−V) of the sheet (0.0286).
- **The error of 0.003** is only that of the flux.

**3. A better redshift.** The paper has z = 0.04986 ± 0.00002 from MUSE. The Repo has 0.0495 from Gordon2025, with an error of about 0.001. The new paper quotes 0.0495 too, as the value from SOAR, so the two agree.

**4. Already in the Repo, and right:** the DM of 333.8 ± 3.8, which I took from arXiv before, is the same in the published version. The FRB position agrees within 0.05″.

**5. For your information:**
- **The stellar mass** in this paper is (2 ± 1)e10, which is 10.30 in log, from the GLADE+ catalogue. The Repo has 10.69 ± 0.3 from Gordon2025. That one is already in question 3 of `questions_to_ask.md`, because that paper lists no *K* image for this host. I would keep it until the answer comes.
- **The other FRB of the paper, 20240210D,** is neither in the Repo nor in the sheet: z = 0.3247 ± 0.0003, P(O|x) = 0.89, DM = 385.7 ± 1.3. Adding it is a job of its own, outside this project.
- **The code stays `Jahns-Schindler2026`:** the paper came out online on 2026-11-23, and its DOI is of 2026, although the volume is of 2027.

#### Jahns-Schindler2026: questions

- **QI62. P(O|x) = 0.99, and 2 ± 0.06 as `SFR_photom`?** I recommend yes.
>A. Yes

- **QI63. Which nebular SFR?**
  - **(a) Ingest the Hα flux, and let the build compute 1.65.** I recommend this one, as in QI31 and QI37: the same IMF as the other computed SFRs, and we gain the flux. It is not corrected for dust in the host, so it may be too low.
  - **(b) The published 2.622 ± 0.003.** It is right, but for a Salpeter IMF.
>A. Agreed with (a)

- **QI64. Change the redshift to 0.04986 ± 0.00002, with `z_ref` = `Jahns-Schindler2026`?** I recommend yes. It changes `z` in `public_hosts.csv` and `FRBs_base.csv`, so both JSONs of 20240312D, and the physical offset by 0.7%. If you prefer to keep 0.0495, the SFR of QI63 (a) is 1.63.
>A. Yes, change the redshift

- **QI65. Is the Hα flux corrected for the Milky Way, and is there an Hβ flux for the whole galaxy?** You are a coauthor, so you may know. If not, I recommend to add this to `questions_to_ask.md`, for J. Jahns-Schindler and N. Tejos. Nothing has to wait for it: I would take the flux as printed, with a `Note` in the table.
>A. Add it to the questions

#### Jahns-Schindler2026: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** Both JSONs of 20240312D pass the audit, with 19 expected changes. There are no new questions.

| Quantity | Before | After |
|---|---|---|
| Redshift | 0.0495, Gordon2025 | 0.04986 ± 0.00002, Jahns-Schindler2026 |
| Physical offset (kpc) | 6.50 ± 1.36 | 6.54 ± 1.37 |
| P(O\|x) | – | 0.99 |
| Hα (erg/s/cm²) | – | 5.281e-14 ± 6e-17 |
| `SFR_nebular` (M☉/yr) | – | 1.65, computed from Hα, with no dust correction |
| `SFR_photom` (M☉/yr) | – | 2.0 ± 0.06 |

- **The redshift** is in `public_hosts.csv` and `FRBs_base.csv`. It is the first spectroscopic one in `public_hosts.csv` with an error, so the JSON has three new error keys. The sheet still has 0.0495, so the comparison will show a small difference (0.0004).
- **The Hα flux** is in `jahnsschindler2026_nebular.csv`, as printed, with a `Note` on the correction for the Milky Way.
- **The stellar mass** does not change (Gordon2025).
- **The question for J. Jahns-Schindler and N. Tejos (QI65)** is number 11 in `questions_to_ask.md`, ready to send.

| Trial, with the network blocked | Result |
|---|---|
| Audit of both JSONs, without `--no-gdb` | 2 passed. 19 expected changes, 0 unexpected, 0 missing |
| All 236 FRBs and 148 hosts, before and after the edit | Only these two JSONs differ |
| Offline tests | 80 pass. No new test: redshift errors, `Note` columns and lines without Hβ are tested already |

#### The five RM papers: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

**Result.** Three of the five RMs agree with the published papers: 20240114A, 20240209A and 20250316A. Two should not go in as the sheet has them: 20180301A (the value of an older burst, from another paper) and 20190520B (not an observed RM). No data are changed.

RMs in rad/m², as observed:

| FRB | Paper | Sheet | In the paper | Verdict | I recommend |
|---|---|---|---|---|---|
| 20180301A | Kumar2023, Table 3 | −3163 ± 20 | Quoted from Price et al. (2019), for the burst of 2018 | not measured in this paper | **−98 ± 7** (QI66) |
| 20190520B | AnnaThomas2023, p. 2 | 20000, no error | +2.0 × 10⁴ is the highest RM in the **source frame**; observed, it is +1.3 × 10⁴ | differs | **wait** for the supplement (QI67) |
| 20240114A | Tian2024, Sect. 3.6 | 338.1 ± 0.1 | +338.1 ± 0.1 | agrees | **338.1 ± 0.1** (QI68) |
| 20240209A | Zhang2026, Table 1 | −45.5 ± 0.2 | −45.5 ± 0.2 | agrees | **−45.5 ± 0.2** |
| 20250316A | CHIME/FRB Collaboration 2025, Table 1 | 16.79 ± 0.85 | +16.79 ± 0.85 | agrees | **16.79 ± 0.85** (QI69) |

**20180301A.** Kumar2023 measures 13 later bursts with Parkes, from 2021-05-05 to 2022-06-27. Their RMs are all negative, from about −3 to −237. By the rule of QP44 (the latest burst), the value is the one of burst B39 (2022-06-27). The paper has two RMs for it: −98 ± 7 from RM synthesis, and −107 ± 9 from a fit to Q and U. RM synthesis is the method you chose in QI61. The two other bursts of that day agree: −94 ± 1 and −87 ± 2.

**20190520B.** The RM changes sign twice within 16 months:
- The observed RMs go from −2.4 × 10⁴ to +1.3 × 10⁴. In the source frame they are larger by (1+z)² = 1.54, which gives the 20000 of the sheet. All other RMs in the Repo are observed ones.
- The latest burst with an RM is P8 (2022-01-09), and its RM is **negative**: about −1.5 × 10⁴, read from Figures 1 and 2. So the rule of QP44 gives the opposite sign to the sheet.
- The RMs with their errors are in Table S2, which is in the supplement and not in the PDF.

**20240114A.** The paper measures two bursts of 2024-02-09: +338.1 ± 0.1 (U29, the brightest) and +340.5 ± 0.5 (L3, two hours later). It adopts the first for the source. It takes the errors from the full width of the peak at half maximum, so they are not strictly 1σ.

**20240209A.** There are three bursts, all of 2024-08-18. The value is the one of burst 3, which is both the latest and the brightest. The others agree: −40 ± 8 and −60 (+15, −18).

**20250316A.**
- **A correction: `Cook2025` of the sheet is this same paper.** The link in the sheet goes to ApJL 989, L48, and A. M. Cook is its contact author. In the 7.3 of Dong2026 I wrote that the source was another paper than Cook2025. That was wrong.
- **The error is the systematic one.** The statistical error is 0.0003. For Ng2025 and McKinven2023 we left the same 0.85 out, because their tables do not include it. Here the paper itself quotes ± 0.85 as its result.
- **The DM has an error here:** 161.82 ± 0.02. The Repo has the same DM, without an error (QI70).
- **The position** differs by 0.07″ from the one in the Repo, which is about the 1σ error. You chose to keep `Simha2026` (QP38), so I leave it.

#### The five RM papers: questions

- **QI66. 20180301A: −98 ± 7, and not −3163 ± 20?** I recommend yes, by the rule of QP44. The value of the sheet would also need the PDF of Price et al. (2019), which is its real source.
>A. Use your recommendation
- **QI67. 20190520B: can you download the supplement?** It is at https://www.science.org/doi/10.1126/science.abo6526, under "Supplementary Materials". Please name it `AnnaThomas2023_supplement.pdf`. I would then take the RM of P8 from Table S2. Until then I recommend no RM for this FRB, and not the 20000.
>A. Downloaded as "AnnaThomas2023_supp.pdf"
- **QI68. 20240114A: 338.1 ± 0.1, although L3 is two hours later?** I recommend yes. The paper adopts this value for the source, and the sheet has it too. Strictly, the rule of QP44 would give 340.5 ± 0.5.
>A. Ok, use your recommendation
- **QI69. 20250316A: the code `Abbott2025`, and the error ± 0.85?** I recommend yes to both. The code follows the name of your PDF and the first author. I would tell the comparison script that it is the `Cook2025` of the sheet.
>A. Yes and yes
- **QI70. 20250316A: shall I add the error of the DM, ± 0.02, with `Abbott2025` as the source of the DM?** I recommend yes. The DM itself does not change.
>A. Yes

#### The five RM papers: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** The five FRB JSONs pass the audit, with 32 expected changes. No question is open.

| FRB | New RM (rad/m²) | `RM_ref` | Burst |
|---|---|---|---|
| 20180301A | −98 ± 7 | Kumar2023 | B39, 2022-06-27 (QI66) |
| 20190520B | **−16358 ± 298** | AnnaThomas2023 | P8, 2022-01-09 (QI67) |
| 20240114A | 338.1 ± 0.1 | Tian2024 | U29, 2024-02-09 (QI68) |
| 20240209A | −45.5 ± 0.2 | Zhang2026 | 3, 2024-08-18 |
| 20250316A | 16.79 ± 0.85 | Abbott2025 | The only one (QI69) |

- **20190520B** is from Table S2 of the supplement, read on the page image. It is the RM from RM synthesis, as observed: −16358 (+298, −108). The Repo has one error for an RM, so I took the larger one, as you chose for Dong2026 (QI41). The fit to Q and U gives −16289 (+17, −18), which agrees. The highest RM in the table is +12956, for burst P1; in the source frame that is the 20000 of the sheet.
- **DM of 20250316A:** 161.82 ± 0.02, with `Abbott2025` as `DM_ref` (QI70). The value is the same as before.
- **`refs`** of four FRBs has the new paper. Tian2024 was there already.
- **The comparison script** knows that `Abbott2025` is `Cook2025` of the sheet (`reconcile_lib/common.py`).

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 5 FRBs | 5 passed. 32 expected changes, 0 unexpected, 0 missing |
| All 236 FRBs, before and after the edit | Only these 5 differ |
| All 148 hosts, before and after the edit | None differs |
| Offline tests | 80 pass. No new test: there is no new kind of value |

#### The last seven papers: answers to prompt 7.3 (2027-01-01, Claude Opus 5.6)

Panther2023, Ravi2023b, Caleb2023, Caleb2026 (`Caleb2025` in the sheet), Rao2027 (`Rao2026` in the sheet), Bruni2025 and Eftekhari2025.

**Result.** All seven PDFs are the published versions. Of the 10 sheet values, I recommend to ingest 3 as they are, 4 with another number, to drop 2, and to hold 1. No data are changed.

| FRB, quantity | Sheet | In the paper | Verdict | I recommend |
|---|---|---|---|---|
| 20190425A, Hα | 1.395e-14 ± 6e-17 | 1.395e-14, as the sum of four regions (Panther2023, Table 3) | agrees, as a sum | ingest, with a note (QI71) |
| 20190425A, [NII] 6584 | 4.58e-15 ± 2e-17 | 4.58e-15, from the ratios of the same regions | agrees, as a sum | ingest, with a note (QI71) |
| 20220912A, Hα | 1.23e-15 ± **5e-19** | 1.23e-15 ± **5e-17** (Ravi2023b, p. 6) | value agrees, error is 100 times too small | **hold**, ask V. Ravi (QI72) |
| 20220912A, SFR (SED) | 0.1 ± 0.1 | about 0.1, from Hα, no error | not an SED value | **drop**: in the Repo already, as `SFR_nebular` |
| 20210410D, Hα | 1.5e-16 | 1.5e-16, **not** corrected for the Milky Way, no error (Caleb2023, Table 1 and Sect. 4.6.1) | agrees | ingest **2.15e-16**, corrected (QI73) |
| 20240304B, SFR (nebular) | 0.150 | **0.0908** +0.0041 −0.0031, averaged over 100 Myr (Caleb2026, Table 2) | differs: arXiv value | ingest 0.0908 as `SFR_photom` (QI74) |
| 20240304B, log Z (gas) | −0.70 | Only for the **stars**: Z = 0.1091 +0.0036 −0.0032 | not in the paper | **drop**, and ingest `Z_stellar` (QI74) |
| 20200120E, SFR (SED) | 1.06 ± 0.20 | 1.06 +0.18 −0.20, from resolved stars (Rao2027, Table 2) | agrees | ingest **0.80** +0.13 −0.15 as `SFR_photom` (QI75) |
| 20240114A, log Z (gas) | −0.15 | 12+log(O/H) ~ 8.5, no error (Bruni2025, p. 4) | differs: −0.19 for a Sun of 8.69 | ingest `Z_gas` = 0.65 (QI76) |
| 20240209A, log Z (gas) | −0.22 ± 0.06 | −0.22 ± 0.06 (Eftekhari2025, Table 2) | agrees | ingest `Z_gas` = 0.603 +0.089 −0.078 (QI77) |

Line fluxes are in erg/s/cm², SFRs in Msun/yr.

**20190425A (Panther2023).** The paper has no total flux. The sheet added the four regions of Figure 8: 1.64 + 7.76 + 1.64 + 2.91 = 13.95 (× 10⁻¹⁵). The fluxes are corrected for the Milky Way. They miss the light between the regions: the paper gives an SFR of 0.154 for their sum, and about 1 for the whole field. The SFR in the JSON stays 1.5 ± 0.5 (Bhardwaj2024, QI19). Hβ and [OIII] have only a ratio, so they cannot go in.

**20220912A (Ravi2023b).**
- The flux is for the central square arcsecond only.
- The paper does not say if it is corrected for the Milky Way. At E(B−V) = 0.2 that is a factor of about 1.6, much more than the 7% of 20240312D. The SFR of 0.1 follows from the flux as printed, but this does not settle it.

**20210410D (Caleb2023).** The paper turns the flux into a surface brightness of 4.65e-16, "by correcting the flux by Galactic extinction and surface brightness dimming". I reproduce that number with a correction of 0.39 mag, so the printed flux is the uncorrected one. The corrected one is 2.15e-16. The build would compute an SFR of about 0.06 from it, which you accepted in QI10.

**20240304B (Caleb2026).** The Repo has the published stellar mass already. The Hα flux of the paper includes [NII], so I leave it out. The supplement, which has the details of the fit, is not in the folder. I do not need it for these values.

**20200120E, M81 (Rao2027).** The SFR is an average over about 90 Myr, for the disk between 2.4 and 14 kpc. The paper has two values. 1.06 counts stars of all masses, from zero to infinity. 0.80 uses the usual mass limits, and the paper says that this correction is needed to compare with other SFRs. The Repo also has 0.6 ± 0.2 from Hα (Bhardwaj2021), which stays.

**20240114A (Bruni2025).**
- The paper has nine line fluxes in Table B.1, which neither the sheet nor the Repo has. They are corrected for the Milky Way only, as the Repo needs. The slit covers 40% of the galaxy.
- Hα/Hβ gives A_V = 2.7, close to the 2.8 ± 0.3 of the paper. But [OIII]/Hβ from the table is 0.65 in log, and the text has 0.498. I cannot explain this.
- With its dust correction, the SFR of the paper is 0.36 in the slit and about 0.9 in total. The Repo has 0.061 (Bhardwaj2025), which you chose to keep. It stays, but it will not match an A_V of 2.7.

**20240209A (Eftekhari2025).**
- The galaxy has no emission lines. So its gas metallicity comes from the Prospector fit, and depends mostly on the assumptions of the fit. The values of Gordon2023 in the Repo are of the same kind.
- **The Repo has an SFR below 0.36, and the published paper has below 0.31.** The sheet is right (QI77).

#### The last seven papers: questions

- **QI71. 20190425A: ingest the sums of the four regions?** I recommend yes, with a `Note` that they are sums and not the whole galaxy. The errors are mine, from Table 3: 5e-17 for Hα, close to the sheet.
>A. Ok, ingest the sums.
- **QI72. 20220912A: hold the Hα flux, and ask V. Ravi if it is corrected for the Milky Way?** I recommend yes. I would add a question to `questions_to_ask.md`. The other option is to ingest it as printed, with a note, as for 20240312D.
>A. Ingest as printed, with a note
- **QI73. 20210410D: ingest the corrected flux, 2.15e-16, with no error (−999)?** I recommend yes.
>A. Include the corrected flux.  Adopt no error
- **QI74. 20240304B: ingest `SFR_photom` = 0.0908 and `Z_stellar` = 0.1091, and no gas metallicity?** I recommend yes. The fit does not use Prospector, so its SFR goes to `SFR_photom`, as for Lee-Waddell2023.
>A. Agreed, do your recommendation
- **QI75. 20200120E: 0.80 or 1.06?** I recommend 0.80 +0.13 −0.15, which can be compared with the other SFRs. It would go to `SFR_photom` with the code `Rao2027`, the year of publication. The sheet has 1.06.
>A. Ok, use your recommendation
- **QI76. 20240114A: ingest `Z_gas` = 0.65 with no error, and the nine line fluxes too?** I recommend yes to both.
>A. Yes
- **QI77. 20240209A: ingest `Z_gas`, and correct the limit on the SFR from 0.36 to 0.31?** I recommend yes to both.
>A. Yes to both

#### The last seven papers: answers to prompt 7.4 (2027-01-01, Claude Opus 5.6)

**The trial is clean.** The seven host JSONs pass the audit, with 61 expected changes. No question is open.

| Host | New in the JSON | Source |
|---|---|---|
| 20190425A | Hα 1.395e-14 ± 5e-17, [NII] 6584 4.58e-15 ± 2e-17 | Panther2023, sums of four regions (QI71) |
| 20220912A | Hα 1.23e-15 ± 5e-17, as printed | Ravi2023b (QI72) |
| 20210410D | Hα 2.15e-16, no error; `SFR_nebular` 0.061, computed from it | Caleb2023 (QI73) |
| 20240304B | `SFR_photom` 0.0908 +0.0041 −0.0031; `Z_stellar` 0.1091 +0.0036 −0.0032 | Caleb2026 (QI74) |
| 20200120E | `SFR_photom` 0.80 +0.13 −0.15 | Rao2027 (QI75) |
| 20240114A | Nine lines; `Z_gas` 0.646, no error; `AV_nebular` 2.89, computed from Hα/Hβ | Bruni2025 (QI76) |
| 20240209A | `Z_gas` 0.603 +0.089 −0.078; the limit on `SFR_SED` from 0.36 to **0.31** | Eftekhari2025 (QI77) |

Line fluxes are in erg/s/cm², SFRs in Msun/yr, metallicities in solar units.

- **Published SFRs stay:** `SFR_nebular` of 20190425A (1.5), 20220912A (> 0.1), 20200120E (0.6) and 20240114A (0.061).
- **20240114A:** the SFR of 0.061 (Bhardwaj2025) now stands next to an A_V of 2.89. With that A_V, Bruni2025 finds 0.36 in the slit alone. You chose to keep 0.061, so I did not change it.
- **The notes** on the sums, the slit and the correction for the Milky Way are in the `Note` columns of the tables. They do not go into the JSONs.
- **For V. Ravi:** question 12 of `questions_to_ask.md` is ready to send. Nothing waits for it.
- **The comparison script** knows that `Rao2027` is `Rao2026` of the sheet.

| Trial, with the network blocked | Result |
|---|---|
| Audit of the 7 hosts, without `--no-gdb` | 7 passed. 61 expected changes, 0 unexpected, 0 missing |
| All 236 FRBs, before and after the edit | None differs |
| All 148 hosts, before and after the edit | Only these 7 differ |
| Offline tests | 80 pass. No new test: lines without an error, `Note` columns and mixed errors are tested already |

### Values with no usable source, and close (7.6, 7.7)

#### Answers to prompt 7.6 (2027-01-01, Claude Opus 5.6)

**Result.** Of the 91 values, 87 can be traced and 4 cannot. Tracing them also shows that some are wrong, or are not what the column says. My recommendation:

| | Values | Sizes | Lines | Other |
|---|---|---|---|---|
| Ingest: in a PDF of the folder | 54 | 49 | 5 | |
| Wait for a published PDF: I found them only in arXiv versions | 9 | 6 | 2 | 1 SFR |
| Drop | 20 | 16 | | 2 SFRs, 1 redshift, 1 P(O given x) |
| Already in the Repo (Bruni2025, last prompt 7.4) | 8 | | 8 | |

Each value is in `reconcile_ingest_decisions.csv`, with what the paper prints. No data, code or JSON changed.

**Sizes to ingest (49)**

| Paper | Hosts | Unit | What it is |
|---|---|---|---|
| Sharma2024, Suppl. Table 6 | 29 | kpc | Half-light radius, no errors |
| Pastor-Marazuela2026, Table D1 | 8 | arcsec | Half-light radius |
| Bhardwaj2024a, Table 2 | 4: 20181220A, 20181223C, 20190418A, 20190425A | kpc | Half-light radius, no errors |
| Ibik2024, Table 3 and text | 3: 20190110C, 20191106C, 20200223B (also in arcsec) | kpc | Half-light radius from DESI |
| Bhandari2022, Ravi2023b, Eftekhari2025 | 1 each: 20180301A, 20220912A, 20240209A | kpc | Effective radius |
| Dial2026 | 1: 20250613A | arcsec | Galfit |

**Errors in the sheet** (to tell the Italian team)

- **20220920A, Hβ and [OIII] 5007:** these are the fluxes of 20220914A, the row above in Table 5 of Law2024. The right ones are 3.41e-16 and 1.5(3)e-16, not 9.0e-17 and 7.5e-17.
- **20221012A:** Hβ is 1.00(4)e-16; the sheet has 1e-18. For [OIII] 5007 the value is right, but the error is ten times too small.
- **20210117A, `Reff_kpc` 3.6:** this is the label of the 1″ scale bar in the image of Bhandari2023. The paper says that the host is not resolved.
- **20240114A, `Reff` 1.6″ and 3.85 kpc:** half of the visible extent of the galaxy in Bruni2025 (3.2″ × 2.8″), not a half-light radius. Bhardwaj2025 (arXiv) has 0.4″ and 0.9 kpc.
- **20210603A, SFR 0.24 ± 0.06:** it is from Hα (Cassanelli2023), not from an SED fit.
- **20221012A, error of `Reff` (1.2″):** Law2024 gives no error, and I found no other source.

**The DSA hosts have two sizes that disagree.** For 11 hosts the sheet has `Reff` from Law2024 and `Reff_kpc` from another paper: Sharma2024 for ten, Ravi2023 for 20220319D. The two are not one size in two units. With the scale at the redshift, the radius of Law2024 is from 0.8 to 2.6 times that of Sharma2024 for the ten. Law2024 takes its radii from the catalogues (the Kron radius for Pan-STARRS); Sharma2024 measured half-light radii.

**To drop (20)**

- **11 radii of Law2024**, if you take Sharma2024 (QI79). Also the 2.7 kpc of 20220319D (Ravi2023): Sharma2024 has 2.09.
- **3 that are not sizes:** 20210117A and the two of 20240114A (above).
- **20180301A, 1.18″:** computed in the sheet from the 5.80 kpc of Bhandari2022, which is kept.
- **SFR of 20190523A (0.89) and 20191228A (0.03):** in none of the PDFs in the folder. The Repo has its own SFRs for both.
- **Redshift of 20231007B (0.04):** from the REGALADE catalogue, not an FRB paper. CHIME2025 did not observe this host and gives no redshift.
- **P(O given x) of 20210603A (1.0):** marked `this_work` in the sheet. Cassanelli2023 has a chance probability of 1e-3, which is another quantity.

**To wait for a PDF (9)**

| PDF | Values |
|---|---|
| Michilli2023 | Sizes of 20180814A and 20190303A |
| Ibik2024b | Sizes of 20181030A and 20190417A |
| Li2025 | Size of 20220529A (arcsec and kpc) |
| Moroianu2026 | Hα of 20190417A |
| Bhandari2023 | Hα of 20210117A |
| Cassanelli2023 | SFR of 20210603A |

I used arXiv versions only to find these sources. They are in my scratch folder, not in `papers/`.

#### Prompt 7.6: questions

- **QI78. Should the Repo hold sizes from papers?** Today `morphology` has only our Galfit fits, for 19 hosts. I recommend yes: a new table of sizes in `Literature/`, and a small change of the build so that it writes `reff_ang`, `reff_kpc` and a new `reff_ref` for hosts without a Galfit fit. The build would compute the unit that the paper does not print, with our redshift and cosmology. The caveat is that the methods differ (Galfit, DESI, Petrosian), so `reff_ref` must go with each value. Shall I?
>A.  For now, I wish to only include sizes from Galfit analyses.  
If there are additional ones in the literature, I will consider them.

- **QI79. Sharma2024 for the sizes of all 30 DSA hosts?** I recommend yes, and to drop the radii of Law2024 and the 2.7 kpc of Ravi2023. It is one method for all of them, and the Repo already takes their stellar masses from there. Shall I?
>A. Only if they were measured with Galfit.

- **QI80. The line fluxes of Law2024.** Table 5 has lines for ten hosts; the sheet has two of them, both with errors, and the Repo has none. I recommend to ingest nine, corrected for the Milky Way, and to leave out 20220319D, whose lines are of the nucleus only. Where the paper prints no error I would enter none (−999). The build would then also compute a nebular SFR, so I would show you those before anything is promoted. Shall I?
>A.  Yes, let us include these if they were not superseded by Sharma2024

- **QI81. Hα of 20181220A (Bhardwaj2024a)?** I recommend yes, as printed. It is corrected for the Milky Way, as ours are: with the paper's dust it gives back its SFR of 3.0. The paper prints erg/s, which must be erg/s/cm². Shall I?
>A.  Yes.  Let me know if you need the PDF

- **QI82. Can you download the six PDFs of the table above?** For 20190417A I would take Hα, [NII] and [SII] only: the authors warn that Hβ and [OIII] may be wrong. Any value whose PDF you do not want to get, I would drop.
>A.  Given my point about Galfit, revise the list and I will then download them.

- **QI83. Do you agree with the other drops?** They are the eight that QI79 does not cover: three that are not sizes, one computed size, two SFRs, one redshift and one P(O given x).
>A.  I agree

#### After your answers to QI78 to QI83: the PDFs (2027-01-01, Claude Opus 5.6)

**Three PDFs to download, not six:**

| PDF | DOI | For |
|---|---|---|
| Moroianu2026 | 10.3847/2041-8213/ae28c7 | 20190417A: Hα, [NII], [SII], and the metallicity (below) |
| Bhandari2023 | 10.3847/1538-4357/acc178 | 20210117A: Hα |
| Cassanelli2023 | 10.1038/s41550-024-02357-x | 20210603A: SFR from Hα |

**No longer needed:** Michilli2023, Ibik2024b and Li2025. They were for sizes only, and none of these is from Galfit (Li2025 takes its size from DESI; for the other two I find no Galfit in the text).

**The metallicity of 20190417A (QI40) may be settled.** Moroianu2026 (arXiv version) has 12 + log(O/H) = 7.95 ± 0.01, and says that the higher value of Ibik2024b came from a coding error. If the published PDF says the same, we need not wait for the author.

**Sizes from Galfit (QI78, QI79)**

- **In the sheet:** three hosts, all with a PDF in the folder: 20180301A (Bhandari2022), 20240209A (Eftekhari2025) and 20250613A (Dial2026).
- **Left out:** all the others, with those of Sharma2024 (isophotes, `photutils`). Ravi2023b fits a Sérsic profile to 20220912A, but does not name the software.

**Law2024 lines (QI80): superseded, so I would not ingest them.** Sharma2024 measured the lines of all 30 hosts again. The fluxes are not in the paper, but in its CSV file, of which we have a copy (`sharma2024_orig.csv`). They differ a lot from Law2024: for 20220920A, Hβ is 5.96e-16 against 3.41e-16.

- **QI84. The Galfit sizes of Gordon2025?** Its table has sizes for 23 Repo hosts that have no `morphology`; one is 20240209A, which also has the size of Eftekhari2025. The PDF is in the folder. I recommend yes, with one band per host, and Eftekhari2025 for 20240209A. Shall I?
>A. Yes, do so.

- **QI85. The line fluxes of Sharma2024?** I recommend no. They are in no PDF, and for hosts without spectral coverage the paper uses the lines predicted by the SED fit; the file does not say which ones. Do you agree to leave them out?
>A. I agree; leave those out

#### After your answers to QI84 and QI85: the tables (2027-01-01, Claude Opus 5.6)

**Result.** The three published PDFs agree with the arXiv values. The tables are ready, and the trial passes. The commands for `profx` are at the end of prompt 7.5. No JSON in the Repo changed.

| What | Hosts | Table |
|---|---|---|
| Galfit sizes, Gordon2025 (Table 3) | 20 | `gordon2025_morphology.csv` |
| Galfit sizes, one host each | 20180301A, 20240209A, 20250613A | `bhandari2022_`, `eftekhari2025_`, `dial2026_morphology.csv` |
| Hα, [NII], [SII]; metallicity | 20190417A | `moroianu2026_nebular.csv`, `moroianu2026_derived.csv` |
| Hα | 20210117A, 20181220A | `bhandari2023_nebular.csv`, `bhardwaj2024_nebular.csv` |
| SFR from Hα, 0.24 ± 0.06 | 20210603A | `cassanelli2024_derived.csv` |

**Choices that I made**

- **Sizes of Gordon2025:** the optical band (R, or I for two hosts), because every host has one. I took arcsec only. The paper's kpc are for the WMAP9 cosmology, about 2% smaller than ours, so the build computes them with our cosmology.
- **Errors:** Gordon2025 and Dial2026 give none for the sizes, so they are −999.
- **Sérsic index:** it goes in with the size, except where the paper held it fixed (20210117A, 20230708A, 20231230D).
- **New key `reff_ref`** in `morphology`: the paper of the fit. It is absent when the fit is ours. Our own fits come first, and none of them changes.
- **20210117A:** the build now also computes an SFR from Hα, 0.012, without a dust correction. Gordon2023 has 0.02 ± 0.01 from the SED.
- **20190417A, metallicity:** 12 + log(O/H) = 7.95 ± 0.01, so `Z_gas` = 0.182 ± 0.004. The published paper says that the higher value of Ibik2024b was a coding error. This closes QI40, and part 3 of question 7 in `questions_to_ask.md`.
- **20210603A, SFR:** the text has 0.24 ± 0.06, and Table 2 has the same with a ≳ sign. I took the text, with the error.
- **Cassanelli2024:** the code is renamed in the tables, and in the FRB and host JSONs of 20210603A when they are built. The `References` column of `public_hosts.csv` keeps `cassanelli2023`, because it names a folder in `$FRB_GDB`.

**Trial.** I built all 236 FRBs and 148 hosts outside the Repo. Only these 26 hosts and one FRB change, and the 81 offline tests pass. On the laptop, 25 of the 26 hosts pass the audit. 20180301A cannot pass here: its pPXF file is only on `profx`, and the stand-in file changes three values. Its size is right.

- **QI86. 20240210A and 20240312D.** For these two, Gordon2025 fits a disk and a bulge, with a size for each, and gives no size of the whole galaxy. I left them out, so 20 of the 22 hosts are in. The other choice is the disk size (7.64″ and 6.78″), with a note; Jahns-Schindler2026 quotes the disk of 20240312D as its half-light radius. I recommend to leave them out. Do you agree?
>A. Yes, leave out the sizes of 20240210A and 20240312D. (Given in the chat, 2027-01-01)

#### Answers to prompt 7.7 (2027-01-01, Claude Opus 5.6)

**Result.** 173 values are still only in the sheet; there were 364 before the ingest. Each has a known reason. 100 are dropped by your decisions, 25 wait for authors, 12 are in the Repo under another name, and 36 are E(B-V) values that the build does not fill (QI87).

| | Before the ingest | Now |
|---|---|---|
| Only in the sheet | 364 | 173 |
| Only in the Repo | 31 | 95 |
| Differ | 217 | 261 |

**Why the 173 are still only in the sheet**

| Reason | Values | Which |
|---|---|---|
| Dropped: size not from Galfit, or not a half-light radius | 66 | 24 `Reff`, 42 `Reff_kpc` (QI78, QI79, QI83) |
| Dropped: other | 34 | See the next table |
| E(B-V), for hosts with no photometry in the JSON | 36 | See QI87 |
| Waits for the authors of Verdi2026: sign of the RM | 15 | 20221113A 20221116A 20230124A 20230216A 20230307A 20230501A 20230521B 20230626A 20230628A 20230712A 20230814B 20231220A 20240213A 20240215A 20240229A |
| Waits for the authors: dust correction | 9 | The nine lines of 20190520B |
| Waits for the authors: HAWK-I Ks | 1 | Stellar mass of 20230526A |
| In the Repo under another name | 12 | See below |

**The 34 other drops**

| Quantity | Values | Reason |
|---|---|---|
| Lines | 9 of 20171020A | Ratios to Hβ = 100, not fluxes (QI47) |
| Lines | Hα 20181112A; Hβ 20191228A, 20200906A | Left out on purpose (`Bad_EM_lines`) |
| Lines | Hβ and [OIII] 5007 of 20220920A and 20221012A | Law2024, superseded by Sharma2024 (QI80) |
| Lines | [NII] 6549 of 20250206A | Not in Dong2026 |
| SFR (SED) | 20181030A, 20190303A | Already in the JSON as `SFR_photom` |
| SFR (SED) | 20220912A | Not from an SED; already in the JSON as `SFR_nebular` |
| SFR (SED) | 20190523A, 20191228A | No source found |
| SFR (nebular) | 20220725A, 20221106A | AGN (QI32) |
| P(O given x) | 20181030A, 20190425A, 20190614D, 20210603A | No PATH run, an older localization, another galaxy, not from a paper |
| RM | 20220912A, 20250613A | Only in ATels (QI11) |
| Z_gas | 20191228A, 20240304B | Rests on an undetected Hβ; only stellar in the paper |
| Stellar mass | 20230718A | It is the H I mass |
| Redshift | 20231007B | From a catalogue, not an FRB paper |

**The 12 that the Repo has under another name**

- **`SFR_photom`:** the SFR (SED) of 20171020A, 20191106C, 20200120E and 20240312D, and the SFR (nebular) of 20240304B. Two have another number: 0.80 for 20200120E (QI75; sheet 1.06), and 0.091 for 20240304B (published version; sheet 0.15).
- **`SFR_radio`:** 20221022A and 20230718A.
- **`SFR_nebular`:** 20210603A.
- **Wrong FRB in the sheet:** the four lines of 20231230A belong to 20231230D, where the Repo has them.

**The differences.** 47 are new and 3 are gone. The new ones are values that only the sheet had, or that the ingest replaced. We looked at all 47 in prompts 7.1 to 7.6, and none needs a new check.

| New differences | Number | Reason |
|---|---|---|
| Lines of 20181030A | 7 | The sheet is corrected for the dust of the host too (QI53) |
| Lines of 20121102A (4), 20210410D, 20220717A | 6 | The sheet is not corrected for the Milky Way |
| [OIII] 5007 of 20220610A | 1 | Wrong in the sheet; an upper limit |
| SFR (nebular), Muller2026 | 10 | The paper is too low by (1+z)²; the build computes it (QI31) |
| SFR (nebular) of 20190110C, 20191106C, 20220529A, 20240312D | 4 | The build computes it from the lines (QI37, QI46, QI63) |
| SFR (nebular) of 20190425A | 1 | Bhardwaj2024 instead of four regions (QI19) |
| Z_gas, Dong2026 | 8 | The sheet has the Prospector value; ours is from the lines (QI43) |
| Z_gas of 20190417A, 20230708A, 20231230D | 3 | A coding error in Ibik2024b; an upper limit; a wrong sign in the sheet |
| Stellar mass and SFR (SED) of 20220610A | 2 | The sheet's are for three galaxies (QI22) |
| Stellar mass of 20250515A | 1 | The sheet has the mass formed (QI42) |
| RM of 20180301A and 20190520B | 2 | We take the latest burst (QI66, QI67) |
| `Reff_kpc` of 20210117A | 1 | Not a size (QI83) |
| Redshift of 20240312D | 1 | Better value in Jahns-Schindler2026 (QI64) |

**Only in the Repo.** The 64 new ones are 41 Galfit sizes, 12 lines, 10 nebular SFRs and one RM. They need no action.

**How to read the report.** Its labels do not know the decisions of this doc, so it looks more open than it is:

- **Priority 1 (2 rows)** says "the repo should change". These are the nebular SFRs of 20121102A and 20200906A. You decided them, and the Repo has the new values.
- **Priority 2 (73 rows)** says "open". 60 have a decision in `reconcile_decisions.csv`, 11 are settled in this doc, and the photometric redshifts of 20240119A and 20240229A are settled by QP25 and QP26.
- **`reconcile_ingest.csv`** still suggests "ingest from paper" for values that we dropped.

**Not covered here:** the 25 FRBs of the sheet that are not in `public_hosts.csv`. The report lists them; this doc handles only FRBs that both sides have.

#### Prompt 7.7: questions

- **QI87. Shall I make the build write E(B-V) for the 36 hosts with no photometry?** The report says "the build fills it", and so did this doc. That is wrong: `build_hosts.py` asks IRSA for E(B-V) only when there is photometry to correct. I recommend yes: a small change of the build, which then asks IRSA for these hosts too. It needs a trial of all hosts, and a build of these 36 on `profx`. The alternative is to leave them empty.
>A. Yes, let's add in all the E(B-V).  
- **QI88. Shall I make the report use the decisions of this doc, before the Wrap-up?** I recommend yes. `reconcile_website.py` would show the status from `reconcile_ingest_decisions.csv` next to each row, and I would correct the E(B-V) text and the notes that are out of date. No data would change.
>A. Yes

#### After your answers to QI87 and QI88 (2027-01-01, Claude Opus 5.6)

**E(B-V) (QI87).** The build now asks IRSA for E(B-V) when a host has no photometry and no E(B-V) yet. The commands for `profx` are at the end of prompt 7.5.

- **Trial:** I built all 148 hosts outside the Repo. Only these 36 change, each by one new value, `photom.EBV`, and all 36 pass the audit.
- **Against the sheet:** IRSA agrees to 0.01 for 34 hosts. The other two lie behind much dust: 20230521B (0.793; sheet 0.835) and 20231025C (0.729; sheet 0.717). The build takes the mean of the region around the host, as for all our hosts, and the sheet has the value at the position. They need nothing.

**The report (QI88).** `reconcile_website.py` now reads the decisions of this doc.

- **New column `status`** in `reconcile_differences.csv` and `reconcile_ingest.csv`: settled, waiting or open. `reconcile_ingest.csv` also has the verdict and the note of each decision.
- **The report** lists open and settled rows apart. This replaces "How to read the report" above.
- **Taken out:** the notes of the first run that are settled, and the list of PDFs for each prompt. `reconcile_papers.csv` now has only the papers of values that are not settled.

| | Now | After the build of the 36 hosts |
|---|---|---|
| Differences that need a change or a check | 73, all settled | 73, all settled |
| Only in the sheet: settled | 112 | 112 |
| Only in the sheet: waiting for authors | 25 | 25 |
| Only in the sheet: open | 36 (E(B-V)) | 0 |

No question is open.

## Logs

### Creation of this doc (2026-12-30, Claude Opus 5.6)

- **Moved** the seven prompts of Part 7 of `prompts_build.md` here, with their numbers. Only two references to other prompts now name that doc.
- **Wrote** the Context from that doc, `prompts_differences.md` and `reconcile_ingest.csv`.
- **None of the prompts is executed yet.** No question is open.

### Prompt 7.1 (2026-12-30, Claude Fable 5.2)

- **Model:** the prompt asks for Opus. The session ran on Fable 5.2, and I did not change it.
- **Read** Sharma2024 (the PDF in the folder, and its Supplementary Information from the Nature site), Law2024 (published version, from the ApJ site) and Ravi2023 (arXiv only).
- **Compared** the stellar masses of the three hosts in the two tables, the two papers and the sheet. The Repo has the Sharma2024 values; the sheet has Law2024 (20220207C, 20221012A) and Ravi2023 (20220319D).
- **Checked** `logMstar` of all 30 hosts of `sharma2024_orig.csv` against Suppl. Table 6 (28 agree; the other two are the known older fits), the conversion to `sharma2024_derived.csv`, and that all 30 host JSONs have the `Mstar` of the table.
- **Ran** the steps of `Massage_Sharma2024.ipynb` in memory, and compared the result with the table. Nothing was written.
- **Copied** `Law2024.pdf` and `Sharma2024_supplement.pdf` into `~/Astronomy/FRB/website/papers/`.
- **Changed** no data, no code and no JSON. Only this doc.
- **Open:** QI1, QI2 and QI3.

### Prompt 7.1b (2026-12-30, Claude Opus 5.6)

- **Wrote** prompt 7.1b from the answer to QI3, and executed it.
- **Changed** `frb/data/Galaxies/Literature/Massage_Sharma2024.ipynb`: two cells added, three edited, all outputs new.
- **Ran** it in a temporary folder and compared its table with `sharma2024_derived.csv`: every value is equal.
- **Compared** log M* and its errors in `sharma2024_orig.csv` with Suppl. Table 6 again, this time with a script: 28 hosts agree, and the other two are 20221027A and 20221029A.
- **Corrected** two details in the answers to 7.1: the surviving fraction is 59% to 72% (not 71%), and the sampler of Ravi2023 is `emcee`.
- **Changed** no data and no JSON. QI1, QI2 and QI3 are closed.

### Prompt 7.2 (2026-12-30, Claude Opus 5.6)

- **Wrote** the plan, and `website/reconcile_ingest_decisions.csv` with one row for each of the 256 values: status, target table, column, unit and note. This is the second file of QS4.
- **Changed** `website/reconcile_website.py`: it reads the new file for the sheet-only values. I tested it in memory, so the report and the three CSVs are not rewritten. The next run will list 255 values to ingest, not 256 (Hβ of 20180301A is in the JSON), and none of the 30 DSA masses.
- **Checked** which PDFs in the folder are the published versions. Dial2026 and Dong2026 are arXiv versions, and so are Connor2025 and Marnoch2026, which are not needed here. Searched Crossref and arXiv for published versions of the arXiv papers.
- **Read** the tables with these values in the 13 published PDFs, and Dong2026. Downloaded seven arXiv versions into a scratch folder for the plan only: Verdi2026, Ibik2024a, Ng2024, Caleb2023, Ravi2023b, Li2025 and Caleb2025.
- **Compared** the 18 masses of Gordon2025 (all agree), the lines of Muller2026 (three problems), and the RM signs of Verdi2026 and Sherman2024. The full check, value by value, is prompt 7.3.
- **Changed** no data and no JSON.
- **Open:** QI4 to QI11.

### Answers to QI4 to QI11, and prompt 7.2b (2026-12-31, Claude Opus 5.6)

- **Wrote** prompts 7.2b and 7.2c. They are not executed yet.
- **Created** `website/questions_to_ask.md`, with the question on the RM signs and the one on the two Hα/Hβ ratios.
- **Updated** `website/reconcile_ingest_decisions.csv` with your decisions, and the rule on papers in the Context.
- **Changed** no data, no code and no JSON. No question is open.

### Prompt 7.2b (2026-12-31, Claude Opus 5.6)

- **Changed the code:** `build_hosts.py`, `nebular.py`, `defs.py`, `frb/figures/galaxies.py`, and the offline tests in `test_build.py`.
- **Changed the tables:** the new column `Skip_SFR_nebular` and one comment in `public_hosts.csv`, and the error of Hβ of 20190523A in `heintz2020_nebular.csv`.
- **Changed in `website/`:** `build_expected.py` (same rules, in its own code), two rows in `build_expected.csv`, `reconcile_lib/cmp_host.py`, `reconcile_ingest_decisions.csv`, and `link_sheet_and_repo.md` and `.csv`.
- **Built** all 148 hosts outside the Repo with the old and the new code: identical, except for the two planned values of 20190523A.
- **Ran** the offline tests: 78 pass (71 before).
- **Wrote** the commands of prompt 7.2c.
- **Changed no JSON** in the Repo. No question is open.

### Prompt 7.3, Gordon2025 (2026-12-31, Claude Opus 5.6)

- **Compared** the 18 masses of the sheet with Table 3 of the published PDF, with a script: all agree.
- **Computed** 12 of the 17 *K*-band masses again from published magnitudes: 11 agree within 0.02 dex, and 20231230D within 0.10.
- **Found** that the HAWK-I Ks of 20230526A is about 2 mag too bright, and so its mass about 0.8 dex too high.
- **Filled in** `paper_value` and `verdict` for the 18 rows of `reconcile_ingest_decisions.csv`, and added question 3 to `questions_to_ask.md`.
- **Changed** no data, no code and no JSON.
- **Open:** QI12 and QI13.

### Prompt 7.4, Gordon2025 (2026-12-31, Claude Opus 5.6)

- **Wrote** `gordon2025_kband_derived.csv` (16 hosts) and `gordon2025_derived.csv` (1), and their entries in `all_refs.csv`.
- **Added** 68 rows to `build_expected.csv`. `build_expected.py` now has a list of the ingested tables, for the `source` column.
- **Updated** the list of mass references in `defs.py`, and two files of `reconcile_lib`, so that the comparison with the sheet knows `Gordon2025_Kband`.
- **Built** the 17 hosts outside the Repo with the commands of prompt 7.5: all pass the audit. Built all 148 too: no other host changes.
- **Updated** `reconcile_ingest_decisions.csv`: 17 values `in table`, 20230526A waits. `decision` is still blank for you to sign.
- **Changed** the errors of the 17 masses from −999 to 0.3 dex, at your request, and repeated the trial, the audit and the tests. Added question 4 to `questions_to_ask.md`.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI12 and QI13 are closed, and no question is open.

### Prompt 7.3, Pastor-Marazuela2026 (2026-12-31, Claude Opus 5.6)

- **Compared** the redshift of 20230503E and its type with the published PDF: both agree with Tables 1 and D1.
- **Found** a second value in the paper, 0.29 ± 0.26, in Section 4.1.4 and Table D3.
- **Filled in** the two rows of `reconcile_ingest_decisions.csv`, and added question 5 to `questions_to_ask.md`.
- **Corrected** the plan (7.2): this redshift gives no offset in kpc.
- **Changed** no data, no code and no JSON.
- **Open:** QI14 and QI15.

### Prompt 7.4, Pastor-Marazuela2026 (2026-12-31, Claude Opus 5.6)

- **Wrote** the redshift of 20230503E (0.32 ± 0.15, `phot`, `PastorMarazuela2025`) into `public_hosts.csv`. Only this row changes.
- **Updated** `build_expected.csv`: 8 new rows, two of which replace old ones. `build_expected.py` now has a list of the ingested redshifts, for the `source` column.
- **Built** the host outside the Repo with the command of prompt 7.5: it passes the audit. Built all 148 too: no other host changes. 78 offline tests pass.
- **Updated** the two rows of `reconcile_ingest_decisions.csv` to `in table` (`decision` is still blank for you to sign), and question 5 of `questions_to_ask.md`.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI14 and QI15 are closed, and no question is open.

### Prompt 7.3, Bhandari2022 (2026-12-31, Claude Opus 5.6)

- **Compared** the P(O|x) of 20190614D with Table A2 of the published PDF: the number agrees (0.5825), but it is for galaxy B of Law2020, and the host in the Repo and in the sheet is galaxy A.
- **Compared** the positions of all 16 rows of Table A2 with the Repo hosts: only 20190614D and 20191001A are more than 0.9″ away.
- **Filled in** the row of `reconcile_ingest_decisions.csv`, and added question 6 to `questions_to_ask.md`.
- **Corrected** the plan (7.2) and one line of `prompts_differences.md`, which called the value "confirmed".
- **Changed** no data, no code and no JSON.
- **Open:** QI16 and QI17.

### Answers to QI16 and QI17, and prompt 7.3, Bhardwaj2024 (2026-12-31, Claude Opus 5.6)

- **Closed Bhandari2022** with your answers: P(O|x) of 20190614D stays blank (`drop` in `reconcile_ingest_decisions.csv`), and galaxy A stays the host. Removed question 6 from `questions_to_ask.md`. No prompt 7.4 or 7.5 is needed.
- **Compared** the three SFRs with Table 2 of the published PDF: all agree. Computed two of them again from the Hα fluxes.
- **Found** that footnotes f and g of Table 2 are probably swapped. Not confirmed: VizieR and SDSS did not answer.
- **Filled in** the three rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI18 and QI19.

### Prompt 7.4, Bhardwaj2024 (2026-12-31, Claude Opus 5.6)

- **Added** `SFR_nebular` and `SFR_nebular_err` of four hosts to `bhardwaj2024_derived.csv`. `all_refs.csv` does not change.
- **Added** 12 rows to `build_expected.csv`, and the table to the list of ingested tables in `build_expected.py`.
- **Built** the 4 hosts outside the Repo with the command of prompt 7.5: all pass the audit. Built all 148 too: no other host changes. 78 offline tests pass.
- **Updated** `reconcile_ingest_decisions.csv`: three values `in table` (`decision` is still blank for you to sign), and the SFR of 20190425A from Panther2023 is `drop`, by your answer to QI19. As you answered, there is no question for M. Bhardwaj.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI18 and QI19 are closed, and no question is open.

### Prompt 7.3, Ryder2023, Rajwade2022 and Glowacki2024 (2026-12-31, Claude Opus 5.6)

- **Compared** the four values of the sheet with the published PDFs: all are in the papers.
- **Found** that the two of Ryder2023 (20220610A) are for three galaxies together. Gordon2024 has values for G1, the host in the Repo.
- **Found** that the mass of 20201123A is already in its JSON as `Mstar_spec`, and that the paper gives its error (0.3 dex).
- **Filled in** the four rows of `reconcile_ingest_decisions.csv`, and corrected the note on that error.
- **Changed** no data, no code and no JSON.
- **Open:** QI20, QI21 and QI22.

### Prompt 7.4, Rajwade2022, Gordon2024 and Glowacki2024 (2026-12-31, Claude Opus 5.6)

- **Read** the published PDF of Gordon2024, which replaces Ryder2023 for 20220610A (QI22).
- **Wrote** `rajwade2022_derived.csv`, `gordon2024_derived.csv` and `glowacki2024_derived.csv`, and their entries in `all_refs.csv`.
- **Added** 16 rows to `build_expected.csv`, and the three tables to the list in `build_expected.py`.
- **Updated** the list of mass references in `defs.py` (a comment), and `reconcile_lib/cmp_derived.py`, so that the comparison with the sheet mentions `SFR_radio`.
- **Built** the 3 hosts outside the Repo with the command of prompt 7.5: all pass the audit. Built all 148 too: no other host changes. 78 offline tests pass.
- **Updated** `reconcile_ingest_decisions.csv`: two values `in table` (`decision` is still blank for you to sign), and the two of Ryder2023 are `drop`, by your answer to QI22.
- **Ran** `reconcile_website.py` by mistake, and put its three output files back as they were.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI20, QI21 and QI22 are closed, and no question is open.

### Prompt 7.3, McKinven2025 (2026-12-31, Claude Opus 5.6)

- **Compared** the three values of 20221022A with the published PDF: the mass and the SFR agree, and the RM agrees only when rounded.
- **Found** the RM of the sheet in the preprint. The published paper gives only "about −40". The two errors of the sheet on the mass and the SFR have no source.
- **Computed** the mass and the SFR again from the numbers in the Methods: both are consistent with the paper.
- **Filled in** the three rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI23, QI24 and QI25.

### Prompt 7.4, McKinven2025 (2026-12-31, Claude Opus 5.6)

- **Added** the RM of 20221022A to `FRBs_base.csv`, from the preprint (QI23). Only this row changes.
- **Wrote** `mckinven2025_derived.csv` and its entry in `all_refs.csv`.
- **Added** 12 rows to `build_expected.csv`. `build_expected.py` now has a list of the ingested RMs too, for the `source` column.
- **Updated** the list of mass references in `defs.py` (a comment), and the rule on papers in the Context.
- **Built** both JSONs outside the Repo with the commands of prompt 7.5: both pass the audit. Built all 236 FRBs and all 148 hosts too: nothing else changes. 78 offline tests pass.
- **Updated** the three rows of `reconcile_ingest_decisions.csv` to `in table` (`decision` is still blank for you to sign).
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI23, QI24 and QI25 are closed, and no question is open.

### Prompt 7.3, Tendulkar2017 (2026-12-31, Claude Opus 5.6)

- **Compared** the four line fluxes of 20121102A with Table 1 of the published PDF: all agree. [NII] 6549 is an upper limit.
- **Computed** the correction for Galactic extinction, and tested it on the four lines that the Repo already has.
- **Filled in** the four rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI26 and QI27.

### Prompt 7.4, Tendulkar2017 (2026-12-31, Claude Opus 5.6)

- **Added** four lines to `tendulkar2017_nebular.csv`, corrected with A_V = 2.42, and changed the error of [NII] 6584 from −999 to 999.
- **Added** 13 rows to `build_expected.csv`, and the table to the list in `build_expected.py`.
- **Built** the host outside the Repo with the command of prompt 7.5: it passes the audit. Built all 148 too: no other host changes. 78 offline tests pass.
- **Updated** the four rows of `reconcile_ingest_decisions.csv` to `in table` (`decision` is still blank for you to sign).
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI26 and QI27 are closed, and no question is open.

### Prompt 7.3, Rajwade2024 (2026-12-31, Claude Opus 5.6)

- **Compared** the Hα flux and the SFR of 20220717A with the published PDF (text and Fig. 6): both agree. The paper calls the flux an underestimate, and the SFR a lower limit.
- **Computed** the SFR again from the flux, the correction for Galactic extinction, and the SFR that the build would give.
- **Asked** IRSA for E(B-V) at the published position of the host: 0.0788.
- **Filled in** the two rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI28 and QI29.

### Prompt 7.4, Rajwade2024 (2026-12-31, Claude Opus 5.6)

- **Wrote** `rajwade2024_nebular.csv` (Hα, corrected with E(B-V) = 0.0788) and `rajwade2024_derived.csv` (the published SFR, as a lower limit), and their entries in `all_refs.csv`.
- **Added** 6 rows to `build_expected.csv`, and the two tables to the list in `build_expected.py`.
- **Built** the host outside the Repo with the command of prompt 7.5: it passes the audit. Built all 148 too: no other host changes. 78 offline tests pass.
- **Updated** the two rows of `reconcile_ingest_decisions.csv` to `in table` (`decision` is still blank for you to sign).
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI28 and QI29 are closed, and no question is open.

### Prompt 7.3, Muller2026 (2026-12-31, Claude Opus 5.6)

- **Compared** the 68 sheet values with Tables 2 and 3 and Section 3.2 of the published PDF: 63 agree and 5 differ. Table 2 was compared by a script, and Tables 2 and 3 were read on the page image too.
- **Computed** the nebular SFRs again: the published ones seem to use the comoving distance, and are too low by (1+z)².
- **Computed** the six metallicities again, and the A_V and SFRs that the build would give.
- **Filled in** the 68 rows of `reconcile_ingest_decisions.csv`.
- **Corrected** the remark on the SFRs of Muller2026 in the plan (point 5).
- **Changed** no data, no code and no JSON.
- **Open:** QI30 to QI35.

### Prompt 7.4, Muller2026 (2026-12-31, Claude Opus 5.6)

- **Wrote** three tables, `muller2026_nebular.csv`, `muller2026_derived.csv` and `muller2026_20230708a_derived.csv`, and their entries in `all_refs.csv`.
- **Set** `Skip_SFR_nebular` for the two AGN hosts in `public_hosts.csv`.
- **Added** 204 rows to `build_expected.csv`, and the three tables and the source of the computed A_V and SFR to `build_expected.py`.
- **Tests:** added `test_literature_error_columns`, and updated the list of hosts in `test_skip_SFR_nebular`. 79 offline tests pass.
- **Built** the 12 hosts outside the Repo with the command of prompt 7.5: all pass the audit. Built all 148 too: no other host changes.
- **Added** question 6 to `questions_to_ask.md`, and updated two comments in `defs.py`.
- **Updated** the 68 rows of `reconcile_ingest_decisions.csv`: 56 are `in table`, and the 12 published SFRs are `drop` (QI31).
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI30 to QI35 are closed, and no question is open.

### Prompt 7.3, Ibik2024 (2026-12-31, Claude Opus 5.6)

- **Compared** the 13 sheet values with Table 3 of the published PDF, on the page image: all agree.
- **Computed** A_V, the SFRs and the metallicities again from the fluxes. The paper's statement on dust and its metallicities do not follow from them.
- **Read** the formula for the metallicity of 20190417A in the arXiv version of Ibik2024b, from an earlier session.
- **Filled in** the 13 rows of `reconcile_ingest_decisions.csv`, and added a note to the metallicity of 20190417A.
- **Changed** no data, no code and no JSON.
- **Open:** QI36 to QI40.

### Prompt 7.4, Ibik2024 (2026-12-31, Claude Opus 5.6)

- **Wrote** `ibik2024_nebular.csv` and `chang2015_derived.csv`, and their entries in `all_refs.csv`.
- **Removed** the published `SFR_nebular` of 20190110C and 20191106C from `ibik2024a_derived.csv` (QI37).
- **Added** 49 rows to `build_expected.csv`, in place of two older ones, and the two tables to `build_expected.py`.
- **Built** the 3 hosts outside the Repo with the command of prompt 7.5: all pass the audit. Built all 148 too: no other host changes. 79 offline tests pass.
- **Added** question 7 to `questions_to_ask.md`, and updated one comment in `defs.py`.
- **Updated** the 13 rows of `reconcile_ingest_decisions.csv`: all are `in table`. 20190417A waits for the author.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI36 to QI40 are closed, and no question is open.

### Prompt 7.3, Dong2026 and Dial2026 (2027-01-01, Claude Opus 5.6)

- **Compared** the 55 sheet values with the arXiv versions, by script: 53 agree, 1 differs, and 1 is not in the paper. Two that agree have a wrong error. I checked Tables 2, 3 and 4 of Dong2026 on the page images, and read the value of Dial2026 in its text.
- **Computed** the O3N2 metallicities, A_V and SFRs again from the fluxes. Tables 2 and 3 of Dong2026 disagree on the gas metallicity, by 1.4 dex for 20250515A.
- **Checked** arXiv: both papers still have only version 1.
- **Found** that the RM of 20250316A is from CHIME/FRB Collaboration 2025b, and not Cook2025 as in the sheet.
- **Filled in** the 55 rows of `reconcile_ingest_decisions.csv`, and added a note to the RM of 20250316A.
- **Changed** no data, no code and no JSON.
- **Open:** QI41 to QI45.

### Prompt 7.4, Dong2026 and Dial2026 (2027-01-01, Claude Opus 5.6)

- **Wrote** `dong2026_nebular.csv`, `dong2026_derived.csv` and `dong2026_limits_derived.csv`, and their entries in `all_refs.csv`. Added `Z_gas` to `dial2026_derived.csv`, and two RMs to `FRBs_base.csv`.
- **20220529A** takes its stellar mass from Dong2026, by your answer to QI42, and the rest of Table 2 with it.
- **Added** 379 rows to `build_expected.csv`, and the tables and RMs to `build_expected.py`.
- **Built** the 11 JSONs outside the Repo with the commands of prompt 7.5: all pass the audit. Built all 148 hosts and 236 FRBs too: nothing else changes. 79 offline tests pass.
- **Added** question 8 to `questions_to_ask.md`, and updated two comments in `defs.py`.
- **Updated** the 55 rows of `reconcile_ingest_decisions.csv`: 54 are `in table`, and [NII] 6548 of 20250206A is `drop`. Added a row for the stellar mass of 20220529A.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI41 to QI45 are closed.
- **QI46** is answered: the nebular SFR of 20220529A from Li2025 is `drop` in `reconcile_ingest_decisions.csv`. No question is open.

### Prompt 7.3, Lee-Waddell2023 (2027-01-01, Claude Opus 5.6)

- **Compared** the 11 sheet values with the published PDF, with Table 7 on the page image. The SFR and the metallicity agree. The nine lines are ratios to Hβ = 100 of one H II region, and not fluxes.
- **Computed** the metallicity of region A again: the same as in the paper with its method, and 0.2 dex lower with two others.
- **Filled in** the 11 rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI47 to QI49.

### Prompt 7.4, Lee-Waddell2023 (2027-01-01, Claude Opus 5.6)

- **Wrote** `leewaddell2023_derived.csv`, and its entry in `all_refs.csv`.
- **Added** 12 rows to `build_expected.csv`, and the table to `build_expected.py`.
- **Built** the host outside the Repo with the command of prompt 7.5: it passes the audit. Built all 148 too: no other host changes. 79 offline tests pass.
- **Updated** three comments in `defs.py`.
- **Updated** the 11 rows of `reconcile_ingest_decisions.csv`: 2 are `in table`, and the 9 lines are `drop`. Added a row for the stellar mass.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI47 to QI49 are closed, and no question is open.

### Prompt 7.3, Chen2025 (2027-01-01, Claude Opus 5.6)

- **Compared** the nine sheet values with Table 1 of the published PDF, on the page image: all agree.
- **Computed** A_V, the Hα luminosity, the SFR and the surface brightness again. The fluxes of Table 1 seem to be corrected for the dust of the host too, which the text does not say.
- **Filled in** the nine rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI50 to QI52.

### Prompt 7.4, Chen2025 (2027-01-01, Claude Opus 5.6)

- **Ingested nothing**, by your answers: the line fluxes wait for the authors. I wrote no table, and made no build and no test run, because no data and no code changed.
- **Added** question 9 to `questions_to_ask.md`.
- **Updated** the nine rows of `reconcile_ingest_decisions.csv` to `wait: dust correction`.
- **Changed** no data, no code and no JSON. QI50 to QI52 are closed, and no question is open.

### Prompt 7.3, Bhardwaj2021b (2027-01-01, Claude Opus 5.6)

- **Compared** the eight sheet values with the published PDF, with Table 9 on the page image: all values agree. The sheet errors of Hα and [OII] are ten times too small.
- **Found** that the fluxes are corrected for the dust of the host too. Computed them with only the correction for the Milky Way, and checked Hβ with Figure 7.
- **Computed** the metallicity again: 8.44 to 8.45, as in the paper.
- **Filled in** the eight rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI53 to QI56.

### Prompt 7.4, Bhardwaj2021b (2027-01-01, Claude Opus 5.6)

- **Wrote** `bhardwaj2021b_nebular.csv`, with a `Note` column, and its entry in `all_refs.csv`. Added `Z_gas` to `bhardwaj2021b_derived.csv`.
- **Added** 25 rows to `build_expected.csv`, and both tables to `build_expected.py`.
- **Built** the host outside the Repo with the command of prompt 7.5: it passes the audit. Built all 148 too: no other host changes. 80 offline tests pass, with a new one for the `Note` column.
- **The first build failed**, with `skip_surveys`: it needs the dust map from the network for the literature photometry. With `keep_photom` it does not, so prompt 7.5 uses that.
- **Added** question 10 to `questions_to_ask.md`, and updated one comment in `defs.py`.
- **Updated** the eight rows of `reconcile_ingest_decisions.csv` to `in table`.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI53 to QI56 are closed, and no question is open.

### Prompt 7.3, Ng2024 (2027-01-01, Claude Opus 5.6)

- **Compared** the four RMs of the sheet with the published PDF (`Ng2025.pdf`), with Tables 2 and 3 on the page images: all agree. The three RMs of this paper that the Repo has agree too.
- **Found** RMs for two more FRBs of the Repo, which the sheet does not have: 20191106C and 20181119A.
- **Filled in** the four rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI57 to QI60.

### Prompt 7.3, McKinven2023 (2027-01-01, Claude Opus 5.6)

- **Compared** the three RMs of the sheet with the published PDF (`Mckinven2023.pdf`), with Table 2 on the page images. They agree within the errors, but come from two different columns.
- **Checked** the RM of 20181119A too (QI59): +480.95 ± 0.59.
- **Listed** what the new code `Ng2025` changes (QI60). It is for prompt 7.4.
- **Filled in** the three rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON. QI57 to QI60 are answered.
- **Open:** QI61.

### Prompt 7.4, Ng2025 and McKinven2023 (2027-01-01, Claude Opus 5.6)

- **Added** nine RMs to `FRBs_base.csv`, and changed the code `Ng2024` to `Ng2025` in three other rows (QI60).
- **Used `RM_FDF`** for McKinven2023. You confirmed it afterwards (QI61).
- **Updated** `build_expected.csv`: 60 new rows, which replace 10 older ones with the same keys. Added the sources to `build_expected.py`.
- **Added** `Ng2025` to the reference codes of `reconcile_lib/common.py`.
- **Built** the 12 JSONs outside the Repo with the command of prompt 7.5: all pass the audit. Built all 236 FRBs and 148 hosts too: nothing else changes. 80 offline tests pass.
- **Updated** the seven rows of `reconcile_ingest_decisions.csv` to `in table`. Added two, for 20191106C and 20181119A, which the sheet does not have.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI57 to QI61 are closed, and no question is open.

### Prompt 7.3, Jahns-Schindler2026 (2027-01-01, Claude Opus 5.6)

- **Compared** the three sheet values of 20240312D with the published PDF, with Table 1 and Equation 14 on the page images: all agree.
- **Found** that the SFR of 2 ± 0.06 is from the near-UV flux, and not from an SED fit. Computed the nebular SFR again from the Hα flux: 2.63 for the relation of the paper, 1.65 for that of the Repo.
- **Found** two values that the sheet does not have: the Hα flux, and a better redshift.
- **Filled in** the three rows of `reconcile_ingest_decisions.csv`.
- **Changed** no data, no code and no JSON.
- **Open:** QI62 to QI65.

### Prompt 7.4, Jahns-Schindler2026 (2027-01-01, Claude Opus 5.6)

- **Wrote** `jahnsschindler2026_nebular.csv` and `jahnsschindler2026_derived.csv`, and their entries in `all_refs.csv`.
- **Changed** the redshift of 20240312D in `public_hosts.csv` and `FRBs_base.csv`, and added its P(O|x) to `public_hosts.csv`.
- **Updated** `build_expected.csv`: 19 new rows, which replace older ones with the same keys. Added the sources to `build_expected.py`, which now also takes the redshifts of the FRB JSONs from this list.
- **Built** both JSONs outside the Repo with the commands of prompt 7.5: they pass the audit. Built all 236 FRBs and 148 hosts too: nothing else changes. 80 offline tests pass.
- **Added** question 11 to `questions_to_ask.md`, and updated one comment in `defs.py`.
- **Updated** the three rows of `reconcile_ingest_decisions.csv`: two are `in table`, and the published nebular SFR is `drop`, by QI63. Added two rows, for the Hα flux and the redshift.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI62 to QI65 are closed, and no question is open.

### Prompt 7.3, the five RM papers (2027-01-01, Claude Opus 5.6)

- **Compared** the RMs of 20180301A, 20190520B, 20240114A, 20240209A and 20250316A with the published PDFs, on the page images. Three agree.
- **Found** that the value of 20180301A is from Price et al. (2019), for a burst of 2018, and that the one of 20190520B is in the source frame. By the rule of QP44 both would change, and 20190520B would change its sign.
- **Found** that the RMs of 20190520B are in a supplement that is not in the folder.
- **Corrected** an error of mine: `Cook2025` of the sheet is the paper of the CHIME/FRB Collaboration in `Abbott2025.pdf`.
- **Filled in** the five rows of `reconcile_ingest_decisions.csv`. 20190520B stays at `PDF needed`.
- **Changed** no data, no code and no JSON.
- **Open:** QI66 to QI70.

### Prompt 7.4, the five RM papers (2027-01-01, Claude Opus 5.6)

- **Read** the RM of 20190520B in the supplement (`AnnaThomas2023_supp.pdf`, Table S2): −16358 (+298, −108) for the latest burst.
- **Added** five RMs to `FRBs_base.csv`, and the error and source of the DM of 20250316A (QI70).
- **Updated** `build_expected.csv`: 32 new rows, which replace 4 older ones with the same keys. Added the sources to `build_expected.py`, with a new list for DMs.
- **Added** `Abbott2025` to the reference codes of `reconcile_lib/common.py`.
- **Built** the five JSONs outside the Repo with the command of prompt 7.5: all pass the audit. Built all 236 FRBs and 148 hosts too: nothing else changes. 80 offline tests pass.
- **Updated** the five rows of `reconcile_ingest_decisions.csv` to `in table`, and added one for the error of the DM.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI66 to QI70 are closed, and no question is open.

### Prompt 7.3, the last seven papers (2027-01-01, Claude Opus 5.6)

- **Compared** the 10 sheet values of Panther2023, Ravi2023b, Caleb2023, Caleb2026, Rao2027, Bruni2025 and Eftekhari2025 with the published PDFs. The tables are read on the page images.
- **Found** an error that is 100 times too small (Hα of 20220912A), an uncorrected flux (20210410D), and two values of 20240304B that are not in the published paper.
- **Found** nine line fluxes of 20240114A that the sheet does not have, and a limit in the Repo that differs from the published paper (SFR of 20240209A).
- **Filled in** the 10 rows of `reconcile_ingest_decisions.csv` as `ready to check`.
- **Changed** no data, no code and no JSON.
- **Open:** QI71 to QI77.

### Prompt 7.4, the last seven papers (2027-01-01, Claude Opus 5.6)

- **Wrote** six tables: `panther2023_nebular.csv`, `ravi2023b_nebular.csv`, `caleb2023_nebular.csv`, `bruni2025_nebular.csv`, `bruni2025_derived.csv` and `rao2027_derived.csv`, with their entries in `all_refs.csv`.
- **Extended** `caleb2026_derived.csv` and `eftekhari2025_derived.csv`, and corrected the SFR limit in the second one.
- **Updated** `build_expected.csv`: 61 new rows. Added the sources to `build_expected.py`, `Rao2027` to `reconcile_lib/common.py`, and three comments to `defs.py`.
- **Built** the seven JSONs outside the Repo with the command of prompt 7.5: all pass the audit. Built all 236 FRBs and 148 hosts too: nothing else changes. 80 offline tests pass.
- **Updated** the 10 rows of `reconcile_ingest_decisions.csv`: eight are `in table`, two are `drop`. Added 11, for values that the sheet does not have or that differ in the Repo.
- **Added** question 12 to `questions_to_ask.md`.
- **Wrote** the commands of prompt 7.5.
- **Changed no JSON** in the Repo. QI71 to QI77 are closed, and no question is open.

### Prompt 7.6 (2027-01-01, Claude Opus 5.6)

- **Searched** the 91 values in the text of the PDFs in the folder, and read Table 5 of Law2024 and a page of Supplementary Table 6 of Sharma2024 on the page images.
- **Compared** by script all 29 sizes of Sharma2024 with the sheet, and the sizes in arcsec with those in kpc at the redshift of each host.
- **Downloaded** eight arXiv versions into a scratch folder, only to find the source of values that are in no PDF of the folder.
- **Added** 84 rows to `reconcile_ingest_decisions.csv`, with the new status values `source found` and `drop recommended`. The other seven of the 91 were there already (Bruni2025).
- **Changed** no data, no code and no JSON.
- **Open:** QI78 to QI83.

### After the answers to QI78 to QI83: the PDFs (2027-01-01, Claude Opus 5.6)

- **Revised** the list of PDFs: three are needed, not six.
- **Searched** the PDFs for Galfit, and compared the lines of Law2024 with `sharma2024_orig.csv`.
- **Changed** no data, no code and no JSON. The answers are not yet in `reconcile_ingest_decisions.csv`.
- **Open:** QI84 and QI85.

### After the answers to QI84 and QI85: the tables (2027-01-01, Claude Opus 5.6)

- **Read** the published Moroianu2026, Bhandari2023 and Cassanelli2024, and Table 3 of Gordon2025 on the page image.
- **Wrote** seven tables (four `_morphology`, three `_nebular`), extended `moroianu2026_derived.csv`, and renamed `cassanelli2023_derived.csv` to `cassanelli2024_derived.csv` with an SFR added. Their entries are in `all_refs.csv`.
- **Renamed** the code `Cassanelli2023` to `Cassanelli2024` in `public_hosts.csv`, `FRBs_base.csv` and `reconcile_lib/common.py`.
- **Changed** `build_hosts.py` (new function `load_lit_morphology`), `defs.py` (`reff_ref`), the docs, and added a test.
- **Updated** `build_expected.py` and `build_expected.csv`: 188 rows for the 27 JSONs, of which six replace older rows.
- **Updated** `reconcile_ingest_decisions.csv` with your answers, and added 23 rows for values that the sheet does not have.
- **Wrote** the commands for `profx` at the end of prompt 7.5.
- **Changed no JSON** in the Repo.
- **QI86** is answered: the sizes of 20240210A and 20240312D stay out. No question is open.

### Prompt 7.7 (2027-01-01, Claude Opus 5.6)

- **Ran** `reconcile_website.py`. It rewrote `reconcile_report.md`, `reconcile_differences.csv`, `reconcile_ingest.csv` and `reconcile_papers.csv`.
- **Fixed** a crash in `reconcile_lib/cmp_host.py`: a host with new lines but no E(B-V) in its JSON stopped the script. It now uses the E(B-V) of the sheet to explain the difference.
- **Matched** the 173 values that only the sheet has, and the 47 new differences, with `reconcile_ingest_decisions.csv` and this doc. All have a reason.
- **Found** that the build does not fill E(B-V) for hosts without photometry.
- **Changed** no data, no build code and no JSON.
- **Open:** QI87 and QI88.

### After the answers to QI87 and QI88 (2027-01-01, Claude Opus 5.6)

- **Changed** `build_hosts.py`: E(B-V) from IRSA for a host without photometry. Extended one test, and two others no longer need the network.
- **Changed** `build_expected.py`: it predicts these values, and no longer expects new survey queries for three hosts that are done. `build_expected.csv` has 36 new rows, and three old ones are gone.
- **Changed** `reconcile_website.py` (status of each row, shorter report), and ran it.
- **Added** two rows to `reconcile_decisions.csv`: the photometric redshifts of 20240119A and 20240229A, which you settled in QP25 and QP26.
- **Tested:** 77 offline tests pass. `test_host_build` fails on the laptop, because it needs the NEDLVS catalogue.
- **Wrote** the commands for `profx` at the end of prompt 7.5.
- **Changed no JSON** in the Repo. No question is open.
