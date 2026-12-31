# Ingest the Missing Data

## Goals

The Italian spreadsheet has values that the FRB Repo lacks, for hosts that are already in the Repo. This doc fills them in:

1. Settle the stellar masses of the DSA hosts.
2. Take the missing values from their papers, one paper at a time, into literature tables (hosts) and `FRBs_base.csv` (RMs).
3. Say what can be done with the values that have no usable source.

These prompts were Part 7 of `prompts_build.md`. They keep their numbers (7.1 to 7.7), because other docs refer to them.

**The main concern is the same as in the rebuild: a build must not change a part of a JSON that it should not touch.** So every step is small, nothing is written into the Repo before it has been compared with what we expect, and Xavier commits after each step.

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
- **RMs of repeaters:** take the latest burst in Ng2024, with a note on the website that the RM varies (QP44). Four of the RMs to ingest come from that paper: 20190110C, 20190208A, 20190303A and 20200223B.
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
- **Papers:** a value is taken only from a paper that Claude has read.

## Prompts

Each prompt ends with "Log your work": answers and questions go in the matching `Q&A` section, and a short entry in `Logs`. Questions are numbered `QI1`, `QI2`, and so on.

7.1. **Stellar masses of the DSA hosts.** `sharma2024_derived.csv` has `Mstar` for all 30 hosts (prompt 8b of `prompts_differences.md`), and 27 agree with the sheet. Read Sharma2024 and Law2024 for the other three (20220207C, 20220319D, 20221012A), and say which value is right. Explain how the stellar mass, the total formed mass and their errors in the paper relate to `sharma2024_orig.csv` and `sharma2024_derived.csv`. Also say what to do with the notebook `Massage_Sharma2024.ipynb`, which would bring back the older fits of 20221027A and 20221029A. Change no data.
Use Opus. Log your work.

7.2. **Plan.** For the 256 values to ingest from papers: group them by paper and quantity, say which PDFs are needed, and propose the literature tables to create or extend, their place in `all_refs.csv`, and the changes to `FRBs_base.csv` for the RMs. For each table say which existing value it would replace in a JSON, if any. Flag the cases that need care: the RM sign in Verdi2026, upper and lower limits on the nebular SFR, values without an error, and the possible copy between 20230526A and 20231226A. Propose the order of the papers, the safest first. Change no data.
Use Opus. Log your work.

7.3. **One paper: check.** I have approved the plan and downloaded the PDF of [paper]. Check the sheet values of [paper] against the PDF, value by value. List the ones that agree, the ones that differ, and the ones that are not in the paper. Change no data.
Use Opus. Log your work.

7.4. **One paper: table and trial.** I have answered your questions on [paper]. Write its literature table and its entry in `all_refs.csv`, and add the new keys to `build_expected.csv`. Build the affected hosts into a staging folder on the laptop, as in prompt 3.4 of `prompts_build.md`, and run the audit: only the new keys of these hosts may change. Add a test if the table has a new kind of value. Write the commands for `profx` in prompt 7.5.
Use Opus. Log your work.

7.5. **Xavier builds the hosts of the paper.** (The commands are written by prompt 7.4.) Audit, promote, commit and push.

Repeat 7.3 to 7.5 for each paper. RMs go to `FRBs_base.csv` with their `RM_ref`, and only those FRB JSONs are rebuilt, as in Part 2 of `prompts_build.md`.

7.6. **Values with no usable source (91).** For the sizes (`Reff`, `Reff_kpc`), the line fluxes with no reference, and the three SFRs marked `?`, say what can be traced to a paper and what should be dropped.
Use Opus. Log your work.

7.7. **Close.** Run `reconcile_website.py` and report what is still only in the sheet, and why. Then I go to the Wrap-up prompt of `prompts_differences.md`.
Use Opus. Log your work.

## Q&A

### Stellar masses of the DSA hosts (7.1)

### Plan (7.2)

### One paper at a time (7.3 to 7.5)

### Values with no usable source, and close (7.6, 7.7)

## Logs

### Creation of this doc (2026-12-30, Claude Opus 5.6)

- **Moved** the seven prompts of Part 7 of `prompts_build.md` here, with their numbers. Only two references to other prompts now name that doc.
- **Wrote** the Context from that doc, `prompts_differences.md` and `reconcile_ingest.csv`.
- **None of the prompts is executed yet.** No question is open.
