# Build the JSONs

## Goals

The checks of the differences between the FRB Repo and the Italian spreadsheet are done (see `prompts_differences.md`). The approved changes are in the Repo tables, but most of the FRB and host JSONs are still the old ones. This doc covers the last stage:

1. Put the reference of each position, redshift, P(O|x), DM and RM into the JSONs (new code in the builds).
2. Rebuild all FRB JSONs and all host JSONs, so that they match the tables.
3. Fill in data that the sheet has and the Repo lacks, for the hosts that are already in the Repo. **This is now in `prompts_ingest.md`.**

It replaces prompt 9 of `Even more Priority 2` and the four `Missing data` prompts of `prompts_differences.md`.

**The main concern is that a build overwrites a part of a JSON that it should not touch.** So every step is small, nothing is written into the Repo before it has been compared with what we expect, and Xavier commits after each step.

## Context

### State on 2026-12-31

| Item | State |
|---|---|
| `frb/data/FRBs/FRBs_base.csv` | 236 FRBs. Has the approved positions, ellipses, DMs and RMs, and the columns `Coord_ref`, `DM_ref` and `RM_ref` |
| `frb/data/Galaxies/public_hosts.csv` | 148 hosts. Has the approved positions, redshifts and P(O\|x), and the columns `Coord_ref`, `P_Ox_ref`, `z_err`, `z_type` and `z_ref` |
| Literature tables | Have the changes of prompts 4c and 8b (two host positions, `eftekhari2023_nebular.csv`, `sharma2024_derived.csv`) |
| FRB JSONs (236) | **Done** (Part 2, commit `41e340c4`): all agree with the table and have the reference keys |
| Host JSONs (148) | **Done** (Parts 4 and 5, last commit `c306e77a`): all agree with the tables and have the reference keys |
| Build code | FRBs: writes the reference columns (prompt 2.1). Hosts: writes the reference columns (prompts 3.1 to 3.3) |
| `website/reconcile_decisions.csv` | 146 rows, all with a verdict and signed |
| **The rebuild** | **Closed** by prompt 6.1. The missing data is in `prompts_ingest.md`, which has started |

**Known differences between the tables and the JSONs** (from `prompts/check_repo_csvs.py`):

- **FRB positions and redshifts:** none since the FRB build (Part 2).
- **Host positions:** none since Part 5.
- **Still to do in a table:** nothing. P(O|x) of 20250613A in `FRBs_base.csv` is 0.999 since prompt 1.2.
- **Not listed by that script:** P(O|x), redshifts, references, line fluxes, SFRs and stellar masses. Prompt 6.1 checked them: no difference.

### What can go wrong in a build

| Risk | What happens | Guard |
|---|---|---|
| A survey does not respond | The host loses photometry bands | `keep_photom`: no survey is queried, the survey values of the JSON are kept |
| A host moved by more than 0.5″ | `keep_photom` stops; the stored magnitudes belong to the old position | These hosts are built one at a time, at the end (Part 5) |
| A folder in `$FRB_GDB` has the old reference name | The build does not find the pPXF, CIGALE or Galfit file, and the host loses `neb_lines`, `derived` or `morphology` | Check the folder names first (Priority 1, prompt 7 of `prompts_differences.md`); the audit flags every lost key |
| A literature table is matched by position, within 1″ | A host that moved loses its values, with no warning | The audit flags every lost key |
| Two literature tables give the same quantity | The last one in `all_refs.csv` wins | New tables go in a chosen place, and the audit shows the value that won |
| A build stops halfway | Some JSONs are new, some old | Builds write to a staging folder, not into the Repo |
| The build writes `NaN` | The file is not valid JSON | The audit checks this |
| A host with no photometry gets a survey query | It gains photometry and E(B-V) that nobody checked | These 35 hosts are built without queries (QP8, QP54) |
| Laptop and `profx` both change files | A pull overwrites work, or a commit has mixed changes | One machine at a time; commit and push before changing machine |

### The guards

Every build in this doc follows the same five rules.

1. **Staging.** A build writes its JSONs to a folder outside the Repo (`$FRB_STAGE`), with the `out_path` argument of the builds. The Repo is not touched.
2. **Expected changes.** Before a build, a file lists what should change: for each FRB or host, the key, the old value and the new value. It is made from the tables and the decisions, not from the build.
3. **Audit.** A script compares each staged JSON with the committed one, key by key, and sorts every difference into `expected`, `unexpected`, or `expected but missing`. It writes a report.
4. **Promote.** Only JSONs with no `unexpected` and no `expected but missing` entry are copied into the Repo. A JSON that fails stays as it was, and is looked at by hand.
5. **Small batches, one commit each.** A pilot of a few hosts comes first. Xavier commits each batch after reading its report, so `git` can undo any batch on its own.

**Stop rule:** if an audit shows anything unexpected, the work stops. Claude explains it in the Q&A, and nothing is promoted until Xavier answers.

### Machines and rules

- **Laptop:** the Repo is at `~/Astronomy/FRB/FRB` (branch `web_page_reconcile`). Plain `python3` runs the scripts. Claude works here. It can build FRB JSONs, and host JSONs without pPXF, CIGALE and Galfit products, into a staging folder.
- **`profx`:** has `$FRB_GDB` (`/mnt/tank/Astronomy/Galaxy_DB/`). Only Xavier works there. The real host builds run there.
- **Git:** Xavier runs all git write commands. Claude may run read-only git and `gh` commands, and opens the PR only when asked.
- **JSONs in the Repo:** Claude does not write them, on either machine. It writes to staging, and Xavier runs the promote step.
- **Tables:** Claude edits `FRBs_base.csv`, `public_hosts.csv` and the literature tables only in a prompt that says so.
- **Reports from `profx`:** the audit reports go to `website/build_reports/` and are committed, so that Claude can read them on the laptop.
- **`reconcile_website.py`** rewrites `reconcile_report.md` and three CSVs. It never writes `reconcile_decisions.csv`.
- **Papers:** PDFs are in `~/Astronomy/FRB/website/papers/`. A value is taken only from a paper that Claude has read.

### Order of the work

| Part | What | Where | JSONs written to the Repo |
|---|---|---|---|
| 1 | Baseline, expected changes, audit tool | Laptop | None |
| 2 | FRB JSONs: code, trial, build | Laptop | 236 FRB JSONs |
| 3 | Host JSONs: code and trial | Laptop | None |
| 4 | Host JSONs: pilot and batches | `profx` | About 141 host JSONs |
| 5 | Host JSONs: the hosts that moved | `profx` | 7 host JSONs |
| 6 | Close the rebuild | Laptop | None |
| 7 | Missing data: plan, then one paper at a time (now in `prompts_ingest.md`) | Both | Only the hosts of each paper |

The rebuild (Parts 2 to 6) comes before the missing data (Part 7). The changes of the rebuild are known and already decided, so they are easier to check alone. Each paper of Part 7 then changes a few keys of a few hosts, on top of a clean state. Xavier agreed to this order (QP53), knowing that hosts with new literature values are built twice.

## Prompts

Each prompt ends with "Log your work": answers and questions go in the matching `Q&A` section, and a short entry in `Logs`. Questions are numbered `QB1`, `QB2`, and so on.

### Part 1: Preparation

1.1. **Baseline.** Read the Goals and Context above. Then:
(i) check that the working tree is clean and say which commit is the baseline;
(ii) run the offline tests, `prompts/check_repo_csvs.py` and `reconcile_website.py`, and record the results as the starting point;
(iii) check every approved row of `website/reconcile_decisions.csv` against the tables, and list any that is not applied yet;
(iv) list what in the committed JSONs the build cannot reproduce from the tables (values typed by hand, `NaN`, empty magnitudes).
Change no data and no code.
Use Opus. Log your work.

1.2. **Last table edits.** Apply what prompt 1.1 found to be missing in the tables, starting with P(O|x) of 20250613A in `FRBs_base.csv` (0.954 to 0.999). Show me the `git diff` of each table, and confirm that no other cell changed.
Use Opus. Log your work.

1.3. **Expected changes.** Write `website/build_expected.py`. It reads the tables and the committed JSONs, and writes `website/build_expected.csv`: one row per JSON key that should change in the rebuild, with the old and the new value and the prompt or decision behind it. Include the keys that the new code will add (`coord_ref`, `DM_ref`, `RM_ref`, `P_Ox_ref`, `z_ref`, `z_type`), the reference codes that were renamed, and the changes of prompt 8b. Give me a summary by quantity, and the hosts with the most changes.
Use Opus. Log your work.

1.4. **Audit tool.** Write `website/build_audit.py`. It compares the JSONs of a staging folder with the committed ones, key by key, uses `build_expected.csv` to sort each difference (`expected`, `unexpected`, `expected but missing`), checks that each file is valid JSON without `NaN`, and writes a report. With `--promote` it copies into the Repo only the JSONs that passed, and lists the others. Test it on the ten JSONs that were rebuilt for Priority 1, and on a staged file that you damage on purpose. Do not promote anything.
Use Opus. Log your work.

### Part 2: FRB JSONs

2.1. **Code.** Change `build_frbs.py` so that it writes `Coord_ref`, `DM_ref` and `RM_ref` of `FRBs_base.csv` to the FRB JSON, and stops if an FRB has a position, a DM or an RM without its reference. `frb.py` must read and write these keys. Add tests. Write no JSON in the Repo.
Use Opus. Log your work.

2.2. **Trial.** Build all 236 FRB JSONs into a staging folder on the laptop, and run the audit. Report the counts, and explain each difference that is not `expected`. Say whether anything in the FRB build needs the network or `$FRB_GDB`.
Use Opus. Log your work.

2.3. **Build.** I have read the trial report and answered your questions. Write the commands that I run to build the FRB JSONs into staging, audit them and promote them, and what I should see. Put them in prompt 2.4.
Use Opus. Log your work.

2.4. **Xavier runs the FRB build.** (The commands are written by prompt 2.3.) On the laptop, in one terminal. Commit any open changes first.

```bash
# (a) Setup. git status must show nothing
cd ~/Astronomy/FRB/FRB
conda activate astro
git status --short
export FRB_STAGE=~/Astronomy/FRB/staging/frbs
export FRB_GDB=${FRB_GDB:-none}      # not used, but frb_build stops if it is not set

# (b) Build into the staging folder: about 1.5 minutes. Then count the files
frb_build FRBs --frb all --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing
python3 website/build_audit.py $FRB_STAGE --names all
```

Expected: `All done!`, then `236`, then `236 JSONs: 236 passed`. **If the audit shows anything else, stop here** and tell Claude.

```bash
# (d) Promote: audit again, and copy into the Repo
python3 website/build_audit.py $FRB_STAGE --names all --promote

# (e) Look
git status --short | grep -v 'frb/data/FRBs/FRB.*json'
git diff --stat -- frb/data | tail -1
git diff -- frb/data/FRBs/FRB20201124A.json
```

Expected:
- (d) `236 JSONs: 236 passed` and `Promoted: 236`.
- (e) Only `?? website/build_reports/`; then `236 files changed, 930 insertions(+), 380 deletions(-)`; then the new DM (412.0), RM (−602.01), their errors, and the three references of 20201124A.

```bash
# (f) Commit and push
git add frb/data/FRBs website/build_reports
git commit -m "Rebuild the 236 FRB JSONs: approved values, coord_ref, DM_ref, RM_ref"
git push
```

To undo (d) before the commit: `git restore frb/data/FRBs`.

2.5. **Check.** I have built and committed the FRB JSONs. Run `prompts/check_repo_csvs.py`, the offline tests and `reconcile_website.py`, and confirm that the FRB side is done. List anything that is left.
Use Opus. Log your work.

### Part 3: Host JSONs, code and trial

One reference at a time. Each prompt changes code and tests only, and writes no JSON in the Repo.

3.1. **P(O|x).** `build_hosts.py` copies the column `P_Ox_ref` of `public_hosts.csv` into `path`, as `"path": {"P_Ox": 0.761, "P_Ox_ref": "Marnoch2026"}`, and stops if a host has a `P_Ox` and no `P_Ox_ref` (QP16). In `valid_path` (`frb/galaxies/defs.py`), replace the unused `PATH_Ref` by `P_Ox_ref`. Add a test.
Use Opus. Log your work.

3.2. **Redshift.** `build_hosts.py` writes `z_ref` and `z_type` of `public_hosts.csv` into `redshift`, and stops if a host has a `z` and no `z_ref` (QP21, QP22). It calls `set_z` with `'phot'` when `z_type` is `phot`, and with `z_err` where there is one; now it always uses `'spec'`. `eff` (M81) is treated like `spec`, so that the physical offset is still computed. Add the new keys to `valid_z`. `set_z` gives no physical offset for a photometric redshift, and that is what we want (QB3): 20190614D, 20240119A and 20240229A lose theirs. A missing value is left out instead of written as `NaN` (QB1): the redshift and physical offset of the eight hosts without a redshift, and the empty errors of five other hosts (listed in the answers to prompt 1.1). First check that the code that reads the JSONs accepts a host without a redshift. Add a test.
Use Opus. Log your work.

3.3. **Position.** `build_hosts.py` writes `Coord_ref` of `public_hosts.csv` to the host JSON as `coord_ref`, next to `ra` and `dec`, and stops if a host has none (QP31). `frbgalaxy.py` must read and write this key. Add a test.
Use Opus. Log your work.

3.4. **Trial on the laptop.** Build all 148 hosts into a staging folder with `keep_photom`, without pPXF, CIGALE and Galfit, and with every query blocked. Run the audit, ignoring the sections that need `$FRB_GDB`. Report:
(i) whether any survey magnitude changed;
(ii) every difference that is not `expected`;
(iii) the hosts that cannot be built this way, and why.
Then update `build_expected.csv` if the trial showed a change that is correct but was not listed, and say which.
Use Opus. Log your work.

3.5. **Batches.** Write `website/build_batches.csv`: each host, its batch, and the options of its build. Propose:
(i) a pilot of about six hosts that covers every kind (pPXF, CIGALE and Galfit products; literature values only; no photometry; 20180301A; a host with a photometric redshift);
(ii) batches of at most 40 hosts, the simplest first (hosts with nothing in `$FRB_GDB`), the hosts with pPXF, CIGALE and Galfit products last;
(iii) a last group with the seven hosts that moved, which are not in any batch.
List the folders of `$FRB_GDB` that each batch needs, with the names that the build will look for.
Use Opus. Log your work.

### Part 4: Host JSONs, pilot and batches on `profx`

4.1. **Commands for the pilot.** Write the commands for `profx` and put them in prompt 4.2: setup and `git pull`, the check of the folder names, the tests (`test_build.py`, with `test_host_build`), the build of the pilot hosts into staging with `keep_photom`, the audit, and the report in `website/build_reports/`. Do not include the promote step. Say what I should see.
Use Opus. Log your work.

4.2. **Xavier runs the pilot.** (The commands are written by prompt 4.1.) On `profx`, in one terminal. The pilot has six hosts. 20180916B has its own build command, because it keeps the morphology of its old JSON (QB6).

```bash
# (a) Setup. Commit and push the edits of prompt 4.1 and QB6 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/pilot
ls $FRB_STAGE

# (b) Give the CIGALE file of 20190614D the name that the build looks for. Then check all files
cp -n $FRB_GDB/Realfast/Law2020/G190614_A_CIGALE.fits $FRB_GDB/Realfast/Law2020/HG20190614D_CIGALE.fits
python website/check_gdb.py pilot
```

Expected:
- (a) `Already up to date.`, nothing from `git status`, then `/mnt/tank/Astronomy/Galaxy_DB/`. `ls` says that the folder does not exist; if it does, empty it first.
- (b) `6 of 6 hosts have all their files`, and no `MISSING` line. **If a file is missing, stop here.**

```bash
# (c) Tests. The first line needs no network; the second queries the surveys and is slow
python -m pytest -q frb/tests/test_build.py --deselect frb/tests/test_build.py::test_host_build
python -m pytest -q frb/tests/test_build.py::test_host_build

# (d) Build into the staging folder: two commands, a few seconds each, no survey query
frb_build Hosts --frb 20180301A,20180924B,20190614D,20230814F,20240119A --options keep_photom --out_path $FRB_STAGE
frb_build Hosts --frb 20180916B --options keep_photom,keep_morphology --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (e) Audit. Copies nothing. Do not use --no-gdb or --promote
python website/build_audit.py $FRB_STAGE --names 20180301A,20180916B,20180924B,20190614D,20230814F,20240119A
git status --short
```

Expected:
- (c) `18 passed, 1 deselected`; then `1 passed`, after about 2 minutes. If only the second fails, with a timeout or an error of a survey, go on: the pilot queries no survey. Tell Claude about it.
- (d) `All done!` twice, then `6`. The lines `Assumed filter ... Skipping extinction` are harmless. If an IPython prompt opens, a Galfit file is missing: type `exit`, and stop.
- (e) `6 JSONs: 6 passed`, and only `?? website/build_reports/pilot.md`. The report has 102 expected changes, and 0 unexpected and missing.

```bash
# (f) Commit and push the report only, also if a JSON failed
git add website/build_reports/pilot.md
git commit -m "Audit report of the host pilot"
git push
```

Keep the staging folder: prompt 4.3 promotes from it.

4.3. **Pilot report.** Read the report of the pilot. Explain every `unexpected` and `expected but missing` entry, and fix what needs fixing. If a fix changes code, I run the pilot again. If the pilot is clean, write the promote commands for it and the commands for the first batch, in prompt 4.4.
Use Opus. Log your work.

4.4. **Xavier runs a batch.** (The commands are written by prompt 4.3 or 4.5.) Promote, look at `git status` and `git diff --stat`, commit the JSONs and the report, and push.

**Now: promote the pilot, then build and promote batch 1** (35 hosts). On `profx`, in one terminal. The two get one commit each.

```bash
# (a) Setup. Commit and push the edits of prompt 4.3 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Promote the pilot: audit again, and copy into the Repo
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/pilot
python website/build_audit.py $FRB_STAGE --names 20180301A,20180916B,20180924B,20190614D,20230814F,20240119A --promote
git status --short
git diff --stat -- frb/data | tail -1
```

Expected:
- (a) Nothing from `git status`.
- (b) `6 JSONs: 6 passed` and `Promoted: 6`; the six host JSONs and `website/build_reports/pilot.md` as modified; `6 files changed, 78 insertions(+), 85 deletions(-)`. **If anything else appears, stop here,** and undo with `git restore frb/data/Galaxies`.

```bash
# (c) Commit and push the pilot
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of the pilot (6)"
git push

# (d) Build batch 1 into its own staging folder (which must not exist yet): about 15 seconds, no survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/batch1
export HOSTS=20220717A,20220831A,20230203A,20230222A,20230311A,20230521B,20230703A,20230718A,20230730A,20230814B,20231005A,20231007B,20231017A,20231020A,20231025B,20231025C,20231202A,20231206A,20231220A,20240123A,20240203C,20240213A,20240215A,20240229A,20240318A,20240525A,20240615B,20241027B,20250206A,20250227A,20250316A,20250410E,20250507A,20250515A,20250704A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (e) Audit. Copies nothing
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (d) `ls` says that the folder does not exist; then `All done!` and `35`.
- (e) `35 JSONs: 35 passed`. The report `website/build_reports/batch1.md` has 220 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and run prompt 4.5.

```bash
# (f) Promote batch 1, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (g) Commit and push
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of batch 1 (35)"
git push
```

Expected (f): `Promoted: 35`; only `?? website/build_reports/batch1.md`; then `35 files changed, 350 insertions(+), 154 deletions(-)`.

Do not run an audit again after its commit: the report would then list every change as missing. Next is prompt 4.5, for batch 1.

4.5. **Batch report.** I have run batch 1. Read its report and check on the laptop that the committed JSONs match `build_expected.csv`. List the hosts that were not promoted and why. Then write the commands for the next batch in prompt 4.6, or say that the batches are done.
Use Opus. Log your work.

4.6. **Batch 2.** (The commands are written by prompt 4.5.) 33 hosts, with literature values. On `profx`, in one terminal.

```bash
# (a) Setup. Commit and push the edits of prompt 4.5 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet): about 15 seconds, no survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/batch2
export HOSTS=20180814A,20181030A,20181220A,20181223C,20190110C,20190208A,20190303A,20190417A,20190418A,20190425A,20191106C,20200223B,20210603A,20210912A,20220222C,20220224C,20220529A,20220912A,20230125D,20230222B,20230503E,20230613A,20230907D,20230926A,20231011A,20231020B,20231123A,20231201A,20231223C,20231230A,20240114A,20240209A,20240304B
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!` and `33`.
- (c) `33 JSONs: 33 passed`. The report `website/build_reports/batch2.md` has 270 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and run prompt 4.7.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of batch 2 (33)"
git push
```

Expected (d): `Promoted: 33`; only `?? website/build_reports/batch2.md`; then `33 files changed, 316 insertions(+), 221 deletions(-)`. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

4.7. **Batch report.** I have run batch 2. Read its report and check that the committed JSONs match `build_expected.csv`. List the hosts that were not promoted and why. Then write the commands for batch 3 in prompt 4.8.
Use Opus. Log your work.

4.8. **Batch 3.** (The commands are written by prompt 4.7.) 30 hosts, with the values of Sharma2024. On `profx`, in one terminal.

```bash
# (a) Setup. Commit and push the edits of prompt 4.7 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet): about 15 seconds, no survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/batch3
export HOSTS=20220204A,20220207C,20220208A,20220307B,20220310F,20220319D,20220330D,20220418A,20220506D,20220509G,20220726A,20220825A,20220914A,20220920A,20221012A,20221027A,20221029A,20221101B,20221113A,20221116A,20221219A,20230124A,20230216A,20230307A,20230501A,20230626A,20230628A,20230712A,20231120A,20231123B
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!` and `30`.
- (c) `30 JSONs: 30 passed`. The report `website/build_reports/batch3.md` has 355 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and run prompt 4.9.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of batch 3 (30)"
git push
```

Expected (d): `Promoted: 30`; only `?? website/build_reports/batch3.md`; then `30 files changed, 459 insertions(+), 137 deletions(-)`. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

4.9. **Batch report.** I have run batch 3. Read its report and check that the committed JSONs match `build_expected.csv`. List the hosts that were not promoted and why. Then write the commands for batch 4 in prompt 4.10.
Use Opus. Log your work.

4.10. **Batch 4.** (The commands are written by prompt 4.9.) 19 hosts, of CRAFT and Gordon2023, without files in `$FRB_GDB`. On `profx`, in one terminal.

```bash
# (a) Setup. Commit and push the edits of prompt 4.9 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short

# (b) Build into its own staging folder (which must not exist yet): about 10 seconds, no survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/batch4
export HOSTS=20190520B,20210117A,20210320C,20210410D,20220105A,20220501C,20220725A,20220918A,20221106A,20230526A,20230708A,20230902A,20231226A,20231230D,20240117B,20240201A,20240210A,20240304A,20240310A
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing
python website/build_audit.py $FRB_STAGE --names $HOSTS
```

Expected:
- (a) Nothing from `git status`.
- (b) `ls` says that the folder does not exist; then `All done!` and `19`.
- (c) `19 JSONs: 19 passed`. The report `website/build_reports/batch4.md` has 150 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and run prompt 4.11.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of batch 4 (19)"
git push
```

Expected (d): `Promoted: 19`; only `?? website/build_reports/batch4.md`; then `19 files changed, 214 insertions(+), 81 deletions(-)`. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

4.11. **Batch report.** I have run batch 4. Read its report and check that the committed JSONs match `build_expected.csv`. List the hosts that were not promoted and why. Then write the commands for batch 5, the last one, in prompt 4.12.
Use Opus. Log your work.

4.12. **Batch 5, the last one.** (The commands are written by prompt 4.11.) 18 hosts, with pPXF, CIGALE or Galfit files in `$FRB_GDB`. On `profx`, in one terminal. There are two build commands: 20190608B and 20200120E keep the morphology of their old JSONs (QB6).

```bash
# (a) Setup. Commit and push the edits of prompt 4.11 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB
python website/check_gdb.py 5

# (b) Build into its own staging folder (which must not exist yet): about 20 seconds, no survey query
export FRB_STAGE=/mnt/tank/Astronomy/FRBs/staging/batch5
export HOSTS=20121102A,20181112A,20190102C,20190523A,20190611B,20190711A,20190714A,20191001A,20191228A,20200430A,20200906A,20201123A,20201124A,20210807D,20211127I,20211212A
export HOSTS_KEEP=20190608B,20200120E
ls $FRB_STAGE
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $FRB_STAGE
frb_build Hosts --frb $HOSTS_KEEP --options keep_photom,keep_morphology --out_path $FRB_STAGE
ls $FRB_STAGE | wc -l

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $FRB_STAGE --names $HOSTS,$HOSTS_KEEP
```

Expected:
- (a) Nothing from `git status`; `/mnt/tank/Astronomy/Galaxy_DB/`; then `18 of 18 hosts have all their files`, and no `MISSING` line. **If a file is missing, stop here.**
- (b) `ls` says that the folder does not exist; then `All done!` twice, and `18`. If an IPython prompt opens, a Galfit file is missing: type `exit`, and stop.
- (c) `18 JSONs: 18 passed`. The report `website/build_reports/batch5.md` has 172 expected changes, and 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the report only, and run prompt 4.13.

```bash
# (d) Promote, and look
python website/build_audit.py $FRB_STAGE --names $HOSTS,$HOSTS_KEEP --promote
git status --short | grep -v 'frb/data/Galaxies/.*_host.json'
git diff --stat -- frb/data | tail -1

# (e) Commit and push
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of batch 5 (18)"
git push
```

Expected (d): `Promoted: 18`; only `?? website/build_reports/batch5.md`; then `18 files changed, 223 insertions(+), 111 deletions(-)`. To undo (d) before the commit: `git restore frb/data/Galaxies`.

Do not run the audit again after the commit.

4.13. **Batch report.** I have run batch 5. Read its report and check that the committed JSONs match `build_expected.csv`. List the hosts that were not promoted and why, and say whether the batches are done.
Use Opus. Log your work.

### Part 5: The hosts that moved

`keep_photom` stops for these seven hosts. 20211203C and 20231229A have survey photometry in their JSONs, which was matched to the old position; 20220610A has literature photometry only (prompt 5.1). 20171020A, 20221022A, 20240312D and 20250613A have none, and are built without any survey query, so that they stay without photometry (QP54).

5.1. **Plan.** The four hosts with no photometry are built without any survey query (QP54); say which option of the build does this, and check on the laptop that it leaves `photom` empty and makes no query. The three with photometry get a new survey query. For these three, list the survey bands in the JSON now, and what a new query should return at the new position. For 20231229A, say what to expect given that its Pan-STARRS magnitudes are of the wrong detection. Write the commands in prompt 5.2, one host at a time, each into staging and with its own audit report.
Use Opus. Log your work.

5.2. **Xavier builds the moved hosts.** (The commands are written by prompt 5.1.) Commit and push the reports only. On `profx`, in one terminal. 20231229A is built without photometry (QB7).

```bash
# (a) Setup. Commit and push the edits of prompt 5.1 and QB7 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
export STAGING=/mnt/tank/Astronomy/FRBs/staging
ls -d $STAGING/moved_*

# (b) The four hosts without photometry: no survey query, a few seconds each
for h in 20171020A 20221022A 20240312D 20250613A; do
  frb_build Hosts --frb $h --options skip_surveys --out_path $STAGING/moved_$h > $STAGING/moved_$h.log 2>&1
  python website/build_audit.py $STAGING/moved_$h --names $h
done
```

Expected:
- (a) Nothing from `git status`. `ls` says that there is no such folder; if there is one, remove it first.
- (b) `1 JSONs: 1 passed`, four times.

```bash
# (c) 20211203C and 20220610A: survey queries, about 5 minutes each
for h in 20211203C 20220610A; do
  frb_build Hosts --frb $h --out_path $STAGING/moved_$h > $STAGING/moved_$h.log 2>&1
  python website/build_audit.py $STAGING/moved_$h --names $h
  grep "Couldn't reach\|Unreadable" $STAGING/moved_$h.log | grep -v "warnings.warn("
done
```

Expected:
- 20211203C: `1 JSONs: 1 REVIEW`, with 4 review entries, all `GALEX_NUV`. The last command gives one line, for Pan-STARRS.
- 20220610A: `1 JSONs: 1 passed`. The last command gives a line for Pan-STARRS, and maybe one for SDSS.
- Both hosts are too far south for Pan-STARRS and SDSS, so these lines do no harm. **If another survey is named, or 20211203C has more than 4 review entries, a survey did not answer.** Remove the folder of this host, and build it again later.
- If the build stops with an error (a time-out), do the same.

```bash
# (d) 20231229A: no survey query, a few seconds
h=20231229A
frb_build Hosts --frb $h --options skip_surveys --out_path $STAGING/moved_$h > $STAGING/moved_$h.log 2>&1
python website/build_audit.py $STAGING/moved_$h --names $h
```

Expected: `1 JSONs: 1 REVIEW`, with 17 review entries: the old Pan-STARRS magnitudes and the E(B-V), which all go away.

```bash
# (e) Commit and push the reports only. Do not promote
git status --short
git add website/build_reports
git commit -m "Audit reports of the seven hosts that moved"
git push
```

Expected (e): seven new files, `website/build_reports/moved_*.md`, and nothing else. Keep the staging folders: prompt 5.3 promotes from them.

5.3. **Review.** Read the seven reports. For each host compare the old and the new photometry band by band, and the values that depend on it. Recommend which hosts to promote, and write the promote commands. A host with a lost band is built again, not promoted.
Use Opus. Log your work.

5.4. **Xavier promotes the moved hosts.** (The commands are written by prompt 5.3.) On `profx`, in one terminal, about one minute.

```bash
# (a) Setup. Commit and push the edits of prompt 5.3 first; then git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
export STAGING=/mnt/tank/Astronomy/FRBs/staging

# (b) Promote the four hosts that passed (20240312D is already in the Repo)
for h in 20171020A 20220610A 20221022A 20250613A; do
  python website/build_audit.py $STAGING/moved_$h --names $h --promote
done

# (c) Promote the two hosts whose photometry was reviewed in prompt 5.3
for h in 20211203C 20231229A; do
  python website/build_audit.py $STAGING/moved_$h --names $h --reviewed $h --promote
done

# (d) Look
git status --short
git diff --shortstat -- frb/data
```

Expected:
- (a) Nothing from `git status`.
- (b) and (c) `1 JSONs: 1 passed` and `Promoted: 1`, six times. 20211203C also shows `4 review`, and 20231229A `17 review`.
- (d) 12 files: six `FRB*_host.json` and six `website/build_reports/moved_*.md`. Then `6 files changed`.

```bash
# (e) Commit and push
git add frb/data/Galaxies website/build_reports
git commit -m "Rebuild the host JSONs of the hosts that moved (6)"
git push
```

Do not run the audit again after the commit. Then run prompt 6.1.

### Part 6: Close the rebuild

6.1. **Final check.** All JSONs are rebuilt and committed. Then:
(i) run all offline tests, `prompts/check_repo_csvs.py` and `reconcile_website.py`;
(ii) check every committed JSON against the tables: positions, redshifts, P(O|x), DM, RM and all references;
(iii) report the differences with the sheet that are still open, and the JSON keys that changed without being in `build_expected.csv`;
(iv) update the State table in the Context of this doc.
Use Opus. Log your work.

### Part 7: Missing data

**Moved.** Prompts 7.1 to 7.7 are now in `website/prompts_ingest.md`, with the same numbers and their own Context, Q&A and Logs. Do not execute them from here.

## Q&A

### Part 1: Preparation

#### Answers to prompt 1.1 (2026-12-30, Claude Opus 5.6)

**The baseline is commit `27ae2638`** ("ready to ingest"), which is also on GitHub. All data and code are as in that commit. Only two docs have uncommitted edits: this one and `prompts_differences.md`. Please commit them before prompt 1.2.

**One approved change is missing in the tables:** P(O|x) of 20250613A in `FRBs_base.csv` (prompt 1.2). There is one question, QB1.

**(ii) Starting point**

| Check | Result |
|---|---|
| Offline tests | 56 pass: `test_frb`, `test_offset`, `test_galaxies`, `test_frbhosts`, `test_build` (without `test_host_build`), `test_surveys_offline`, `test_photom` |
| `check_repo_csvs.py`, FRB JSONs | 5 old positions and 4 old redshifts, as in the Context |
| `check_repo_csvs.py`, host JSONs | 7 old positions, as in the Context |
| `check_repo_csvs.py`, tables | P(O\|x) of 20250613A; the redshift of 20190614D (photometric) is in `public_hosts.csv` but not in `FRBs_base.csv` |
| `check_repo_csvs.py`, not errors | 20200120E is 1175″ from its host (M81); one row each of `prochaska2019_photom.ascii` and `law2020_photom.ascii` has no host |
| `reconcile_website.py` | 228 differences, 443 one-sided values, 67 papers; its four output files did not change |
| References in the tables | Every position, redshift, P(O\|x), DM and RM has one |

**(iii) Decisions against the tables.** All 146 rows are approved and signed. 145 are fully applied, including the `keep repo` rows, whose values are unchanged. The other one is `20250613A:P_host`: `public_hosts.csv` has 0.999, `FRBs_base.csv` still 0.954.

**(iv) What the build cannot reproduce.** I built all 236 FRB JSONs and 146 of the 148 host JSONs in a temporary folder, with today's code, `keep_photom` and no network. Then I compared them with the committed ones.

*FRB JSONs: everything comes from the tables.* 132 are identical and 104 change. The changes are the approved ones and the renamed or added references. No FRB build needed the network or `$FRB_GDB`.

*Host JSONs:*

| What | Hosts | After a rebuild |
|---|---|---|
| Survey magnitudes and E(B-V) | 113 | In no table. `keep_photom` copies them from the old JSON |
| pPXF, CIGALE and Galfit results | 22 | Need `$FRB_GDB`. Not tested here |
| P(O\|x) of 20171020A, 0 in the JSON | 1 | 0.9845, from the table |
| `NaN` in the redshift and the physical offset | 8 | **Still `NaN`** (these hosts have no redshift) |
| `NaN` in errors of derived quantities | 5 | **Still `NaN`** |
| Empty magnitudes (`null`) of PastorMarazuela2025 | 6 | Gone, as they should be |
| 20190614D: `z_phot` and its error | 1 | **Written as `z_spec`, without the error**, until prompt 3.2 is done |

- **`NaN`, no redshift:** 20190208A, 20210912A, 20230503E, 20230814F, 20231007B, 20231020A, 20231025C, 20231202A.
- **`NaN`, errors:** 20180924B, 20190102C, 20190711A, 20190714A, 20191001A (`SSFR_err`, `UV_SB_err`; 20190102C also `UV_global_err`).
- **Empty magnitudes:** 20220222C, 20230125D, 20230503E, 20230613A, 20230814F, 20231020B.
- **Values typed by hand:** the 0 of 20171020A is the only one I found. I cannot rule out others among the survey magnitudes and the `$FRB_GDB` results.
- **Nebular A_V and SFR:** recomputed from the line fluxes in the JSONs, they agree with the stored values. So the change to A_V ≥ 0 affects no further host.

**For the next prompts**

- **Prompt 1.3:** 134 hosts gain `P_Ox`; ten have none in the table. Literature SDSS magnitudes of five hosts shift by up to 0.06 mag (QP7): 20190608B, 20211212A, 20220319D, 20230216A, 20230307A.
- **Prompt 1.4:** the audit needs a small tolerance. Many offsets and DM_ISM values differ in the last digits only.
- **Prompt 3.4:** importing `build_hosts.py` contacts the Euclid archive, before any host is built. It only asks for status messages, but "no query" is not strictly true. The two hosts that I could not build, 20211203C and 20220610A, need a new E(B-V) from IRSA.
- **Prompt 5.1:** the option `skip_surveys` builds 20171020A, 20221022A, 20240312D and 20250613A without a query, and they stay without photometry.
- **Not covered by any build here:** three JSONs of other galaxies, `G190614_A`, `G190614_B` and `J214923.89-525810.4_FRB181112`.

#### Questions

- **QB1. The 13 hosts with `NaN`.** They will fail the audit of prompt 1.4, because the build writes the `NaN` again. Shall the build leave a missing value out, as it already does for `P_Ox`? The eight hosts without a redshift would then have no `redshift` section and no physical offset; the other five would lose only the empty errors. I recommend yes, as part of prompt 3.2. I would first check that the code that reads the JSONs accepts a missing redshift.
>A. Yes, if there is no value to include, let us not bother to have a NaN

#### Answers to prompt 1.2 (2026-12-30, Claude Opus 5.6)

**Done.** P(O|x) of 20250613A in `FRBs_base.csv` is now 0.999. It was the only change that prompt 1.1 found missing, so no other table is edited. There is one new question, QB2.

```diff
-FRB20250613A,69.137666667,-44.532936111,Dial2026,0.55,0.44,,,74.37,174.6,0.04,Dial2026,,,,,,0.0987,TRUE,ASKAP,Dial2026,0.954
+FRB20250613A,69.137666667,-44.532936111,Dial2026,0.55,0.44,,,74.37,174.6,0.04,Dial2026,,,,,,0.0987,TRUE,ASKAP,Dial2026,0.999
```

- **No other cell changed.** I compared all cells of the 236 rows and 22 columns with the committed table: only this one differs. The line endings are the same too.
- **All 146 decisions are now in the tables.**
- **Checks:** `check_repo_csvs.py` no longer lists the P(O|x) of 20250613A, and its other messages are unchanged. The 56 offline tests pass. `reconcile_website.py` still gives 228 differences.
- **QB1** is now part of prompt 3.2.

#### Questions

- **QB2. An old reference code in `FRB_pulses.csv`.** The row of 20191001A has `Bhandari+2020`, and the build adds it to `refs` in the FRB JSON, next to `Bhandari2020b`. Shall I change it to `Bhandari2020b`? I recommend yes, before prompt 1.3, so that the expected changes include it. The JSON then has the paper once. The other eight rows of that file have current codes.
>A. Yes, change that reference

**Done (QB2).** The row of 20191001A in `FRB_pulses.csv` now has `Bhandari2020b`; nothing else in the file changed. A trial build outside the Repo gives `refs` with each paper once.

#### Answers to prompt 1.3 (2026-12-30, Claude Opus 5.6)

**Done.** `website/build_expected.py` writes `website/build_expected.csv`: 2109 changes in all 384 JSONs, each with its old value, new value and reason. No change is without a reason. There is one question, QB3.

**Summary by quantity**

| Quantity | FRB JSONs: changes (files) | Host JSONs: changes (files) |
|---|---|---|
| New reference keys | 539 (236) | 426 (148) |
| Reference codes, renamed, added or removed | 94 (94) | 183 (77) |
| Redshift type (`z_type`) | | 140 (140) |
| P(O\|x) | | 136 (136) |
| Offsets | | 144 (37) |
| Photometry | | 144 (14) |
| Derived quantities | | 119 (37) |
| Redshift | 4 (4) | 39 (13) |
| Position | 10 (5) | 14 (7) |
| Position of the FRB, in the host JSON | | 12 (6) |
| Ellipse | 57 (16) | |
| DM | 29 (15) | |
| RM | 6 (3) | |
| DM_ISM | 3 (3) | |
| Line fluxes | | 10 (1) |
| **Total** | **742 (236)** | **1367 (148)** |

**Hosts with the most changes**

| Host | Changes | Mainly |
|---|---|---|
| 20230814F, 20230125D, 20220222C | 43, 40, 35 | Empty magnitudes of PastorMarazuela2025 that disappear |
| 20180301A | 29 | Line fluxes and nebular SFR (QP50), renamed codes |
| 20220319D | 24 | SDSS magnitudes (QP7) |
| 20221027A, 20221029A | 24, 23 | Values of Sharma2024 (QP51) |
| 20190714A | 21 | Renamed codes |
| 20230307A | 21 | SDSS magnitudes (QP7) |

**How I checked it.** I built all 236 FRB and 148 host JSONs outside the Repo, with today's code and no network. The pPXF, CIGALE and Galfit values were copied from the committed JSONs.

- **All 942 changes that today's code can make came out with the expected value.**
- **1166 changes wait for new code:** 539 for prompt 2.1, 138 for 3.1, 341 for 3.2 and 148 for 3.3.
- **The build made no other change,** except that today's code writes the redshift of 20190614D as spectroscopic. Prompt 3.2 corrects this.
- **One mistake in my list was found and corrected this way** (SDSS magnitudes of 20180916B, which do not change).

**Things to know**

- **The FRB JSONs must be committed before any host is built.** A host JSON holds the FRB position, and offsets that depend on the FRB position and ellipse. Because of this, 22 hosts that did not move also get new offsets or lose their physical offset. The trial of prompt 1.1 did not show it, because it used the old FRB JSONs.
- **Offsets that change most, for hosts that did not move:** 20220501C (0.30″ to 0.13″), 20230124A (1.46″ to 0.64″), 20221027A (1.12″ to 1.36″) and 20230501A (0.97″ to 0.83″). They follow the approved FRB positions.
- **20201124A:** its host JSON has an FRB position that is slightly older than the one in the FRB JSON. The rebuild corrects it.
- **Three hosts have a row `photom.*`, marked `review`:** 20211203C, 20220610A and 20231229A. Their new survey magnitudes cannot be predicted, so they are read by hand in Part 5.
- **Tolerance:** two numbers count as the same if they agree to 1 part in a million (1e-8 degrees for positions). Prompt 1.4 will use the same functions.
- **Do not run the script again after the FRB build.** It compares with the JSONs in the Repo, so the FRB rows would disappear from the CSV.

#### Questions

- **QB3. Physical offset of the three hosts with a photometric redshift** (20190614D, 20240119A, 20240229A). All three have one now: 15.2, 23.6 and 9.6 kpc. With prompt 3.2 as written they lose it, because `set_z` computes it for spectroscopic redshifts only. Shall we keep it? I recommend yes: `z_type` = `phot` already tells the reader that the redshift is less certain. For 20240119A it becomes 23.3 kpc, from the new redshift. The CSV now follows the prompt as written (offset removed); if you say yes, I change one line of the script and write the CSV again.
>A. No, we don't trust photometric redshifts enough to use them for the physical offset.

#### Answers to prompt 1.4 (2026-12-30, Claude Opus 5.6)

**Done.** `website/build_audit.py` audits a staging folder and, with `--promote`, copies the JSONs that passed. I promoted nothing in the Repo. There are no new questions, and Part 1 is complete.

**QB3 (no physical offset from a photometric redshift)** is now in prompt 3.2. `build_expected.csv` already had it, so it did not change.

```bash
python3 website/build_audit.py $FRB_STAGE --names all     # audit; --names lists what was not built
python3 website/build_audit.py $FRB_STAGE --promote       # audit again, then copy those that passed
```

| Status of a JSON | When |
|---|---|
| `passed` | Valid, and every difference is as expected |
| `FAILED` | Something is unexpected, or an expected change is missing |
| `INVALID` | `NaN`, broken JSON, a repeated key, or an unknown file name |
| `REVIEW` | Only new survey photometry is left to judge (Part 5). It is copied only if you name the host with `--reviewed` |

- **It compares with the commit, not with the file on disk.** `--promote` also refuses a JSON whose file in the Repo has uncommitted changes.
- **The report** goes to `website/build_reports/<name of the staging folder>.md`. It lists every entry of the JSONs that did not pass, and counts for the others.
- **`--no-gdb`** is for prompt 3.4: it ignores lost pPXF, CIGALE and Galfit values. It cannot be used with `--promote`.
- **It needs only the standard library,** and takes a second or two for all 384 JSONs.

**Tests** (all outside the Repo)

| Test | Result |
|---|---|
| The ten Priority 1 JSONs as they are now | None passes, as it should: each still lacks the new keys of Parts 2 and 3. Nothing is unexpected |
| The same ten against the commit before their rebuild, with a list of only the Priority 1 decisions | All decisions found. 16 other changes reported, all known: `P_Ox`, renamed codes, and physical offsets that follow the redshift |
| Trial builds of all 384 with today's code | Only the changes that wait for new code, the redshifts of 20190614D and 20240119A (prompt 3.2), and the 13 files with `NaN` |
| The same 384 with the missing keys added by hand | 382 pass, 2 need a review (20211203C, 20231229A) |
| 16 damaged files: lost band, lost section, RA off by 0.001″, `NaN`, cut file, empty file, JSON of another host, wrong value, old code, and others | All caught |
| 3 controls: undamaged, last-digit rounding, new survey photometry | `passed`, `passed`, `REVIEW` |
| `--promote`, in a temporary clone of the Repo | Copied only the files that passed; the copy is identical; an uncommitted edit was not overwritten |

**For prompt 3.4:** the FRB JSONs must be committed first. With the old ones, the audit reports the offsets of 16 hosts as missing.

### Part 2: FRB JSONs

#### Answers to prompt 2.1 (2026-12-30, Claude Opus 5.6)

**Done.** The FRB build now writes `coord_ref`, `DM_ref` and `RM_ref`. No JSON in the Repo changed, and there are no questions.

| File | Change |
|---|---|
| `frb/builds/build_frbs.py` | Takes the three references from `FRBs_base.csv`. It stops with the name of the FRB and of the empty column if a position, DM or RM has no reference |
| `frb/frb.py` | The `FRB` class has the attributes `coord_ref`, `DM_ref` and `RM_ref` (`None` if not set), and writes and reads them |
| `frb/tests/test_build.py`, `frb/tests/test_frb.py` | Six new tests: the keys are written and read back, the build stops for each missing reference, and all 236 FRBs have theirs |
| `docs/frb_class.rst` | The three attributes |

- **In the JSON** they are next to `refs`, for example `"DM_ref": "Spitler2016"`. An FRB without an RM has no `RM_ref`.
- **The check comes first.** `frb_build FRBs` checks all the FRBs you ask for before it writes the first JSON, so a missing reference cannot leave a build half done.
- **Another FRB table** (`data_file`) now needs the three columns too.
- **Checks:** the 62 offline tests pass (56 before). I built eight FRBs outside the Repo, with and without an RM and with new positions, ellipses and DMs: all eight pass the audit. Prompt 2.2 does this for all 236.

#### Answers to prompt 2.2 (2026-12-30, Claude Opus 5.6)

**The trial is clean: all 236 FRB JSONs pass the audit.** Nothing was written into the Repo. There is one question, QB4, about the command for the real build.

| Audit | Count |
|---|---|
| JSONs built, of 236 | 236 |
| Passed | 236 |
| Changes: expected | 742, all that are in `build_expected.csv` for FRBs |
| Changes: unexpected | 0 |
| Changes: expected but missing | 0 |

By quantity: 539 new reference keys, 94 `refs` lists, 57 ellipse values, 29 DM, 10 positions, 6 RM, 4 redshifts and 3 DM_ISM. There is no difference left to explain.

**Network and `$FRB_GDB`: neither is needed.** I built with `$FRB_GDB` unset and every network call recorded and blocked. No call was tried, and the build wrote only into the staging folder. So the laptop is enough for the FRB JSONs.

**A rehearsal of the next step.** In a temporary clone of the Repo I promoted the 236 JSONs and ran the checks:

- All 236 were copied.
- The 62 offline tests pass with the new JSONs.
- `check_repo_csvs.py` no longer lists any FRB JSON (nine before).
- All 236 FRBs load, with `coord_ref` for all of them and `RM_ref` for the 67 with an RM.

**What you will see in `git diff`:** 236 files changed. In 151 of them DM_ISM also differs in the last digits (about 1 part in 10¹³). This is rounding, and the audit does not count it.

#### Questions

- **QB4. A staging option for `frb_build`.** The command `frb_build FRBs` cannot write to another folder: it always writes into the Repo. The build functions can (`out_path`), but only from Python. Shall I add an option `--out_path` to `frb_build`, for FRBs and hosts, as part of prompt 2.3? I recommend yes: the commands for you become shorter, here and on `profx`. Without the option nothing changes for other users. The alternative is a few lines of Python in each set of commands.
>A. Yes, add that option to frb_build

**Done (QB4).** `frb_build` has the option `--out_path`, for FRBs and hosts:

```bash
frb_build FRBs --frb FRB20121102A --out_path $FRB_STAGE
```

- The folder is created if it does not exist. Without the option, `frb_build` works as before.
- With another item, such as `specDB`, the option gives an error instead of being ignored.
- A new test checks that an FRB and a host go to the staging folder and that their files in the Repo are not touched. The 63 offline tests pass.

#### Answers to prompt 2.3 (2026-12-30, Claude Opus 5.6)

**The commands are in prompt 2.4,** with what you should see after each step. There are no questions.

- **I ran them all in a temporary clone of the Repo,** up to the commit: 236 built, 236 passed, 236 promoted. After it, `check_repo_csvs.py` lists no FRB JSON. The numbers in prompt 2.4 come from this run.
- **The build takes about 1.5 minutes,** because it runs one FRB after the other. The audit takes a second.
- **The staging folder** is `~/Astronomy/FRB/staging/frbs`, outside the Repo. You can delete it after prompt 2.5.
- **The report** goes to `website/build_reports/frbs.md` and is part of the commit.
- **Do not run `build_expected.py` after the commit:** the FRB rows would disappear from `build_expected.csv`.

**A correction to prompt 2.2.** I said that the FRB build does not need `$FRB_GDB`. That is true for the build itself, but the command `frb_build` stops if the variable is not set, even for FRBs, because it also loads the PATH build. Any value will do; your laptop has one, and step (a) covers the case without. Loading the command also contacts the Euclid archive, as noted in prompt 1.1; the build does not use it.

#### Answers to prompt 2.5 (2026-12-30, Claude Opus 5.6)

**The FRB side is done.** Commit `41e340c4` has the 236 FRB JSONs and the audit report, and nothing else. There are no questions.

| Check | Result |
|---|---|
| Expected changes in the committed JSONs | 742 of 742 |
| All 236 JSONs against `FRBs_base.csv`, key by key | No difference |
| Valid JSON, no `NaN` | All 236 |
| Old reference codes in FRB JSONs | None |
| `check_repo_csvs.py` | No FRB JSON is listed (nine before). The seven host positions remain |
| Offline tests | 63 pass |
| `reconcile_website.py` | 228 differences, as before: it compares the tables with the sheet, and they did not change |

**What is left** is all on the host side, or was known before:

- **All 148 host JSONs** (Parts 3 to 5). Their 1367 expected changes are still valid with the new FRB JSONs: I recomputed them, and got the same keys and values.
- **Five host JSONs have an older FRB position:** 20220501C, 20221027A, 20230124A, 20230501A and 20240201A. The host build corrects them.
- **RM:** the sheet has 32 that the Repo lacks (Part 7).
- **DM of four FRBs** (20231230D, 20240117B, 20240203C, 20240615B) has `TNS` as its reference, and is not checked against a paper.
- **20190614D** has no redshift in its FRB JSON. The one of its host is photometric.

**One correction in `reconcile_website.py`.** Its report said that the FRB JSONs have five old positions. In fact these are the copies in the host JSONs, listed above. The report now has a separate line for them. No CSV changed.

You can delete the staging folder `~/Astronomy/FRB/staging/frbs`.

### Part 3: Host JSONs, code and trial

#### Answers to prompt 3.1 (2026-12-30, Claude Opus 5.6)

**Done.** The host build now writes `P_Ox_ref` next to `P_Ox`. No JSON in the Repo changed, and there are no questions.

| File | Change |
|---|---|
| `frb/builds/build_hosts.py` | New function `load_path`: gives `P_Ox` and `P_Ox_ref` of a host, or nothing if it has no `P_Ox`. It stops if a `P_Ox` has no reference |
| `frb/galaxies/defs.py` | `P_Ox_ref` replaces `PATH_Ref` in `valid_path`. Nothing used the old name |
| `frb/tests/test_build.py` | Two new tests (every `P_Ox` of the table has its reference; the build stops if one is missing), and `test_keep_photom` now also checks the reference |
| `docs/frbhost_class.rst` | Three lines on `host.path` |

**Two things to know:**

- **The check comes first.** All requested hosts are checked before the first JSON is written, as in the FRB build. One missing reference stops the whole batch.
- **P(O|x) now comes from the table that the build was given.** Before, it always came from `public_hosts.csv`, even with another table in `--data_file`. The normal build is the same.

**Checks:**

| Check | Result |
|---|---|
| Hosts with a `P_Ox` in `public_hosts.csv` | 138, all with a reference |
| Trial of all 148 hosts outside the Repo, against the same trial with the old code | One difference: `P_Ox_ref` is new in 138 hosts, with the value in `build_expected.csv` |
| Offline tests | 65 pass (63 before) |

The trial used stand-in values for the pPXF, CIGALE and Galfit products, so it is not the trial of prompt 3.4. The host changes that still wait for code are those of prompts 3.2 (341) and 3.3 (148).

#### Answers to prompt 3.2 (2026-12-30, Claude Opus 5.6)

**Done.** The host build now writes the redshift with its type and reference, and leaves out missing values. No JSON in the Repo changed, and there are no questions.

| File | Change |
|---|---|
| `frb/builds/build_hosts.py` | New function `load_redshift`: gives `z`, `z_err`, `z_type` and `z_ref` of a host. The build stops if a `z` has no `z_ref`, or a `z_type` other than `spec`, `phot` or `eff`. As for P(O\|x), all requested hosts are checked first |
| | Empty errors in the literature tables are left out |
| | A host without a redshift gets no SFR from its lines, instead of a crash. No host needs this now |
| `frb/galaxies/defs.py` | `z_type` and `z_ref` are in `valid_z` |
| `frb/galaxies/frbgalaxy.py` | `host.z_err` gives `None` if there is no error, as its description says. Before, it crashed for almost every host |
| `frb/tests/test_build.py` | New tests for the redshift, for the empty errors, and for a missing `z_ref` or `z_type` |
| `docs/frbhost_class.rst` | The new keys |

**Trial of all 148 hosts outside the Repo, against the code of prompt 3.1:**

| Change | Hosts |
|---|---|
| `z_ref` and `z_type` are new | 140 |
| `z_phot` instead of `z_spec`, and no physical offset | 3: 20190614D, 20240119A, 20240229A |
| Errors of the redshift are new | 1: 20190614D |
| No redshift section and no physical offset | 8 |
| Empty errors gone | 5 |

Nothing else changed, and all of it is in `build_expected.csv`. No JSON has a `NaN` any more. The expected host changes that still wait for code are the 148 `coord_ref` of prompt 3.3.

**Does the code that reads the JSONs accept a host without a redshift?** Yes. I put the 148 trial JSONs in a temporary copy of the Repo, and there:

- `test_frbhosts.py` passes, and `build_table_of_hosts` gives `NaN` where a value is missing;
- the plots of `mag_dm.py` and `r_vs_dm.py` with the known hosts work, and so do `frb_summary` for 20210912A and `reconcile_website.py`.

**One limit:** `host.calc_dm_halo()` needs the physical offset, so it stops with a `KeyError` for these 11 hosts. For the eight without a redshift it had only a `NaN` to work with; for the three with a photometric redshift it worked before. This follows from QB3. Nothing in the package calls it.

The 69 offline tests pass (65 before).

#### Answers to prompt 3.3 (2026-12-30, Claude Opus 5.6)

**Done.** The host build now writes `coord_ref` next to `ra` and `dec`. This was the last change of the build code. No JSON in the Repo changed, and there are no questions.

| File | Change |
|---|---|
| `frb/builds/build_hosts.py` | New function `load_coord_ref`. The build stops if a host has no `Coord_ref`; all requested hosts are checked first |
| `frb/galaxies/frbgalaxy.py` | New attribute `coord_ref`, written and read back. It is `None` for a JSON without the key, so the present JSONs still load |
| `frb/tests/test_build.py`, `test_frbhosts.py` | New checks: the key is written and read, and the build stops if the reference is missing |
| `docs/frbhost_class.rst` | `host.coord_ref` |

**The eight hosts with HST positions are consistent.** For these the build ignores the `Coord` of `public_hosts.csv`, and takes the position from the HST table of Mannings2021. All eight have `Mannings2021` as `Coord_ref`, and the same position in both tables. A test now checks the reference.

**Trial of all 148 hosts outside the Repo:**

| Check | Result |
|---|---|
| Against the code of prompt 3.2 | One difference: `coord_ref` is new in all 148 hosts |
| Against `build_expected.csv` | 1364 of 1367 changes are there, with the right value |
| The other three | The survey photometry of 20211203C, 20220610A and 20231229A, which needs new queries (Part 5) |
| Audit | 146 pass, 2 to review (20211203C and 20231229A), none fail |
| Offline tests | 70 pass (69 before) |

This trial used stand-in values for the pPXF, CIGALE and Galfit products, taken from the old JSONs. Prompt 3.4 does the trial without them, and `profx` the real build.

#### Answers to prompt 3.4 (2026-12-30, Claude Opus 5.6)

**The trial is clean.** No survey magnitude changed, and no JSON has an unexpected change. `build_expected.csv` needs no update. Nothing was written into the Repo, and there are no questions.

I ran the build as it is, with an empty `$FRB_GDB` and the network blocked. It built 122 of the 148 hosts. For the other 26, I then switched off only the option that stopped them, which built 24 more.

| Audit with `--no-gdb` | Hosts | Passed | Not passed |
|---|---|---|---|
| Build as it is | 122 | 122 | |
| One or two options switched off | 24 | 22 | 20191228A, 20231229A |
| Not built | 2 | | 20211203C, 20220610A |

Of the 1367 expected changes, 1331 are there. The other 36 are in the four hosts of the last column.

**(i) Survey magnitudes.** All 809 survey magnitudes, of 84 hosts, have exactly the old value, and so have their errors and fluxes. The E(B-V) of 110 hosts is also the same. The three hosts not covered are 20211203C, 20220610A and 20231229A, which need new queries.

**(ii) Differences that are not `expected`.** None is a problem:

| Host | Difference | Why |
|---|---|---|
| 20191228A | `SFR_nebular_err` = -998 is missing | The build marks the SFR as a lower limit only if there is an SFR, and that needs the pPXF file. It should appear on `profx` |
| 20231229A | 17 photometry keys are gone | Built without photometry: the old values belong to a position 12.3″ away. New query in Part 5 |

The audit also ignored 639 lost values in 22 hosts. They are all pPXF, CIGALE or Galfit values, in `neb_lines`, `derived` and `morphology`.

**(iii) Hosts that cannot be built this way:**

| Why the build stopped | Hosts |
|---|---|
| No Galfit file | 19: 20121102A, 20180916B, 20180924B, 20181112A, 20190102C, 20190523A, 20190608B, 20190611B, 20190711A, 20190714A, 20191001A, 20191228A, 20200120E, 20200430A, 20200906A, 20201124A, 20210807D, 20211127I, 20211212A |
| No pPXF file, and a line of `Bad_EM_lines` to remove | 4: 20180301A; and 20181112A, 20191228A, 20200906A, which also need Galfit |
| The host moved by more than 0.5″ | 6: 20171020A, 20211203C, 20220610A, 20221022A, 20231229A, 20250613A |

Four of the six that moved can be built with `skip_surveys`. 20211203C and 20220610A cannot: they have literature magnitudes and need a new E(B-V) from IRSA.

**For the next prompts**

- **Two hosts lose values without any warning from the build** if their folder in `$FRB_GDB` is not found: 20190614D (CIGALE) and 20201123A (pPXF). Only the audit shows it, so **never use `--no-gdb` on `profx`**. Without this option, the audit rejects all 22 hosts of this trial that lost such values.
- **A missing Galfit file opens an IPython prompt**, and the build waits there. Type `exit`; the build then stops with an error. The check of the folder names (prompt 4.1) should prevent this.
- **20240312D moved by 0.499″**, just below the limit of 0.5″. `keep_photom` accepts it, and gives the same JSON as `skip_surveys`, because this host has no photometry. It could go in a normal batch (prompt 3.5).

#### Answers to prompt 3.5 (2026-12-30, Claude Opus 5.6)

**Done.** `website/build_batches.csv` has one row for each of the 148 hosts: its batch, the options of its build, and the files and folders that it needs in `$FRB_GDB`. The one question, QB5, is answered below.

| Batch | Hosts | Expected changes | What |
|---|---|---|---|
| `pilot` | 6 | 102 | See below |
| `1` | 35 | 220 | No literature values: only survey photometry, or no photometry at all |
| `2` | 33 | 270 | Literature values: CHIME, MeerTRAP and single papers |
| `3` | 30 | 355 | Sharma2024 (DSA) |
| `4` | 19 | 150 | CRAFT and Gordon2023 hosts without products |
| `5` | 18 | 172 | With pPXF, CIGALE or Galfit products |
| `moved` | 7 | 98 | Part 5 |

**The pilot:**

| Host | Covers |
|---|---|
| 20180924B | pPXF, CIGALE and Galfit; HST position; an empty error to leave out |
| 20180301A | The host you asked for: pPXF and CIGALE, a line to remove, and line fluxes of Eftekhari2023 |
| 20180916B | A host whose Galfit file has to be found first (QB5); CIGALE |
| 20190614D | Photometric redshift with an error; CIGALE |
| 20240119A | Photometric redshift without an error; no photometry |
| 20230814F | Literature values only; no redshift; empty magnitudes to drop |

**Options.** All hosts use `keep_photom`, with these exceptions:
- **20171020A, 20221022A, 20240312D, 20250613A** (`moved`): `skip_surveys`.
- **20211203C, 20220610A, 20231229A** (`moved`): no option, so the surveys are queried.

`frb_build` takes one set of options for all its hosts, so each batch is one command.

**Folders of `$FRB_GDB`.** Batches 1 to 4 and `moved` need none. The build looks for each file in every folder of the host, and takes the last one it finds. So a host does not need its files in all of these folders, only in one of them.

*Pilot:*

| Folder | Hosts |
|---|---|
| `CHIME/Marcote2020` | 20180916B |
| `CRAFT/Bannister2019`, `CRAFT/Heintz2020`, `F4/simha2021a` | 20180924B |
| **`CRAFT/shannon2025`** | 20180924B |
| `F4/gordon2023` | 20180301A, 20180916B, 20180924B |
| `F4/mannings2021` | 20180916B, 20180924B |
| **`Realfast/Bhandari2022`** | 20180301A |
| `Realfast/Law2020` | 20190614D |

*Batch 5:*

| Folder | Hosts |
|---|---|
| `CHIME/Bhardwaj2021`, **`CHIME/Kirsten2022`** | 20200120E |
| **`CRAFT/Bhandari2020`** | 20190102C, 20190608B |
| `CRAFT/Heintz2020` | 20181112A, 20190102C, 20190523A, 20190608B, 20190611B, 20190711A, 20190714A, 20191001A, 20200430A |
| `CRAFT/Prochaska2019` | 20181112A |
| **`CRAFT/shannon2025`** | 20181112A, 20190102C, 20190608B, 20190611B, 20190711A, 20190714A, 20191001A, 20191228A, 20200430A, 20200906A, 20210807D, 20211127I, 20211212A |
| `CRAFT/Woodland2023` | 20191001A, 20210807D, 20211127I, 20211212A |
| `F4/fong2021`, `F4/mannings2022` | 20201124A |
| `F4/gordon2023` | 20121102A, 20181112A, 20190102C, 20190608B, 20190611B, 20190711A, 20190714A, 20191001A, 20200430A, 20200906A, 20201124A, 20210807D, 20211127I, 20211212A |
| `F4/mannings2021` | 20121102A, 20190102C, 20190608B, 20190711A, 20190714A, 20191001A |
| `MeerTRAP/rajwade2022` | 20201123A |
| **`Realfast/Bhandari2022`** | 20190523A, 20190611B, 20190714A, 20191228A, 20200430A, 20200906A |
| `Repeater/Bassa2017` | 20121102A |

- **In bold:** the reference was renamed in December, so the folder may still have its old name: `CRAFT/shannon2024`, `CRAFT/Bhandari2019`, `CHIME/Kirsten2021` and `Realfast/Bhandari2021`. The last one is probably renamed already, because 20200906A was built on 28 December.
- **File names** start with the FRB name, for example `HG20180924B_CIGALE.fits`, `HG20180924B_MUSE_ppxf.ecsv` and `HG20180924B_WFC3_F160W_galfit.fits` (or `_galight.json`). They are in the column `gdb_files`.
- The check of prompt 4.1 should look for the files, not only the folders. Some folders may be empty or missing without any harm.

**Checks.** The batches have each host of `public_hosts.csv` once, and all 1367 expected changes. I built the 145 hosts that need no query, one by one, with the options in the CSV, and with empty stand-in files under the names in the CSV. All were built, and the build read exactly the listed files. I cannot see `$FRB_GDB`, so I don't know which of the files are really there.

**One correction to my answer to prompt 3.4.** It says that the check of the folder names should prevent the stop on a missing Galfit file. That is not enough for the three hosts of QB5, whose files are gone.

**20240312D** could be in batch 1, as it moved by only 0.499″. I left it with the moved hosts, as you asked; the result is the same.

#### Questions

- **QB5. Three hosts without a Galfit file.** In October, the Galfit files of 20180916B, 20190608B and 20200120E were not on `profx`, and you decided to keep the `morphology` of the old JSONs (FU-Q4 in `prompts/add_frbs.md`). `rebuild_pr_hosts.py` did that, but it cannot write to a staging folder, and `frb_build` would stop at these hosts. Shall I add an option `keep_morphology` to `build_hosts.py`, as part of prompt 4.1? It would copy the `morphology` of the old JSON, like `keep_photom` does for the photometry, and need no Galfit file. I recommend yes. If you have found the files since, tell me, and we don't need the option.
>A. I think we can (or should) find those missing galfit files; let us assume that we shall and not add that option yet

**The option is not added**, and all three hosts have only `keep_photom` in `build_batches.csv`. Until its file is found, a host stays out of its batch: `frb_build` would stop there.

| Host | File to find | Folders where the build looks | In the JSON now |
|---|---|---|---|
| 20180916B (pilot) | `HG20180916B_WFC3_F110W_galfit.fits` | `CHIME/Marcote2020`, `F4/mannings2021`, `F4/gordon2023` | n = 0.64, R_eff = 8.65″ |
| 20190608B (batch 5) | `HG20190608B_WFC3_F160W_galfit.fits` | `CRAFT/Bhandari2020`, `CRAFT/Heintz2020`, `F4/mannings2021`, `F4/gordon2023`, `CRAFT/shannon2025` | n = 0.15, R_eff = 3.35″ |
| 20200120E (batch 5) | `HG20200120E_SDSS_g_galfit.fits` | `CHIME/Bhardwaj2021`, `CHIME/Kirsten2022` | n = 1.53, R_eff = 242.5″ |

**I looked for them** on the laptop, in the git history, and in `Astronomy/Research/FRB` on your Google Drive (`rclone`, listing and reading only). They are not there under these names. What is there does not give the values in the JSONs:

| On Drive | Why it is not the file |
|---|---|
| `Galaxies/Galaxy_DB/CRAFT/Heintz2020/`: `HG20180916A_SDSS_i` and `HG20190608B_SDSS_i` | SDSS i, not the HST filters |
| `F4/GDB_staging/mannings2024/all_final_models/`: fits of all three hosts, from 2024 and 2025 | Newer models with two Sersic components, for example n = 0.60 and 2.13 for 20180916B. That of 20200120E is in the r band. The file names also differ |

- **Do not rename a file of `mannings2024` to fill the gap:** it would change the morphology. To adopt these newer fits is a separate decision.
- **Where else to look:** the two HST files were in the old `Galaxy_DB` inside the Repo on `profx` on 13 October (`/home/xavier/Projects/FRBs/FRB/Galaxy_DB/`, gone since), so a backup of that disk, or the master copy under `/u/xavier/`. The file names may lack the letter (`HG20180916_...`, `HG180916_...`).
- **How to know that a file is right:** the audit. It accepts the host only if the morphology is the same as in the JSON.
- **20200120E (M81) will probably fail the audit even with the right file.** Its `reff_kpc` is 4.27 ± 0.40, which corresponds to a distance of 3.63 ± 0.34 Mpc, so it was probably not computed by this build. From z = 0.0008 the build gives 4.16 ± 0.003, unless the file has its own `reff_kpc`. If this happens, I will ask what to do. The other 18 hosts with Galfit values agree with the build.

### Part 4: Host JSONs, pilot and batches

#### Answers to prompt 4.1 (2026-12-30, Claude Opus 5.6)

**The commands are in prompt 4.2.** I worked on `profx` this time, so I could use the real `$FRB_GDB`. QB1 to QB5 are all answered. There is one new question, QB6. No JSON in the Repo and no file in `$FRB_GDB` changed.

**The three missing Galfit files are not on `profx`.**

| Host | File that is missing | Other files of this host on `profx` |
|---|---|---|
| 20180916B | `HG20180916B_WFC3_F110W_galfit.fits` | A fit in SDSS i, in `CRAFT/Heintz2020` (named `HG20180916A`); the HST image, in `F4/mannings2021` |
| 20190608B | `HG20190608B_WFC3_F160W_galfit.fits` | A fit in SDSS i, in `CRAFT/Heintz2020`; the HST image, in `F4/mannings2021` |
| 20200120E | `HG20200120E_SDSS_g_galfit.fits` | None |

- **Where I looked:** `/mnt/tank`, `/home`, `/mnt/scratch/xavier`, and your home backup in `/space/backup/home/xavier`, for file names with `galfit` or `galight`, with the full or the short FRB name.
- **The backup cannot help.** It holds `Projects/FRBs` only as a link to `/mnt/tank`, so the old `Galaxy_DB` was never in it. `/mnt/tank` has no snapshots that I can see.
- **The SDSS i fits are not a replacement:** for 20190608B, n = 3.64, against 0.15 in the JSON.
- **`F4/mannings2024` is not on `profx` either.**
- **I did not look** inside files with other names, or in the home backups of other users.

**A fourth file has the wrong name: the CIGALE file of 20190614D** (pilot). The build looks for `HG20190614D_CIGALE.fits`, but the file is called `G190614_A_CIGALE.fits`. It is the right one: its values are those in the JSON (for example `Mstar` = 4246943553.8). Without a fix the host loses 16 derived values, and the audit rejects it. Step (b) of prompt 4.2 makes a copy with the new name, and keeps the old file.

**The other files are all there.** I wrote `website/check_gdb.py`, which looks for the files of a batch and lists the hosts that can be built:

| Batch | Hosts with all their files | Missing |
|---|---|---|
| `pilot` | 4 of 6; 5 after step (b) | 20180916B, 20190614D |
| `1` to `4` | All | They need none |
| `5` | 16 of 18 | 20190608B, 20200120E |

The renamed references do no harm: `CRAFT/shannon2025`, `CHIME/Kirsten2022` and `CHIME/Bhardwaj2021` don't exist under these names, but the only product missing there is the Galfit file of 20200120E.

**Rehearsal.** I ran the build and the audit on `profx`, into a temporary folder, with a copy of the folder tree of `$FRB_GDB` that has the renamed file:

| Build | Result |
|---|---|
| Pilot, 5 hosts | 5 passed; 97 expected changes, none unexpected or missing |
| Pilot without the renamed file | 4 passed; 20190614D failed, with 16 lost values |
| Batch 5, the 16 hosts with all their files | 16 passed |
| Offline tests | 70 pass |
| `test_host_build` | Passes, in 1 min 55 s. It queries the surveys |

So the real pPXF, CIGALE and Galfit files give the values in the JSONs, which the laptop could not test. 20191228A also gets its `SFR_nebular_err` = -998, as predicted in prompt 3.4.

**The pilot still covers every kind of host** without 20180916B: 20180924B has pPXF, CIGALE and Galfit.

#### Questions

- **QB6. The three Galfit files.** They are on neither the laptop, Google Drive (where I looked in prompt 3.5) nor `profx`. Can you look in the master copy (`/u/xavier/Projects/FRB_Stuff/FRB/Galaxy_DB/`, on the machine that has it), or ask who made the fits? If they are lost, I recommend the option `keep_morphology` after all: it copies the `morphology` of the old JSON. The alternative is a new fit of the HST images, but this changes the published values. This does not block the pilot, nor batches 1 to 4; the three hosts keep their old JSONs until it is decided.
>A. Yes, add the keep_morphology option

**Done (QB6).** The three hosts keep the `morphology` of their old JSONs. No Galfit file is needed for them any more, so they are back in the pilot (20180916B) and in batch 5 (20190608B, 20200120E).

```bash
frb_build Hosts --frb 20180916B --options keep_photom,keep_morphology --out_path $FRB_STAGE
```

- **What it does:** it copies the `morphology` of the JSON in the Repo, unchanged, and reads no Galfit file. It stops if the JSON has no morphology, or if the redshift of the host has changed, because `reff_kpc` depends on it.
- **Only for these three hosts.** They get their own command, so that all other hosts still read their Galfit files. `build_batches.csv` has the option, and `check_gdb.py` now lists the hosts by option.
- **Rehearsal:** the six pilot hosts pass the audit (102 expected changes), and so do 20190608B and 20200120E (18). 20200120E keeps its `reff_kpc` of 4.27, so the problem that I expected in prompt 3.5 does not arise.
- **Prompt 4.2** is updated for six hosts. The tables of prompt 4.1 above describe the state before this answer.

**The fits in `F4/GDB_staging/mannings2024/all_final_models/` on Google Drive are not the missing files.** I compared them with the JSONs, after your question:

| Host | JSON (one Sersic component) | `all_final_models` (two components) |
|---|---|---|
| 20180916B | F110W: n = 0.64, R_eff = 8.65″ | F110W: n = 0.60, 8.82″ and n = 2.13, 2.80″ |
| 20190608B | F160W: n = 0.15, R_eff = 3.35″ | F160W: n = 1 (fixed), 1.80″ and n = 3.79, 0.57″ |
| 20200120E | SDSS g: n = 1.53, R_eff = 242.5″ | SDSS r: n = 1 (fixed), 246.7″ and n = 4 (fixed), 64.8″ |

The two HST files also lack the table of fit parameters that the build reads. To adopt these newer fits, for all hosts in that folder, is a separate decision for after the rebuild.

#### Answers to prompt 4.3 (2026-12-30, Claude Opus 5.6)

**The pilot is clean, and can be promoted.** The commands for this, and for batch 1, are in prompt 4.4. QB6 was the last question, and it is answered. There are no new questions.

| Pilot (commit `65dbf29a`) | Count |
|---|---|
| JSONs built, of 6 | 6 |
| Passed | 6 |
| Changes: expected | 102, all that are in `build_expected.csv` for these hosts |
| Changes: unexpected, or expected but missing | 0 |

So there is nothing to explain, and no fix to the build. 20190614D found its CIGALE file under the new name, and 20180916B kept its morphology.

**What changes in batch 1** (220 changes in 35 hosts):

- **All 35** get their new keys: `coord_ref`, and where they apply, `P_Ox`, `P_Ox_ref`, `z_ref` and `z_type`.
- **Redshift:** 20250316A (0.0069 to 0.00635) and 20220717A (0.3633 to 0.36295), as approved. Their physical offsets follow.
- **Averaged offsets and offset errors,** which follow the approved FRB ellipses: 20230814B, 20250206A, 20250410E, 20250507A, 20250515A and 20250704A.
- **20240229A** has a photometric redshift, and loses its physical offset (QB3).
- **No redshift section any more, instead of `NaN`** (QB1): 20231007B, 20231020A, 20231025C and 20231202A.

**One test had to change.** `test_keep_photom` expected the empty magnitudes in the present JSON of 20220222C. This host is in batch 2, so the test would have failed after that batch. It now checks that no empty magnitude is written.

**Rehearsal** in a temporary clone of the Repo:

| Step | Result |
|---|---|
| Promote the pilot, build and promote batch 1 | 6 and 35 passed and promoted. The numbers in prompt 4.4 come from this run |
| The same for batches 2 to 5 | 33, 30, 19 and 18 passed. Batch 5 used the real pPXF, CIGALE and Galfit files |
| Tests with the new JSONs | The 18 offline tests of `test_build.py` and 20 others (FRBs, offsets, galaxies, hosts, photometry) pass, after batch 1 and after batch 5 |
| `check_repo_csvs.py` after batch 1 | Only the known messages, with the seven hosts that moved |

#### Answers to prompt 4.5, batch 1 (2026-12-30, Claude Opus 5.6)

**Batch 1 and the pilot are done.** All 41 hosts were promoted, so there is no host to list. The commands for batch 2 are in prompt 4.6. All earlier questions are answered, and there are no new ones.

| Check | Result |
|---|---|
| Report of batch 1 (commit `317b9c9b`) | 35 of 35 passed and promoted; 220 expected changes, none unexpected or missing |
| The 41 committed JSONs against those before the pilot (`5f9bcd4d`) | 322 of 322 expected changes, and no other |
| Files changed in `frb/` by the two commits | The 41 host JSONs only. They are identical to the staged ones |
| Offline tests | 71 pass (70 before; the new one is for `keep_morphology`) |
| `check_repo_csvs.py` | Only the known messages, with the seven hosts that moved |

I did this on `profx`, not on the laptop. It makes no difference, because the check reads the committed files.

**What changes in batch 2** (270 changes in 33 hosts):

- **All 33** get their new keys, as in batch 1. In 12, reference codes are renamed, or go away together with an empty magnitude.
- **Empty magnitudes disappear** in five hosts of PastorMarazuela2025: 20220222C, 20230125D, 20230503E, 20230613A and 20231020B. This is most of the diff.
- **Redshift:** 20191106C, 0.1079 to 0.10775, as approved. Its physical offset follows.
- **No redshift section any more, instead of `NaN`** (QB1): 20190208A, 20210912A and 20230503E.

The numbers in prompt 4.6 come from a rehearsal in a temporary clone of the Repo: 33 passed and promoted.

**Next prompts:** I added 4.7 (the report of batch 2) and 4.8 (batch 3) in the style that you used for 4.6.

#### Answers to prompt 4.7, batch 2 (2026-12-30, Claude Opus 5.6)

**Batch 2 is done.** All 33 hosts were promoted, so there is no host to list. Half of the hosts (74 of 148) are now rebuilt. The commands for batch 3 are in prompt 4.8. There are no new questions.

| Check | Result |
|---|---|
| Report of batch 2 (commit `9f3633b1`) | 33 of 33 passed and promoted; 270 expected changes, none unexpected or missing |
| All 74 committed JSONs against those before the pilot (`5f9bcd4d`) | 592 of 592 expected changes, and no other |
| Files changed in `frb/` by the commit | The 33 host JSONs only. They are identical to the staged ones |
| Offline tests | 71 pass |
| `check_repo_csvs.py` | Only the known messages, with the seven hosts that moved |

**What changes in batch 3** (355 changes in 30 hosts). This batch changes more science values than the ones before:

- **All 30** get the new keys, and `Mstar` with its errors from Sharma2024 (QP51).
- **20221027A and 20221029A** get the published fits of Sharma2024. `Mtotal` goes away, and `SFR_SED` changes: 2.55 to 0.56, and 44.9 to 5.21. `AV_old` of 20221029A goes from 1.50 to 0.80.
- **FRB positions** in three host JSONs, with the offsets that follow. Best offset: 20221027A 1.12″ to 1.36″, 20230124A 1.46″ to 0.64″, 20230501A 0.97″ to 0.83″.
- **Averaged offsets** of 20221029A and 20221116A, which follow the FRB ellipses.
- **Literature SDSS magnitudes** of 20220319D (by up to 0.06 mag), 20230216A and 20230307A (less than 0.01 mag) (QP7).

**`Mstar` of three hosts may change again:** 20220207C, 20220319D and 20221012A do not agree with the sheet. Prompt 7.1 checks them against the papers. Until then the JSONs have the values of `sharma2024_derived.csv`.

The numbers in prompt 4.8 come from a rehearsal in a temporary clone of the Repo: 30 passed and promoted. I added prompts 4.9 (the report of batch 3) and 4.10 (batch 4).

#### Answers to prompt 4.9, batch 3 (2026-12-30, Claude Opus 5.6)

**Batch 3 is done.** All 30 hosts were promoted, so there is no host to list. 104 of the 148 hosts are now rebuilt. The commands for batch 4 are in prompt 4.10. There are no new questions.

| Check | Result |
|---|---|
| Report of batch 3 (commit `88aa253e`) | 30 of 30 passed and promoted; 355 expected changes, none unexpected or missing |
| All 104 committed JSONs against those before the pilot (`5f9bcd4d`) | 947 of 947 expected changes, and no other |
| The 30 committed JSONs against the staged ones | Identical |
| Offline tests | 71 pass |
| `check_repo_csvs.py` | Only the known messages, with the seven hosts that moved |

**What changes in batch 4** (150 changes in 19 hosts). Little, apart from references:

- **All 19** get the new keys, and in 17 reference codes are renamed.
- **FRB position** in two host JSONs, 20220501C and 20240201A, with the offsets that follow. Best offset: 20220501C 0.30″ to 0.13″, 20240201A 3.33″ to 3.22″.
- **No redshift, magnitude or derived quantity changes.**

The numbers in prompt 4.10 come from a rehearsal in a temporary clone of the Repo: 19 passed and promoted. I added prompts 4.11 to 4.13, up to the report of batch 5. Batch 5 will have two build commands, because 20190608B and 20200120E keep the morphology of their old JSONs (QB6).

#### Answers to prompt 4.11, batch 4 (2026-12-30, Claude Opus 5.6)

**Batch 4 is done.** All 19 hosts were promoted, so there is no host to list. 123 of the 148 hosts are now rebuilt. The commands for batch 5, the last one, are in prompt 4.12. There are no new questions.

| Check | Result |
|---|---|
| Report of batch 4 (commit `548c72eb`) | 19 of 19 passed and promoted; 150 expected changes, none unexpected or missing |
| All 123 committed JSONs against those before the pilot (`5f9bcd4d`) | 1097 of 1097 expected changes, and no other |
| The 19 committed JSONs against the staged ones | Identical |
| Offline tests | 71 pass |
| `check_repo_csvs.py` | Only the known messages, with the seven hosts that moved |

**What changes in batch 5** (172 changes in 18 hosts):

- **All 18** get their new keys, and in 13 reference codes are renamed.
- **The pPXF, CIGALE and Galfit values do not change.** This is the batch where they could have been lost.
- **20191228A:** `SFR_nebular_err` = -998, which marks the SFR as a lower limit (QP52).
- **Empty errors** (`NaN`) go away in 20190102C, 20190711A, 20190714A and 20191001A (QB1).
- **Averaged offsets and offset errors** follow the FRB ellipses: 20190611B, 20201123A (45.0″ to 40.1″) and 20210807D.
- **Literature SDSS magnitudes** of 20190608B and 20211212A, by less than 0.01 mag (QP7).
- **20201124A** gets the FRB position of its FRB JSON; the difference is tiny.

The numbers in prompt 4.12 come from a rehearsal in a temporary clone of the Repo, with the real `$FRB_GDB`: 18 passed and promoted.

#### Answers to prompt 4.13, batch 5 (2026-12-30, Claude Opus 5.6)

**The batches are done, and so is Part 4.** All 18 hosts of batch 5 were promoted, so there is no host to list. 141 of the 148 hosts are rebuilt. The other seven are the hosts that moved, which come next in Part 5. There are no new questions.

| Check | Result |
|---|---|
| Report of batch 5 (commit `d030f6aa`) | 18 of 18 passed and promoted; 172 expected changes, none unexpected or missing |
| All 141 committed JSONs against those before the pilot (`5f9bcd4d`) | 1269 of 1269 expected changes, and no other |
| The 18 committed JSONs against the staged ones | Identical |
| All 141 against `public_hosts.csv`: position, redshift, P(O\|x), their references, and `z_type` | No difference |
| FRB position in the 141 host JSONs against the FRB JSONs | No difference |
| `NaN` in the 141 JSONs | None |
| Offline tests | 71 pass |
| `check_repo_csvs.py` | Only the known messages, with the seven hosts that moved |

The checks against `public_hosts.csv` and the FRB JSONs do not use `build_expected.csv`, so they also test that list.

**pPXF, CIGALE and Galfit values.** In the 24 hosts of the pilot and batch 5, no key of `morphology`, `neb_lines` or `derived` is lost, with two exceptions that were expected:
- the empty errors (`NaN`) of five hosts (QB1);
- `Hgamma` of 20180301A, which went away with the line fluxes of Eftekhari2023 (QP50).

**What is left of the rebuild:** 98 rows of `build_expected.csv`, all for the seven hosts that moved. Three of them stand for the new survey photometry of 20211203C, 20220610A and 20231229A, which cannot be predicted and is read by hand.

You can delete the staging folders in `/mnt/tank/Astronomy/FRBs/staging/`. Next is prompt 5.1.

### Part 5: The hosts that moved

#### Answers to prompt 5.1 (2026-12-30, Claude Opus 5.6)

**The commands are in prompt 5.2.** Six of the seven hosts are simple. For 20231229A there is a question, QB7: please answer it before you run prompt 5.2. I worked on `profx`, and built all seven outside the Repo.

**The four hosts with no photometry** (20171020A, 20221022A, 20240312D, 20250613A). The option is `skip_surveys`. I built them with the network blocked: no call was tried, none has a `photom` section, and all four pass the audit (50 expected changes).

**The three others, with new queries at the new position:**

| Host | Photometry in the JSON now | With a new query | Audit |
|---|---|---|---|
| 20211203C | Surveys: DECaL g, r, z; DELVE g, r, i, z; WISE W3, W4 (limits). Literature: SOAR, VISTA, VLT, WISE W1, W2 | **All bands stay, with the same values.** New: `GALEX_NUV` = 21.46 ± 0.41 | `REVIEW`, 4 entries |
| 20220610A | **Literature only:** VLT/FORS2 g, R; HAWK-I J, Ks | The same. No survey has a source within 1″ | `passed` |
| 20231229A | Pan-STARRS g, r, i, y | Pan-STARRS g, r, i, z, y, all different; new WISE W1 to W4 | `REVIEW`, 36 entries |

- **20211203C moved by only 0.5″,** so the surveys give the same source as before. It is now 0.07″ from the host in DECaL and DELVE, instead of 0.46″.
- **`GALEX_NUV` of 20211203C** is a weak detection (2.6 sigma), 0.6″ from the host. It is new because the old build did not have it. I see no reason to reject it, but it is yours to judge in prompt 5.3.
- **A correction:** this doc said that 20220610A has survey photometry. It does not.

**20231229A: the new Pan-STARRS magnitudes are wrong too.** Pan-STARRS splits this spiral (UGC 1234) into many detections, and none is the whole galaxy:

| Band | JSON now (spot in the disk, 12.3″ away) | New query (detection at the nucleus, 0.3″) |
|---|---|---|
| g | 15.81 | 17.20 |
| r | 15.35 | 16.38 |
| i | 15.15 | 14.54 |
| z | | 14.92 |
| y | 16.66 | 14.91 |

- The paper has r = 14.27 for the galaxy, so the new r is 2 mag too faint.
- The bands do not belong together: r − i = 1.84 is not the colour of a spiral galaxy. The detection covers a different part of the galaxy in each band.
- WISE (W1 = 15.69) is a point-source fit to a galaxy that is much larger than the WISE beam, so it is probably too faint as well.
- `Mstar` comes from the literature (`Leung2025b_CIGALE`), and does not depend on this photometry.

**A trap in the build.** If a survey does not answer the first check, the build only prints a warning, and goes on as if the host were outside the survey. The bands of this survey are then missing. So prompt 5.2 keeps the log of each build and looks for these warnings.

#### Questions

- **QB7. Shall 20231229A have no photometry?** I recommend yes: neither the old nor the new magnitudes describe the galaxy. The same was done in October for M81 (20200120E), where `Survey_match` skips the surveys. If you agree, I also set `Survey_match` of 20231229A in `public_hosts.csv` to `Pan-STARRS:skip,WISE:skip`, so that a later rebuild does not bring the magnitudes back. The r = 14.27 of the paper could be added as literature photometry in Part 7. The alternative is to take the new magnitudes as they are.
>A. I agree (no photometry for 20231229A)

**Done (QB7).** 20231229A is built with `skip_surveys`, and gets no `photom` section.

- **`public_hosts.csv`:** `Survey_match` of 20231229A is now `Pan-STARRS:skip,WISE:skip`. No other cell changed. A later rebuild with survey queries then leaves these two surveys out. SDSS did not answer in my test, so I don't know if it has this galaxy; `skip_surveys` avoids it for now.
- **Prompt 5.2** and `build_batches.csv` have only this option for the host. The audit says `REVIEW`, with 17 entries, because it cannot know that the magnitudes should go. That is right, and prompt 5.3 accepts them by name (`--reviewed`).
- **For Part 7:** r = 14.27 of the paper could be added as literature photometry.

#### Answers to prompt 5.3 (2026-12-31, Claude Opus 5.6)

**I recommend promoting all seven hosts.** No band is lost that should have stayed, and no audit has an unexpected or a missing change. The commands are in prompt 5.4. No question was open from the previous round, and there is no new one.

| Host | Moved by | Photometry, old and new | P(O\|x) | Best offset | Audit | Promote? |
|---|---|---|---|---|---|---|
| 20171020A | 4.6″ | None, none | 0 → 0.9845 | 1108.6″ → 1113.0″ | passed | Yes |
| 20211203C | 0.5″ | All bands the same; new `GALEX_NUV` | new: 0.998 | 0.74″ → 0.60″ | `REVIEW`, 4 entries | Yes, `--reviewed` |
| 20220610A | 0.8″ | The same four literature bands | new: 1.0 | 0.75″ → 0.18″ | passed | Yes |
| 20221022A | 5.8″ | None, none | new: 0.99 | 19.5″ → 21.7″ | passed | Yes |
| 20231229A | 12.3″ | Pan-STARRS g, r, i, y removed (QB7) | new: 0.998 | 18.3″ → 9.3″ | `REVIEW`, 17 entries | Yes, `--reviewed` |
| 20240312D | 0.5″ | None, none | none | 6.9″ → 6.5″ | passed | Yes |
| 20250613A | 0.6″ | None, none | new: 0.999 | 0.41″ → 0.27″ | passed | Yes |

**Band by band:**
- **20211203C:** DECaL g, r, z, DELVE g, r, i, z, WISE W1 to W4, SOAR g, r, i, z, VISTA Y, J, Ks, VLT g, R and E(B-V) all have the same values as before. Two reference codes change from Shannon2024 to Shannon2025.
- **`GALEX_NUV` of 20211203C** = 21.46 ± 0.41 is new. I recommend keeping it: it is 0.6″ from the host, and NUV light is expected from a galaxy that forms 16 Msun per year (Gordon2023). It is a weak detection, 2.6 sigma.
- **20220610A:** VLT g and R, HAWK-I J and Ks, and E(B-V) have the same values. Four reference codes change from Shannon2024 to Shannon2025.
- **20231229A:** the old magnitudes and their E(B-V) go away, as decided.

**Values that depend on the photometry:** none changed. The SFRs and stellar masses of these hosts come from the literature. The offsets change because the positions changed, and were all expected.

**20220610A was built while NOIRLab was down.** Its log says so twice. I accept this build: my test build of 2026-12-30 had NOIRLab and gave the same result, and a direct query then found no survey source within 3″. I tried to repeat that query today, but the server did not answer within a minute.

**Checks:**
- **The build code changed after six of the seven were built** (the upper limits of `prompts_ingest.md`). I built all seven again with today's code, in a temporary clone and with no survey query: each JSON is identical to the one in staging.
- **I ran the commands of prompt 5.4 in that clone.** All seven were promoted, and `check_repo_csvs.py` then lists none of these hosts.
- **The offline build, FRB and host tests that I ran there pass.** The full set is for prompt 6.1.

**Later the same day: 20240312D was already promoted.** Prompt 7.5 of `prompts_ingest.md` (commit `3f04a520`) put its new position into the Repo, together with its stellar mass from Gordon2025. Its older JSON in `moved_20240312D` has no mass, so the audit of prompt 5.4 rejected it, which is right. Nothing is to be built again, and I took this host out of prompt 5.4.

### Part 6: Close the rebuild

#### Answers to prompt 6.1 (2026-12-31, Claude Opus 5.6)

**The rebuild is complete.** All 236 FRB JSONs and all 148 host JSONs agree with the tables, and no key changed that was not expected. One step is left for you, on the laptop: run `reconcile_website.py` there (see (iii)). No question was open, and there is no new one.

I checked commit `c306e77a` in a temporary clone on `profx`, so the steps that you run in parallel cannot have mixed in. It includes the first two changes of `prompts_ingest.md` (20190523A and the masses of Gordon2025).

**(i) Tests and scripts**

| Check | Result |
|---|---|
| Offline tests | 115 pass and 1 failed (fixed, see below). Skipped: those that need `galfit`, `eazy`, `pymc3`, a TNS key or `$FRB_GDB` |
| `test_host_build`, with the surveys and `$FRB_GDB` | Passes, in 6 minutes |
| Not run | `test_finder` and `test_frbsurveys`, which test the survey servers |
| `check_repo_csvs.py` | No old position or redshift is left. It lists four known cases, and none is an error: the photometric redshift of 20190614D is not in `FRBs_base.csv`; 20200120E is 1175″ from its host (M81); one row each of two literature tables has no host |
| `reconcile_website.py` | Ran on `profx` only with the old export of the sheet (see (iii)) |

**The test that failed** is `test_out_path` in `test_build.py`, which was written in prompt 2.2. It needs `$FRB_GDB` to be set, and the tests on GitHub do not set it. I added one line to the test, and it now passes with and without `$FRB_GDB`. The last runs of the GitHub tests, on `data_audit` and on `main`, failed before this work; I did not find out why.

**(ii) The JSONs against the tables**

| Check | Result |
|---|---|
| All 148 host JSONs built again from today's tables and code, with `$FRB_GDB` and the survey photometry of the JSONs | All identical to the committed ones |
| All 236 FRB JSONs built again | All the same; DM_ISM differs by at most 2 parts in 10¹³ |
| FRB JSONs, value by value: position, ellipse axes, redshift, DM, RM, fluence, repeater and references | All agree with `FRBs_base.csv` |
| Host JSONs, value by value: position, redshift, P(O\|x), their references, and the FRB position | All agree with `public_hosts.csv` and `FRBs_base.csv` |
| Valid JSON, without `NaN` | All 384 |

Three small things, for your information. None needs a change:
- **P(O|x) is in both tables for 64 hosts.** Three differ by rounding only: 20231007B, 20231025C and 20231202A.
- **Ten hosts have no P(O|x):** 20181030A, 20181220A, 20181223C, 20190418A, 20190425A, 20190614D, 20210603A, 20240312D, 20240318A and 20241027B.
- **FRB20181112A** has one more reference in its JSON (Day2020) than in `FRBs_base.csv`. The build adds it from `FRB_pulses.csv`.

**(iii) Changed keys, and differences with the sheet**

*Keys that changed without being in `build_expected.csv`: none.* I compared all JSONs with those before the rebuild (`27ae2638`):

| JSONs | Passed | Expected changes | Unexpected | Missing | Reviewed |
|---|---|---|---|---|---|
| 236 FRB | 236 | 742 | 0 | 0 | 0 |
| 148 host | 148 | 1434 | 0 | 0 | 21 (the photometry of 20211203C and 20231229A, prompt 5.3) |

*Differences with the sheet.* **The December export of the sheet is not on `profx`** (its folder is empty). So the committed `reconcile_report.md` is still the one of 2026-12-30, from before the host builds: 228 differences. To see what the rebuild changed, I compared the October export with the Repo of that day and with the Repo now:

- **14 differences are gone:** the offsets of nine hosts, the SFR of 20221027A and 20221029A, and three line fluxes of 20180301A. All 14 are also in the December report.
- **3 are new, and in all three I would keep the Repo value:** the redshifts of 20240119A and 20240229A are photometric (Connor2025), which the October sheet does not say; and `logMstar` of 20220319D is 10.10 in the Repo and 9.93 in the sheet (prompt 7.1).
- **48 values are no longer missing in the Repo,** 47 of them stellar masses. One is newly missing: E(B-V) of 20231229A, on purpose (QB7).

With the December export I therefore expect about 215 differences, and about 400 values that only one side has.

**No difference is waiting for a decision.** All 67 rows of priority 1 and 2 in the report of 2026-12-30 are decided. That includes the two that it marks as `fix repo` (the nebular SFRs of 20121102A and 20200906A): the JSONs have the decided values. In the other rows the Repo value stays, or nothing needs to be done.

**Please run this on the laptop,** to bring the report and its three CSVs up to date:

```bash
cd ~/Astronomy/FRB/FRB
git pull
python3 website/reconcile_website.py
git status --short
git add website/reconcile_report.md website/reconcile_differences.csv website/reconcile_ingest.csv website/reconcile_papers.csv
git commit -m "Sheet comparison after the rebuild"
git push
```

Or wait for prompt 7.7, which runs it again at the end.

**(iv)** The State table in the Context is up to date.

## Logs

### Part 6, prompt 6.1 (2026-12-31, Claude Opus 5.6)

- **Checked** all 384 JSONs of commit `c306e77a`: against those before the rebuild, against the tables, and by building them all again. No unexpected change and no difference.
- **Ran** the offline tests, `test_host_build` and `check_repo_csvs.py`. Ran `reconcile_website.py` with the October export only.
- **Fixed** `test_out_path`, which failed when `$FRB_GDB` is not set.
- **Updated** the State table. **Changed no table, no build code and no JSON.** No question is open: the rebuild is closed.

### Part 5, prompt 5.3 (2026-12-31, Claude Opus 5.6)

- **Read** the seven audit reports and the build logs, and compared every key of the old and the new JSONs. I recommend promoting all seven.
- **Built** the seven hosts again with today's code in a temporary clone: identical to staging. Rehearsed the promote there.
- **Wrote** prompt 5.4, with the promote commands.
- **Changed no table, no code and no JSON.** No question is open.

### Part 7 moved (2026-12-30, Claude Opus 5.6)

- **Moved** prompts 7.1 to 7.7 to `website/prompts_ingest.md`. This doc now ends with Part 6.
- **Updated** the names of the two docs in `prompts_differences.md`.

### Part 5, prompt 5.1 (2026-12-30, Claude Opus 5.6)

- **Built** all seven moved hosts outside the Repo: four with `skip_surveys` and the network blocked, three with new survey queries. Five pass the audit; 20211203C and 20231229A need a review, as planned.
- **Found** that Pan-STARRS has no usable magnitudes for 20231229A (QB7), that 20220610A has no survey photometry, and that the build skips a survey that does not answer.
- **Wrote** the commands of prompt 5.2.
- **After the answer to QB7 (no photometry for 20231229A):** set its `Survey_match` in `public_hosts.csv`, and updated prompt 5.2.
- **Changed no code and no JSON.** No question is open.

### Part 4, prompt 4.13, batch 5 (2026-12-30, Claude Opus 5.6)

- **Checked** the 141 committed host JSONs of Part 4 against `build_expected.csv` (1269 of 1269 changes, and no other), and against `public_hosts.csv` and the FRB JSONs (no difference).
- **Ran** the offline tests (71 pass) and `check_repo_csvs.py` (only known messages).
- **Part 4 is done.** The seven hosts that moved are left (Part 5). Updated the State table.
- **Changed no table, no code and no JSON.** No question is open.

### Part 4, prompt 4.11, batch 4 (2026-12-30, Claude Opus 5.6)

- **Checked** the 123 committed host JSONs of the pilot and batches 1 to 4 against `build_expected.csv`: 1097 of 1097 changes, and no other.
- **Ran** the offline tests (71 pass) and `check_repo_csvs.py` (only known messages).
- **Wrote** the commands of batch 5 in prompt 4.12, after a rehearsal in a temporary clone with the real `$FRB_GDB`. Updated the State table.
- **Changed no table, no code and no JSON.** No question is open.

### Part 4, prompt 4.9, batch 3 (2026-12-30, Claude Opus 5.6)

- **Checked** the 104 committed host JSONs of the pilot and batches 1 to 3 against `build_expected.csv`: 947 of 947 changes, and no other.
- **Ran** the offline tests (71 pass) and `check_repo_csvs.py` (only known messages).
- **Wrote** the commands of batch 4 in prompt 4.10, after a rehearsal in a temporary clone. Added prompts 4.11 to 4.13, and updated the State table.
- **Changed no table, no code and no JSON.** No question is open.

### Part 4, prompt 4.7, batch 2 (2026-12-30, Claude Opus 5.6)

- **Checked** the 74 committed host JSONs of the pilot and batches 1 and 2 against `build_expected.csv`: 592 of 592 changes, and no other.
- **Ran** the offline tests (71 pass) and `check_repo_csvs.py` (only known messages).
- **Wrote** the commands of batch 3 in prompt 4.8, after a rehearsal in a temporary clone. Added prompts 4.9 and 4.10, and updated the State table.
- **Changed no table, no code and no JSON.** No question is open.

### Part 4, prompt 4.5, batch 1 (2026-12-30, Claude Opus 5.6)

- **Checked** the 41 committed host JSONs of the pilot and batch 1 against `build_expected.csv`: 322 of 322 changes, and no other.
- **Ran** the offline tests (71 pass) and `check_repo_csvs.py` (only known messages).
- **Wrote** the commands of batch 2 in prompt 4.6, after a rehearsal in a temporary clone. Added prompts 4.7 and 4.8, and updated the State table.
- **Changed no table, no code and no JSON.** No question is open.

### Part 4, prompt 4.3 (2026-12-30, Claude Opus 5.6)

- **Read** the report of the pilot: 6 of 6 passed, 102 expected changes, none unexpected or missing.
- **Wrote** the commands of prompt 4.4: promote the pilot; build, audit and promote batch 1.
- **Rehearsed** them in a temporary clone, and batches 2 to 5 too: all JSONs pass.
- **Changed** `test_keep_photom`, which would have failed after batch 2.
- **Changed no table, no build code and no JSON; promoted nothing.** No question is open.

### Part 4, answer to QB6 (2026-12-30, Claude Opus 5.6)

- **Added** the option `keep_morphology` to `build_hosts.py` (and to the help of `frb_build`), with a test.
- **Compared** the fits of `mannings2024/all_final_models` on Google Drive with the JSONs: other fits, not the missing files.
- **Updated** prompt 4.2 (six hosts), `build_batches.csv` and `check_gdb.py`.
- **Rehearsed** the pilot and the two hosts of batch 5 in a temporary folder: all eight pass the audit.
- **Changed no table and no JSON.** No question is open.

### Part 4, prompt 4.1 (2026-12-30, Claude Opus 5.6)

- **Worked on `profx`,** with the real `$FRB_GDB` (reading only).
- **Looked for** the three missing Galfit files on all disks of `profx` and in the home backup: not found.
- **Found** that the CIGALE file of 20190614D has another name than the build looks for. Prompt 4.2 makes a copy.
- **Wrote** the commands of prompt 4.2, and `website/check_gdb.py`, which checks the files of a batch. Updated four notes in `build_batches.csv`.
- **Rehearsed** the pilot (5 hosts) and batch 5 (16 hosts) in a temporary folder: all pass the audit. The 70 offline tests and `test_host_build` pass.
- **Changed no table, no code in `frb/` and no JSON.** One question (QB6) is open.

### Part 3, prompt 3.5 (2026-12-30, Claude Opus 5.6)

- **Wrote** `website/build_batches.csv`: a pilot of 6 hosts, five batches of 18 to 35, and the 7 hosts that moved.
- **Listed** the files and folders of `$FRB_GDB` that the pilot and batch 5 need. Four folders have a reference that was renamed.
- **Built** 145 hosts outside the Repo with the options in the CSV and stand-in product files: the build looks for exactly the listed files.
- **Found**, in the October notes, that three hosts have no Galfit file on `profx`.
- **After the answer to QB5** (find the Galfit files, no new option): removed `keep_morphology` from the CSV. Looked for the three files on the laptop, in git and on Google Drive: not found, only other fits of the same hosts.
- **Changed no table, no code and no JSON.** No question is open.

### Part 3, prompt 3.4 (2026-12-30, Claude Opus 5.6)

- **Built** 146 of the 148 hosts outside the Repo, with an empty `$FRB_GDB` and the network blocked: 122 with the build as it is, 24 with one or two options switched off. 20211203C and 20220610A need a query.
- **Audited** them with `--no-gdb`: 144 passed, no unexpected change. The two others are explained in the answers.
- **Compared** the survey magnitudes with the committed ones: all 809 are identical.
- **Changed no table, no code and no JSON**, and `build_expected.csv` needs no update. No question is open.

### Part 3, prompt 3.3 (2026-12-30, Claude Opus 5.6)

- **Changed** `build_hosts.py` (writes `coord_ref`, and stops if it is missing) and `frbgalaxy.py` (writes and reads the key). Extended the tests and `docs/frbhost_class.rst`.
- **Checked** that the eight hosts with an HST position have `Mannings2021` as reference.
- **Built** the 148 hosts outside the Repo: only `coord_ref` is new, and 1364 of the 1367 expected changes are there. The other three need survey queries (Part 5).
- **Ran** the offline tests: 70 pass.
- **Changed no table and no JSON.** No question is open.

### Part 3, prompt 3.2 (2026-12-30, Claude Opus 5.6)

- **Changed** `build_hosts.py` (redshift with `z_type`, `z_ref` and `z_err`; no `NaN`), `defs.py` (`valid_z`) and `frbgalaxy.py` (`z_err` is `None` if there is none). Added tests, and updated `docs/frbhost_class.rst`.
- **Built** the 148 hosts outside the Repo: all changes of prompt 3.2 in `build_expected.csv` are there, and nothing else changed.
- **Checked**, in a temporary copy with these JSONs, that the code that reads them accepts a host without a redshift.
- **Ran** the offline tests: 69 pass.
- **Changed no table and no JSON.** No question is open.

### Part 3, prompt 3.1 (2026-12-30, Claude Opus 5.6)

- **Changed** `build_hosts.py` (writes `P_Ox_ref`, and stops if it is missing) and `defs.py` (`P_Ox_ref` replaces `PATH_Ref`). Added two tests, extended one, and added a note in `docs/frbhost_class.rst`.
- **Built** the 148 hosts outside the Repo: the only change from the old code is `P_Ox_ref` in 138 hosts, as expected.
- **Ran** the offline tests: 65 pass.
- **Changed no table and no JSON.** No question is open.

### Part 2, prompt 2.5 (2026-12-30, Claude Opus 5.6)

- **Checked** the 236 committed FRB JSONs against `build_expected.csv` (742 of 742) and against `FRBs_base.csv` (no difference).
- **Ran** the offline tests (63 pass), `prompts/check_repo_csvs.py` (no FRB JSON listed) and `reconcile_website.py` (228 differences, as before).
- **Corrected** a line of the report of `reconcile_website.py`: the old FRB positions are in five host JSONs, not in the FRB JSONs.
- **Updated** the State section of this doc. Changed no table and no JSON. No question is open.

### Part 2, prompt 2.3 (2026-12-30, Claude Opus 5.6)

- **Wrote** the commands of prompt 2.4: build, audit, promote, commit.
- **Ran** them in a temporary clone of the Repo, up to the commit: 236 JSONs built, passed and promoted.
- **Corrected** the answers to prompt 2.2: the command `frb_build` needs `$FRB_GDB` to be set, to any value.
- **Changed no table, no code and no JSON.** No question is open.

### Part 2, prompt 2.2 (2026-12-30, Claude Opus 5.6)

- **Built** all 236 FRB JSONs into a staging folder outside the Repo, with the network blocked and without `$FRB_GDB`.
- **Audited** them: 236 passed, 742 expected changes, none unexpected or missing.
- **Rehearsed** the promote step in a temporary clone: 236 copied, the 62 offline tests pass, and `check_repo_csvs.py` lists no FRB JSON.
- **After the answer to QB4 (yes):** added the option `--out_path` to `frb_build` (`frb/scripts/build.py`), with a test and a line in `docs/scripts.rst`. The 63 offline tests pass.
- **Changed no table and no JSON.** No question is open.

### Part 2, prompt 2.1 (2026-12-30, Claude Opus 5.6)

- **Changed** `build_frbs.py` and `frb.py`, which now write and read `coord_ref`, `DM_ref` and `RM_ref`, and the page `docs/frb_class.rst`.
- **Added** six tests. The 62 offline tests pass (without `test_host_build`).
- **Audited** a trial build of eight FRBs outside the Repo: all pass.
- **Changed no table and no JSON.** No question is open.

### Part 1, prompt 1.4 (2026-12-30, Claude Opus 5.6)

- **Read** the answer to QB3 (no physical offset from a photometric redshift), and recorded it in prompt 3.2 and in a comment of `build_expected.py`. The CSV did not change.
- **Wrote** `website/build_audit.py`: audit, report and promote.
- **Tested** it on the ten Priority 1 JSONs, on trial builds of all 384 JSONs, on 16 damaged files and 3 controls, and the promote step in a temporary clone.
- **Changed no table, no code in `frb/` and no JSON; promoted nothing.** No question is open.

### Part 1, prompt 1.3 (2026-12-30, Claude Opus 5.6)

- **Wrote** `website/build_expected.py` and `website/build_expected.csv` (2109 changes: 742 in 236 FRB JSONs, 1367 in 148 host JSONs). The new values come from the tables, not from the build code.
- **Checked** the CSV against a trial build of all 384 JSONs outside the Repo: the 942 changes that today's code can make agree, 1166 wait for the code of prompts 2.1 to 3.3, and one is a survey query.
- **Changed no table, no code in `frb/` and no JSON.** One question (QB3) is open.

### Part 1, prompt 1.2 (2026-12-30, Claude Opus 5.6)

- **Read** the answer to QB1 (yes: leave missing values out), and added it to prompt 3.2.
- **Changed** one cell of `FRBs_base.csv`: P(O|x) of 20250613A, 0.954 to 0.999. A comparison of all cells shows no other change.
- **Ran** `prompts/check_repo_csvs.py` (one message fewer), the offline tests (56 pass) and `reconcile_website.py` (228 differences, as before).
- **Changed** `Bhandari+2020` to `Bhandari2020b` for 20191001A in `FRB_pulses.csv`, after the answer to QB2 (yes).
- **Changed no code and no JSON.** No question is open.

### Part 1, prompt 1.1 (2026-12-30, Claude Opus 5.6)

- **Baseline:** commit `27ae2638`. The two prompt docs had uncommitted edits; data and code had none.
- **Ran** the offline tests (56 pass), `prompts/check_repo_csvs.py` and `reconcile_website.py` (228 differences, as before).
- **Checked** the 146 rows of `reconcile_decisions.csv` against the tables: only P(O|x) of 20250613A in `FRBs_base.csv` is not applied.
- **Built** 236 FRB and 146 host JSONs in a temporary folder, without network and `$FRB_GDB`, and compared them with the committed ones.
- **Changed no data, no code and no JSON.** One question (QB1) is open.

### Creation of this doc (2026-12-30, Claude Fable 5.2)

- **Written** in prompt 8c of `prompts_differences.md`. It takes over prompt 9 of `Even more Priority 2` and the four `Missing data` prompts of that doc.
- **Recorded** the answers to QP53 (the rebuild comes before the missing data) and QP54 (the four moved hosts with no photometry are built without a survey query) in the Context and in Part 5.
- **Nothing in it is executed yet.** The scripts `build_expected.py` and `build_audit.py`, and the files `build_expected.csv` and `build_batches.csv`, do not exist until Part 1 and prompt 3.5.
