# Resolve the Differences between the FRB Repo and the Sheet

## Goals

The comparison of the FRB Repo with the Italian spreadsheet is done (see `prompts_compare.md`). This doc covers the next stage:

1. Settle the differences where the Repo may need to change (Priority 1 and Priority 2), by checking the literature.
2. Fill in data that the sheet has and the Repo lacks, for the hosts that are already in the Repo.

Claude checks and recommends. A human makes each final decision.

## Context

### What was done before

- **Linking:** the columns of the sheet were mapped to the Repo, and the reference codes of the two sides were reconciled. The Repo adopted the sheet's codes with four-digit years. Nine pairs were kept as a crosswalk and not renamed (for example Repo `Leung+2025` = sheet `CHIME2025`).
- **Comparison (2026-12-28):** 147 FRBs that are in both the December sheet export and `public_hosts.csv` were compared in 18 quantities. 1448 values agree and 271 differ; 414 values are only in the sheet and 31 only in the Repo.
- **No paper was opened.** Every cause and recommendation so far comes from the two data sets, the sheet notes and the Repo history.
- **Nothing was changed** in the Repo data or in the sheet as a result of the comparison.

### Products, all in `website/`

| File | Content |
|---|---|
| `reconcile_report.md` | What was compared and found. Read this first |
| `reconcile_differences.csv` | 271 differences: `priority`, values and references of both sides, `likely_cause`, `recommendation`, `confidence`, `fix_where`, `reason`, and `verdict`, `decision`, `decided_by`, `note` copied from the decisions file |
| `reconcile_decisions.csv` | 146 rows: one per Priority 1 and Priority 2 difference (102), 23 more Marnoch2026 hosts added in Priority 2, prompt 2c, the redshift of 20240119A (QP25), 11 FRB positions and ellipses (QP40, QP41), and nine DMs (QP45, QP47): the checks against the papers and the decisions. Filled in by hand; the script only reads it (added by Setup, prompt 1) |
| `reconcile_ingest.csv` | 445 values that only one side has, with a `suggested_action` |
| `reconcile_papers.csv` | 80 papers: DOI or link, how many open rows each settles, the PDF name to use, `have_pdf` |
| `reconcile_website.py`, `reconcile_lib/` | The script that writes the four files above, and its modules |
| `prompts_build.md` | The prompts for the rebuild of the JSONs (added by prompt 8c) |
| `prompts_ingest.md` | The prompts for the missing data (split off from `prompts_build.md`) |
| `link_sheet_and_repo.md`, `link_sheet_and_repo.csv`, `link_sheet_refs.csv` | The mapping. The `.md` has the state of 2027-01-01 (Wrap-up) |
| `reconcile_summary.md` | What changed in the Repo, what is open, and the sheet cells that look wrong (Wrap-up) |

The script and its modules were moved from `prompts/` to `website/` after they were written. Setup, prompt 1 corrected their paths.

**Warning:** running `reconcile_website.py` rewrites the report and the three CSVs `reconcile_differences.csv`, `reconcile_ingest.csv` and `reconcile_papers.csv`, so anything typed into them is lost. Checks and decisions go in `reconcile_decisions.csv`, which the script never writes.

### The priorities

| Priority | Meaning | Rows | In this doc |
|---|---|---|---|
| 1 | The Repo should change | 7 | Yes |
| 2 | Open: a paper or a check is needed | 95 | Yes |
| 3 | The sheet is the side that is off | 26 | No |
| 4 | Nothing to do | 143 | No |

**Priority 1 (7 rows):**
- z of 20240203C, 20240312D and 20240525A: the sheet has one more digit (Gordon2025).
- P_host of 20230718A: the Repo has 0, the sheet 0.940 (Glowacki2024).
- RM of 20220319D: the Repo has 59, the sheet 59.9 (Sherman2024).
- Nebular SFR of 20121102A and 20200906A: the Repo value uses a negative A_V, because `build_hosts.py` calls `calc_nebular_AV` without `min_AV=0`.

**Priority 2 (95 rows) by quantity:** FRB ellipse 22, P_host 15, host position 12, DM 12, FRB position 8, z 8, line fluxes 7, RM 4, E(B-V) 3, SFR from the SED 2, nebular SFR 2.

**Sheet-only values (414) by suggested action:** ingest from paper 258, find the source first 91, none 35 (E(B-V), which the build fills), ingest from a Repo table 30 (M* of the DSA hosts).

### Decisions already made

- **The Repo takes over** as the source for the website. Repo changes take precedence; sheet-side errors are information only, and Xavier cannot write to the sheet.
- **Neither side is the gold standard.** Each case is decided on its merits.
- **M*, SFR and Z_gas:** the Repo wins where it has a value. Sheet-only values are candidates to ingest.
- **Not compared, and not part of this work:** magnitudes, `Semiaxis_a/b`, `PosAngle`, `err_RA/Dec`, literature offsets, `DM_MW`, `DM_halo`, `err_z`, the flag columns, and all errors.
- **Deferred (answers to QC15 and QC19):** no Priority 1 change is applied until the literature has been checked. The 25 FRBs that are only in the sheet wait until the differences and the missing data are done.
- **Host JSONs:** Xavier will rebuild them without querying the surveys again. The survey photometry is kept with the option `keep_photom` of the host build (QP5; this replaces QL20 in `prompts_compare.md`).

### Papers

- **PDFs:** Xavier downloads them to `~/Astronomy/FRB/website/papers/`, named as in the `pdf` column of `reconcile_papers.csv` (for example `Shannon2025.pdf`). More will be added over time.
- **There on 2026-12-29:** Bannister2019, Bhandari2020a, Bhandari2022, Bhardwaj2024, CHIME2025, Connor2025 (arXiv v2), Day2021, Dial2026, Dong2026, Glowacki2024, Gordon2023, Gordon2025, Heintz2020, Ibik2024, Koss2022, Marnoch2026, McKinven2025, Muller2026, Pastor-Marazuela2026, Rajwade2022, Rajwade2024, Ryder2023, Scott2025, Shannon2025, Sharma2024, Sherman2024, Tendulkar2017.
- **A row is settled only from a paper that Claude has read.** If the PDF is missing, the row stays open and the PDF is listed as needed.
- **The Repo lists references per FRB or per host, not per number.** So a Repo value may come from any paper in its list, or from the Repo's own analysis (PATH runs, pPXF, Galfit, CIGALE).

### Machine and rules

- **Laptop:** the Repo is at `~/Astronomy/FRB/FRB` (branch `web_page_reconcile`), the sheet exports at `~/Astronomy/FRB/website/2026Dec28/` and `2026Oct23/`. Plain `python3` runs the scripts. `$FRB_GDB` and `/mnt/tank` are only on `profx`, so hosts cannot be rebuilt on the laptop.
- **Git:** Xavier runs all git write commands (branch, add, commit, push). Claude may run read-only git and `gh` commands, and opens the PR with `gh` only when asked.
- **Data changes:** Claude edits Repo data (`FRBs_base.csv`, `public_hosts.csv`, literature tables) only in a prompt that says so, and only for rows that have a decision.

## Prompts

Each prompt ends with "Log your work": answers and questions go in the matching `Q&A` section, and a short entry in `Logs`.

### Setup

1. Read the Goals and Context above, and `website/reconcile_report.md`. Then:
(i) create `website/reconcile_decisions.csv`, the file where checks and decisions are recorded, with one row per Priority 1 and Priority 2 difference and the columns you propose (at least: `id`, `paper_checked`, `where_in_paper`, `paper_value`, `verdict`, `proposed_change`, `decision`, `decided_by`, `note`);
(ii) change `reconcile_website.py` so that it reads this file and never overwrites it;
(iii) correct the paths in the script, its modules and the report now that they live in `website/`;
(iv) list which PDFs each later prompt in this doc needs, and which of those are missing from `~/Astronomy/FRB/website/papers/`.
Put questions in `Q&A/Setup`.
Use Fable. Log your work.

2. I have answered the first set of questions in the Q&A/Setup section.
Please read those and see if you have any additional ones.  If not, I will
move on to Priority 1.
Use Fable. Log your work.

### Priority 1

1. Check the five Priority 1 rows that rest on a paper: z of 20240203C, 20240312D and 20240525A (Gordon2025), P_host of 20230718A (Glowacki2024), and RM of 20220319D (Sherman2024). Read the PDFs, record what each paper gives and where (table, section), and give a verdict for each row in `website/reconcile_decisions.csv`. Do not change any Repo data.
Use Opus. Log your work.

1b. I agree to keep the sheet for all 5 rows examined in prompt 1.
Please update the decisions file with the appropriate verdicts.
Use my initials "JXP" for the decided_by column.
Use Opus. Log your work.

2. Examine the nebular SFR of 20121102A and 20200906A. Explain how `build_hosts.py` arrives at a negative A_V, what `old_build_hosts.py` did, and which other hosts would change if `min_AV=0` were set. Propose the fix but do not apply it. Also look at the line fluxes of 20121102A, which carry a hard-coded A_V of 2.42.
Use Opus. Log your work.

2b. I have read your analysis and have then answered the questions you 
posed in `Q&A/Priority 1`.  Read my responses.  Then update the decisions
file with the appropriate verdicts and use my initials "JXP" for
the decided_by column.
Use Opus. Log your work.

3. I have filled in my decisions for Priority 1 in `website/reconcile_decisions.csv`. Apply the changes that I approved, and tell me what I need to rebuild on `profx`.
Use Opus. Log your work.

4. Instead of my answering QL20, let us consider another option for handling
the survey data.  Is it possible to keep the `photom` data as in the JSON file,
update any values from the Literature tables, and otherwise proceed as normal?
Consider this and discuss with me in the `Q&A/Priority 1` section.
Use Opus. Log your work.

5. Ok, read my answers to your last round of questions and modify the code. 
I will then rebuild the Priority 1 hosts on `profx`.
Paste the commands I need to execute on `profx` in prompt #6 below
Use Opus. Log your work.

6. **On profx**

First commit and push the changes on the laptop. Then, on `profx`:

```bash
# (a) Setup: go to the FRB repo there, and get the branch
cd <FRB repo on profx>
conda activate astro
git checkout web_page_reconcile
git pull
export FRB_GDB=/mnt/tank/Astronomy/Galaxy_DB/

# (b) Tests. The first needs no network; the second is a full host build with survey queries
pytest frb/tests/test_build.py -k keep_photom
pytest frb/tests/test_build.py -k host_build

# (c) The four FRB JSONs (before the hosts)
frb_build FRBs --frb FRB20240203C,FRB20240312D,FRB20240525A,FRB20220319D

# (d) The six host JSONs, without survey queries. The dry run must list 6 hosts,
#     with no warning about $FRB_GDB or about where frb is imported from
HOSTS=20121102A,20200906A,20230718A,20240203C,20240312D,20240525A
python prompts/rebuild_pr_hosts.py --hosts $HOSTS --keep-photom --dry-run
python prompts/rebuild_pr_hosts.py --hosts $HOSTS --keep-photom --report rebuild_report_priority1.md

# (e) Check
cat rebuild_report_priority1.md
git status --short
python - <<'EOF'
import json
for n in ['20121102A', '20200906A', '20230718A', '20240203C', '20240312D', '20240525A']:
    d = json.load(open(f'frb/data/Galaxies/{n}/FRB{n}_host.json'))
    x = d.get('derived', {})
    print(n, 'z', d['redshift']['z'], '| AV', x.get('AV_nebular'), '| SFR', x.get('SFR_nebular'),
          '| P_Ox', d.get('path', {}).get('P_Ox'), '| photom', len(d.get('photom', {})))
print('RM', json.load(open('frb/data/FRBs/FRB20220319D.json'))['RM']['value'])
EOF
```

Expected from the check in (e):

| Host | z | AV | SFR | P_Ox | photom |
|---|---|---|---|---|---|
| 20121102A | 0.19273 | 0 | 0.1466 | 1.0 | 51 |
| 20200906A | 0.3688 | None | 1.603 | 1.0 | 117 |
| 20230718A | 0.0359 | None | None | 0.94 | 21 |
| 20240203C | 0.2426 | None | None | None | 0 |
| 20240312D | 0.0495 | None | None | None | 0 |
| 20240525A | 0.3266 | None | None | None | 0 |

The last line must be `RM 59.9`. In the report, only 20200906A should have flags: `lost_neb_lines` (Hbeta) and `lost_derived` (AV_nebular). Any `lost_bands` or `lost_morphology` is a problem: do not commit that host, and send me the report.

If all is well, commit the 4 FRB JSONs and the 6 host JSONs (not the report), and push.

7. All but `20200906A` worked.  That needs a fix of some sort.  
It failed on a bad key.  Please see if you can figure out why 
Use Opus.  Log your work.

### Priority 2

Work through one quantity at a time. In each prompt: read the PDFs that are available, record the paper value and its location in `website/reconcile_decisions.csv`, give a verdict (`keep repo`, `keep sheet`, `neither`, or `still open` with the PDF that is needed), and change no Repo data.

1. **P_host, part 1 (11 rows).** Read Marnoch2026. Describe how its P_host values were derived (PATH version, priors, P(U), candidate catalogue, FRB localisation used), and compare its values with the sheet for the 11 hosts.
Use Opus. Log your work.

2. **P_host, part 2.** Reconstruct where the Repo's `P_Ox` comes from for the same 11 hosts and for the four other open P_host rows (20190523A, 20201123A, 20240310A, 20250613A): the PATH tables in the Repo, the priors, and the papers in each host's list. Then recommend, host by host, which value the website should show.
Use Opus. Log your work.

2b. **Adopt Marnoch2026** I have decided to adopt the Marnoch2026 P(O|x) values.  
Please update the decisions file with the appropriate verdicts.
Use my initials "JXP" for the decided_by column.
Let me know if there are other `P_host` values to reconcile.
I have downloaded the additional PDF files requested for QP12 (and answered QP10 and QP11).
Also note that we wish to track the Reference of the `P(O|x)` value in the 
JSON host files.  If this is an issue, discuss it with me in the `Q&A/Priority 2` section.
Use Opus. Log your work.

2c. **Update public_hosts.csv** Read my answers to QP13-QP16 and act accordingly.
Use Opus. Log your work.

2d. **Closing out P(O|x) for now**  I have answered Q17.  
Read my answer and act accordingly.  We will then move on to redshifts.
Let me know which papers need to be downloaded for that prompt.
Use Opus. Log your work.

3. **Redshifts (8 rows).** Check each against the papers of both sides. Two of them (20220610A, 20231230D) changed in the Repo on 2026-12-23 (commit a7773e2e); find out why.
For 20250316A, use Dong2026.  For M81, I suspect there isn't a well defined
redshift at the differences we see.
Use Opus. Log your work.

3b. I have read your analysis and answered the questions you posed.  I wish for
you to update the decisions file and any others.  
I also wish to now track the origin of the redshifts for these and the other
hosts in the `public_hosts.csv` file.  Similar to `P(O|x)`.
Discuss that with me in the `Q&A/Priority 2` section before proceeding.
Use Opus. Log your work.

3c. I have read your newest analysis and answered the questions you posed
in `Q&A/Priority 2`.  
I have also downloaded several of the papers with the most redshifts
you were missing.  Check those.  Then modify `public_hosts.csv`.
If any issues arise, continue the discussion in the Q&A.
Use Opus. Log your work.

### Priority 2 continues

4. **Host positions (12 rows).** These are the shifts above 0.5″ that are not sheet typos, including 20231229A (12″), 20221022A (6.8″), 20181030A (4.6″) and 20171020A (4.6″). For each, find the position in the papers, and say whether the difference matters for the offset and for P_host.
If I am missing papers that are needed for this step, let me know and I will grab them.
Use Opus. Log your work.

4b. I have read your analysis and answered the questions QP27-QP30 you posed.  Please
read my responses and act accordingly.
Then make updates to the file `public_hosts.csv`.
Similar to what we did for `P(O|x)` and redshifts, we wish to include a reference
for the host positions.  We willadd those, using `ref_coords` from the sheet when
sensible.  Before doing so, discuss with me what you will do.
Use Opus. Log your work.

4c. I have read your analysis and answered the questions QP31-QP34 you posed.  
Please make the updates to `public_hosts.csv` including the references.
Also, update the coords in the literature tables now, i.e. before prompt 9
Use Opus. Log your work.

5. **FRB positions and ellipses, ASKAP (15 rows).** Use Shannon2025, Scott2025, Day2021 and the other papers listed for these rows. For each ellipse say what the paper gives: statistical and systematic parts, confidence level, and the convention for the position angle.
Let me know if you need more PDFs downloaded.
Use Opus. Log your work.

5b. I have read your analysis and answered the questions QP35-QP37 you posed.  
Please proceed to update the ASKAP host coords as we agreed upon.
Also add a new reference column for the FRB coords to the `FRBs_base.csv` file.  If you have any questions, please ask.
Use Opus. Log your work.

6. **FRB positions and ellipses, other telescopes (15 rows).** CHIME, DSA, EVN, MeerKAT and VLA. Include the two CHIME FRBs whose position angles look exchanged (20231025B, 20231025C) and the Dong2026 FRBs whose Repo positions are rounded to whole seconds.
Let me know if you need more PDFs downloaded.
Use Opus. Log your work.

6b. I have read your analysis and answered the questions QP39-QP42 you posed.  
Please proceed to update the FRB coords. 
If you need to update any of the coordinate references, do this too.
Use Opus. Log your work.

### Even more Priority 2

For prompts from this section, put reports and questions in a new 
`Q&A/More Priority 2` section. 

7. **DM and RM (16 rows).** For each, say which paper gives which value, and whether the two are different measurements (for example a structure-maximising DM, or the RM of a repeater at another epoch). Recommend which one the website should show.
Let me know if you need me to download any additional PDFs.
Use Opus. Log your work.

7b. I have read your analysis and answered the questions QP43-QP46 you posed.  
Please proceed to update the DM and RM values and add the columns `DM_ref` and `RM_ref` to `FRBs_base.csv`.  
Use Opus. Log your work.

7c. I have read your analysis and answered the questions QP47-QP48 you posed.  
Make those additional updates.
Use Opus. Log your work.

8. **Line fluxes, SFR and E(B-V) (14 rows).** Line fluxes of 20180301A and 20201124A; SFR from the SED of 20221027A and 20221029A (both cite Sharma2024); nebular SFR of 20180301A and 20191228A; and E(B-V) of 20220912A, 20240310A and 20221027A, which needs a new IRSA query at the host position, not a paper.
Let me know if you need me to download any additional PDFs.
Use Opus. Log your work.

8b. I have read your analysis and answered the questions QP49-QP52 you posed.  
Please proceed to update the line fluxes as we discussed and add the new
literature file.
Use Opus. Log your work.

8c. Instead of executing prompt 9 in this doc, please create a new prompt
doc named `prompts_build+ingest.md`.  Have it break apart the ingestion process
into smaller steps, and have each step be a prompt.  
It should include all of prompt 9 and also the missing data prompts from
this doc.
I am concerned with the build that we will accidentally overwrite the wrong
part of the files.  Be sure to have us move slowly and with checks.
Deprecate or remove these prompts from this doc.
Use Fable for this step
Log you work.

9. **Moved (prompt 8c).** This prompt is now Parts 1 to 6 of `website/prompts_build.md`, in smaller steps. Do not execute it from here.

### Missing data

**Moved (prompt 8c).** The four prompts of this section are now prompts 7.1 to 7.7 of `website/prompts_ingest.md`. Do not execute them from here.

### Wrap-up

Run this after `website/prompts_build.md` and `website/prompts_ingest.md` are done.

1. Update `website/link_sheet_and_repo.md` to the current state, and write a short summary of what changed in the Repo, what remains open, and the list of sheet-side errors for Tarraneh and Matteo.
Use Fable. Log your work.

2. Now is a good time to make sure all of the References are properly provided
in the Repo.  I suppose we should keep using `all_refs.csv`.
Please make a pass and be sure that it is up to date, including all
of the new references that came from the sheet.
Use Opus. Log your work.

## Q&A

### Setup

#### Answers to prompt 1 (2026-12-28, Claude Fable 5.2)

**(i) The decisions file.** `website/reconcile_decisions.csv` has 102 rows (7 Priority 1, 95 Priority 2) and these columns:

| Column | Filled by | Content |
|---|---|---|
| `id`, `priority`, `FRB`, `quantity` | script, once | The row, as in `reconcile_differences.csv` |
| `prompt` | script, once | The prompt of this doc that handles the row: `P1.1`, `P1.2`, `P2.1` to `P2.8`. The 11 Marnoch2026 rows have `P2.1 P2.2` |
| `sheet_value`, `sheet_ref`, `repo_value`, `repo_ref` | script, once | The two sides on the day the file was made |
| `pdfs` | script, once | PDF names of the papers that either side cites for the row |
| `paper_checked` | Claude | The paper(s) that were read for the row |
| `where_in_paper` | Claude | Table, section or page |
| `paper_value` | Claude | What the paper gives |
| `verdict` | Claude | `keep repo`, `keep sheet`, `neither`, or `still open` |
| `proposed_change` | Claude | The exact change to the Repo, or `none` |
| `decision`, `decided_by` | Xavier | See QS1 |
| `note` | both | Anything else |

**(ii) The script.** `reconcile_website.py` now reads this file and has no code path that rewrites it.
- **Copied on each run:** `verdict`, `decision`, `decided_by` and `note` go into `reconcile_differences.csv`.
- **New report section "Checks and decisions":** it counts the rows with a paper checked, a verdict and a decision. It also lists three kinds of mismatch: Priority 1 or 2 rows that are missing from the file, rows of the file that are no longer a difference, and rows whose sheet or Repo value changed after the file was made.
- **A blank file** is written only by `python3 website/reconcile_website.py --new-decisions`, which refuses if the file exists.
- **Tested:** I filled in test rows, ran the script and `--new-decisions`, confirmed that the file's checksum did not change and that the values reached the CSV and the report, then restored the blank file.

**(iii) Paths.** Corrected in the docstring and report text of `reconcile_website.py`, in `reconcile_lib/common.py` and in `reconcile_lib/README.md`.
- **The output folder** is now the folder of the script. The Repo root was already found correctly.
- **Left alone:** the mentions of `prompts/add_frbs.md` (that file is still in `prompts/`) and the logs in `prompts_compare.md`, which record where the files were at the time.
- **Same results:** a new run gives the same 271 differences and 445 one-sided values. `reconcile_papers.csv` changed only in `have_pdf`, which is now `yes` for the eight PDFs.

**(iv) PDFs per prompt.** 81 PDFs are cited for the rows of all prompts; 8 are there and 73 are missing. The report has this table and renews it on each run. The lists are upper limits: the Repo lists references per host, so some of these papers will not hold the number.

| Prompt | Rows | Ready? | PDFs missing |
|---|---|---|---|
| Priority 1, 1 | 5 | **Yes.** Gordon2025, Glowacki2024 and Sherman2024 are there | Law2024 and Ravi2023a are in the Repo list for 20220319D, probably not needed |
| Priority 1, 2 | 2 | **Yes.** It is a code question | Tendulkar2017 and Bhandari2022 would give the published line fluxes and SFRs |
| Priority 2, 1 | 11 | **Yes.** Marnoch2026 is there | none |
| Priority 2, 2 | 15 | Partly: the PATH tables are in the Repo | Bhandari2020a, Bhandari2022, CHIME2025, Dial2026, Heintz2020, Mannings2021, Muller2026, Prochaska2019, Rajwade2022 |
| Priority 2, 3 | 8 | No | Bannister2019, Bhandari2020a, Bhardwaj2021a, CHIME2025, Dong2026, Heintz2020, Ibik2024, Kirsten2022, Koss2022, Mannings2021, Muller2026, Rajwade2024, Ryder2023, Springbob2005, gordon2024, simha2021a |
| Priority 2, 4 | 12 | No | Bhandari2022, Bhardwaj2021a, Bhardwaj2021b, CHIME2025, Dial2026, Ibik2024a, Kirsten2022, Law2024, Mahony2018, McKinven2025, Ryder2023, Wang2025b, gordon2024 |
| Priority 2, 5 | 15 | Partly: Shannon2025, Scott2025, Glowacki2024 and Gordon2023 are there | Bhandari2020a, Bhandari2020b, Bhandari2023, Day2020, Day2021, Deller2026, Heintz2020, Marnoch2023, Shannon2023, Woodland2023 |
| Priority 2, 6 | 15 | No | Amiri2023, Bhardwaj2024a, CHIME2025, Chime2023, Connor2025, Dong2026, Eftekhari2025, Hewitt2024b, Ibik2024, Li2025, McKinven2025, Rajwade2022, Shah2025, Verdi2026 |
| Priority 2, 7 | 16 | No | Bannister2019, Bhandari2020a, Bhandari2023, Bhardwaj2021a, Connor2025, Day2020, Day2021, Dong2026, Ibik2024b, Jahns-Schindler2026, Kirsten2022, Kumar2021, Li2025, Marcote2020, Michilli2023, Moroianu2026, Muller2026, Ng2024, Nimmo2022, Rajwade2024, Ravi2022, Ryder2023, Verdi2026 |
| Priority 2, 8 | 14 | Partly: Sharma2024 covers the two SED rows; E(B-V) needs IRSA | Bhandari2022, Eftekhari2023, Fong2021 |
| Missing data, 1 | 30 | **Yes.** Sharma2024 is there | none |
| Missing data, 2 and 3 | 258 | No (the plan of prompt 2 needs no PDF) | 38 papers; see the report |
| Missing data, 4 | 91 | n/a | none: these rows have no usable reference |

- **Most useful to download next:** Bhandari2022 (five prompts); Bhandari2020a, CHIME2025, Dong2026, Heintz2020, Muller2026 and Ryder2023 (four each); Bhardwaj2021a, Dial2026, Ibik2024, Kirsten2022, Rajwade2022 and Rajwade2024 (three each).
- **File names** follow the `pdf` column of `reconcile_papers.csv`, which uses the sheet code where there is one. So Leung+2025 is `CHIME2025.pdf` and Bhandari2020 is `Bhandari2020a.pdf`.

#### Questions

- **QS1. Values of `decision`.** I propose `approve` (apply `proposed_change` as written), `reject` (change nothing), or free text when you want something else. The script does not check the words. Is that fine?
>A. Yes that is fine.

- **QS2. Verdicts for Priority 1.** I would use the same four words as for Priority 2. For the two nebular SFR rows, where neither number is right, that is `neither`, with the fix in `proposed_change`. Agreed?
>A. Agreed

- **QS3. Two lower-case PDF names.** `gordon2024.pdf` and `simha2021a.pdf` are lower case because the Repo has these codes only in lower case, in `public_hosts.csv`. I kept the names as `reconcile_papers.csv` gives them. Do you want them capitalised (a small change in `reconcile_lib/papers.py`)?
>A. Yes, capitalise them.

- **QS4. Decisions on the sheet-only values.** `reconcile_ingest.csv` is rewritten as well. The script already copies `decision` and `decided_by` into it for any row of the decisions file whose `id` is a one-sided value. Do you want the Missing-data decisions in this same file, or in a second file with its own columns? I recommend a second file, made in Missing data, prompt 2, because those rows need other columns (target table, column name, unit).
>A. A second file, with `target_table`, `column_name` and `unit`.

- **QS5. New file to add.** `website/reconcile_decisions.csv` is untracked. The script, `common.py`, the README, the report and two CSVs are modified.
>A. Added

#### Answers to prompt 2 (2026-12-28, Claude Fable 5.2)

I have no further questions. Priority 1 can start.

- **QS1, QS2:** adopted as written. Nothing to change in the files.
- **QS3:** done. The names are now `Gordon2024.pdf` and `Simha2021a.pdf`, in `reconcile_papers.csv`, in the report, and in the `pdfs` column of three rows of `reconcile_decisions.csv`. I edited those three cells directly, because the script does not write that file.
- **QS4:** noted. Missing data, prompt 2 will create the second file with `target_table`, `column_name` and `unit`, and the script will then read the ingest decisions from it.
- **New PDFs:** Bhandari2022 and Tendulkar2017 are now in the papers folder, so 10 of 81 are there. Both serve Priority 1, prompt 2.
- **Small correction to the Context:** QL20 is in `prompts_compare.md`, the new name of `reconcile_for_website.md`.

### Priority 1

#### Answers to prompt 1 (2026-12-28, Claude Opus 5.6)

The sheet matches the paper in all five rows, so the verdict is `keep sheet` for each. The details are in `website/reconcile_decisions.csv`; `decision` and `decided_by` are yours to fill in.

| Row | Repo | Sheet | Paper | Where |
|---|---|---|---|---|
| 20240203C:z | 0.243 | 0.2426 | 0.2426 | Gordon2025, Table C1 (p. 25) |
| 20240312D:z | 0.049 | 0.0495 | 0.0495 | Gordon2025, Table C1 (p. 25) |
| 20240525A:z | 0.327 | 0.3266 | 0.3266 | Gordon2025, Table C1 (p. 25) |
| 20230718A:P_host | 0 | 0.940 | 94% | Glowacki2024, Sect. 2.1 (p. 2) |
| 20220319D:RM | 59 ± 14.3 | 59.9 ± 14.3 | 59.9 ± 14.3 | Sherman2024, Table 2 (p. 4) |

- **Redshifts.** Gordon2025 gives both numbers: three decimals in Table 1 (the Repo values) and four in Table C1. Its Sect. 3.4 puts the uncertainty at about 0.001, so the fourth decimal adds consistency with the paper, not real precision. The other three hosts with new spectra in Table C1 (20240318A, 20240615B, 20241027B) already agree with the Repo.
- **P_host of 20230718A.** The value comes from PATH with standard priors on the DECaPS2 r-band image, corrected for Galactic extinction. Shannon2025, the paper that the Repo cites for this host, has no PATH row for it. The 0 was typed into `public_hosts.csv` on 2025-03-22 (commit f9ef66a7). It has an effect: `mag_dm.py` and `r_vs_dm.py` keep only hosts with `P_Ox` > 0.8, so they drop this one.
- **RM of 20220319D.** I compared the RMs of the other Sherman2024 FRBs that are in the Repo with Table 2, and they all agree. This is the only one with a lost decimal.

**Changes proposed (none applied):**

| File | Change |
|---|---|
| `public_hosts.csv` | `z` of the three Gordon2025 hosts; `P_Ox` of 20230718A from 0 to 0.94 |
| `FRBs_base.csv` | `z` of the same three FRBs; `RM` of FRB20220319D from 59 to 59.9 |

#### Questions

- **QP1. Reference for 20230718A.** The Repo cites only `shannon2025` for this host, but its P_host (and its redshift, 0.0359 ± 0.0004) come from Glowacki2024, which appears nowhere in the Repo's reference lists. Shall I add `glowacki2024` to its `References` in `public_hosts.csv` when I apply the changes in prompt 3? I recommend yes.
>A. Yes, do so

#### Answers to prompt 1b (2026-12-28, Claude Opus 5.6)

- **Decisions recorded.** The five rows of prompt 1 now have `decision` = `approve` and `decided_by` = `JXP` in `website/reconcile_decisions.csv`. The verdicts were already `keep sheet`. I used `approve` because QS1 defines it as "apply `proposed_change` as written".
- **QP1 (yes).** The proposed change for `20230718A:P_host` now also says to add `glowacki2024` to the host's `References`. It will be applied in prompt 3.
- **Still without a verdict or a decision in Priority 1:** the two nebular SFR rows (prompt 2).
- No new questions.

#### Answers to prompt 2 (2026-12-28, Claude Opus 5.6)

**Result.** The verdict is `neither` for both rows. The fix is one argument in `build_hosts.py`, and it changes only these two hosts:

| Host | Hα/Hβ | A_V now | SFR now | SFR with `min_AV=0` | Sheet | Published |
|---|---|---|---|---|---|---|
| 20121102A | 2.71 ± 0.26 | -0.16 | 0.130 | **0.147** | 0.230 | 0.23 (Tendulkar2017), 0.15 ± 0.04 (Bhandari2022) |
| 20200906A | 1.53 ± 0.05 | -1.80 | 0.426 | **1.60** | 0.480 | 0.48 ± 0.14 (Bhandari2022) |

**How `build_hosts.py` gets a negative A_V**
- With both Hα and Hβ present, line 496 calls `Host.calc_nebular_AV('Ha/Hb')`. This compares the observed ratio with the intrinsic 2.87 and converts the difference to A_V (G23 curve, R_V = 3.1).
- A ratio below 2.87 gives A_V < 0. `calc_nebular_AV` clips it only if `min_AV` is given, and the default is `None`.
- `calc_nebular_SFR` then applies that A_V, so the "dust correction" lowers the SFR.

**What `old_build_hosts.py` did**
- It had one function per host, and passed `min_AV=0.` for 20121102A, 20181112A and 20201124A only.
- 20200906A was called without it, so its A_V was negative there too. For 20121102A the clipping was lost when the per-host functions became one general function.

**Which hosts change**
- I recomputed A_V and SFR from the line fluxes in all 17 host JSONs that have Hα or Hβ. My numbers reproduce every stored A_V and SFR, except the SFR of 20201124A, which the build replaces with the Fong2021 value.
- A_V is computed for 11 of them and is negative only for 20121102A and 20200906A. No other host changes.

**20121102A: why the sheet has 0.230.** It is the Tendulkar2017 value, which uses the Kennicutt conversion (Salpeter IMF). The Repo uses Chabrier (a factor 0.63): 0.147 / 0.63 = 0.233. So after the fix the two sides agree, apart from the IMF. The negative A_V was only noise: the ratio is 0.6σ below 2.87.

**20200906A: the published value has the same error.**
- Bhandari2022 lists the same fluxes as the Repo. With the F99 curve in place of G23, the negative A_V gives 0.49, so the published 0.48 almost certainly has the negative correction in it.
- A ratio of 1.53 is unphysical, so one of the lines is wrong. Hβ is the suspect: Hα/Hγ gives a sensible A_V of 0.14 ± 0.32, while Hβ/Hγ gives 4.9. Hβ falls at 6656 Å, next to the 6675-6725 Å region that is cut from the pPXF fit.
- Hα and Hγ together support A_V near 0, so 1.60 is a reasonable SFR. The SED value is 4.9 (+3.5, -2.3).

**Proposed fix (not applied)**

```python
# frb/builds/build_hosts.py, line 496
Host.calc_nebular_AV('Ha/Hb', min_AV=0.)
```

I would also print a warning when the unclipped A_V is below -0.5, because that points to a bad line and not to noise. Then rebuild the two hosts.

**The line fluxes of 20121102A and A_V = 2.42**
- **The number is published.** Tendulkar2017 takes E(B-V) = 0.781 from Schlegel et al. (1998), and 3.1 × 0.781 = 2.42. The fluxes in `tendulkar2017_nebular.csv` are those of its Table 1, corrected with this A_V and the A_λ/A_V of the same table. Bhandari2022 lists the same corrected values.
- **It is not consistent with the rest of the Repo**, which uses Schlafly & Finkbeiner (2011): E(B-V) = 0.680 for this host, so A_V = 2.11, which is 13% lower. The photometry of this host already uses 0.680.
- **Effect of redoing them** with 0.680 and the G23 curve, as the build does for spectra:

| | Now | With E(B-V) = 0.680 |
|---|---|---|
| Hα (1e-16 erg/s/cm²) | 2.61 | 2.13 (-18%) |
| Hβ | 0.961 | 0.727 (-24%) |
| [OIII] 5007 | 4.38 | 3.34 (-24%) |
| [NII] 6584, upper limit | 0.119 | 0.098 (-18%) |
| Hα/Hβ | 2.71 | 2.93 |
| A_V (host) | -0.16 | +0.06 |
| SFR | 0.130 | 0.125 |

With these fluxes the ratio is physical without any clipping. Tendulkar2017 says its results are insensitive to this choice of extinction.

**For Priority 2, prompt 8.** The same Balmer correction may explain the two open SFR rows there. For 20180301A, the Bhandari2022 fluxes (Hα/Hβ = 2.18, again below 2.87) give 1.94 against the published 1.93, so the sheet value also contains a negative A_V. For 20191228A, the published Hβ (0.02 ± 0.02) gives A_V above 4, which would explain the 0.50. The Repo ignores Hβ in both hosts (`Bad_EM_lines`). I recorded no verdict for these rows.

#### Questions

- **QP2. Line fluxes of 20121102A.** Keep the published correction (A_V = 2.42), or redo the table with the Repo's E(B-V) = 0.680? I recommend redoing it, so that the lines and the photometry of the host use the same extinction. The SFR would then be 0.125 and not 0.147, and the fluxes would no longer match the corrected values in Bhandari2022. If you approve the SFR row as written, only `min_AV` is applied and the fluxes stay.
>A.  I approve the SFR row as written.  Apply the `min_AV=0` argument to the build_hosts.py function and keep the fluxes

- **QP3. Hβ of 20200906A.** Shall I also add `Hbeta` to `Bad_EM_lines` for this host, as is done for 20180301A and 20191228A? The SFR is 1.60 either way. It would remove an Hβ flux that looks wrong from the website, although it is the published value. I recommend looking at the spectrum near 6656 Å on `profx` first.
>A. Yes, add `Hbeta` to `Bad_EM_lines` for 20200906A.

- **QP4. Warning.** Do you want the printed warning for a strongly negative A_V?
>A. Yes, print a warning when the unclipped A_V is below -0.5.

#### Answers to prompt 2b (2026-12-28, Claude Opus 5.6)

Both nebular SFR rows now have `decision` = `approve` and `decided_by` = `JXP`; the verdict stays `neither`. All seven Priority 1 rows are decided. I adjusted `proposed_change` and `note` to your answers:

- **QP2:** the line fluxes of 20121102A stay as they are (A_V = 2.42). Only `min_AV=0.` is applied, so its SFR becomes 0.147.
- **QP3:** `Hbeta` goes into `Bad_EM_lines` for 20200906A. One consequence: without Hβ the build computes no A_V, so `AV_nebular` disappears from this host and is not 0. The SFR is 1.60 as before, without a dust correction for the host galaxy.
- **QP4:** the warning for an unclipped A_V below -0.5 is part of the `build_hosts.py` change.

Nothing is applied yet: the code and data changes are for prompt 3. No new questions.

#### Answers to prompt 3 (2026-12-28, Claude Opus 5.6)

All seven approved changes are applied in the CSVs and the code. The JSONs are not rebuilt.

| File | Change |
|---|---|
| `frb/data/Galaxies/public_hosts.csv` | `z`: 20240203C 0.2426, 20240312D 0.0495, 20240525A 0.3266 |
| | 20230718A: `P_Ox` 0.94; `References` = `glowacki2024,shannon2025`; `Projects` = `CRAFT,CRAFT` |
| | 20200906A: `Bad_EM_lines` = `Hbeta` |
| `frb/data/FRBs/FRBs_base.csv` | `z` of the same three FRBs; `RM` of FRB20220319D 59.9 |
| `frb/builds/build_hosts.py` | `calc_nebular_AV('Ha/Hb', min_AV=0.)`, and a warning when the unclipped A_V is below -0.5 |

**One change that was not in the proposal:** I added a second `CRAFT` to `Projects` of 20230718A. The build requires one project per reference and stops otherwise.

**Checks**
- **New nebular code**, run on the committed line fluxes: SFR 0.1466 for 20121102A and 1.603 for 20200906A, as predicted; 20180924B is unchanged. The warning prints for 20200906A when Hβ is kept.
- **Trial build of the four FRB JSONs** in a temporary folder: `z` and `RM` change as intended. The one other real change is that the old reference codes of FRB20220319D become `Law2024` and `Sherman2024`.
- **`reconcile_website.py`:** 266 differences, down from 271. The five paper rows now agree. The two SFR rows stay until the hosts are rebuilt, because the script reads the host JSONs.

**What to rebuild on `profx`** (after you commit and pull there), in this order:

1. Four FRB JSONs. No survey queries are needed:
   ```
   frb_build FRBs --frb FRB20240203C,FRB20240312D,FRB20240525A,FRB20220319D
   ```
2. Six host JSONs. The driver compares each with the committed one:
   ```
   python prompts/rebuild_pr_hosts.py --hosts 20121102A,20200906A,20230718A,20240203C,20240312D,20240525A --retry 2
   ```

| Host | What should change |
|---|---|
| 20121102A | `AV_nebular` -0.159 to 0, `SFR_nebular` 0.130 to 0.147 |
| 20200906A | `Hbeta` and `AV_nebular` gone, `SFR_nebular` 0.426 to 1.60. The driver will flag `lost_neb_lines` and `lost_derived`; both are expected |
| 20230718A | `P_Ox` 0 to 0.94 |
| 20240203C, 20240312D, 20240525A | the redshifts, and any quantity that depends on them |

**This driver queries the surveys again**, which you want to avoid, and QL20 is still open. The FRB JSONs can be rebuilt now; the six hosts can wait for the general rebuild if you prefer. Until then their JSONs disagree with `public_hosts.csv`.

**After the host rebuild**, the two SFR rows will still differ from the sheet (0.147 against 0.230, a different IMF; 1.60 against 0.480, an error in the published value). The script would go on calling them Priority 1, because those two recommendations are written by hand in it. I will correct that when the rebuilt JSONs are here.

#### Answers to prompt 4 (2026-12-28, Claude Opus 5.6)

**Yes, it is possible, and I recommend it over the three options of QL20.** The build would take the survey magnitudes from the committed JSON, rebuild the literature magnitudes from the tables, and do everything else as now. I tried it on all 148 hosts with a prototype outside the Repo. Nothing in the Repo's code or data was changed.

**How it would work.** A new option of the host build, `keep_photom`, next to `skip_surveys`:

1. **Survey values:** read `photom` from the committed JSON and keep every magnitude that has no `_ref`. The build gives a `_ref` to literature values only, so this separates the two: 822 survey values on 86 hosts, 635 literature values.
2. **Literature values:** drop the old ones and read them again from the tables, as now. They replace a survey value in the same filter, as now.
3. **Extinction:** correct only the literature values, with the E(B-V) stored in the JSON. The survey values in the JSON are already corrected and must not be corrected twice. IRSA is then not queried either.
4. **The rest is unchanged:** `Bad_photom`, CIGALE, pPXF, Galfit, nebular lines, literature `derived` values, `P_Ox`.

Step 2 differs a little from your description ("update any values"). If the build only updated the values, a magnitude that was removed from a literature table would stay in the JSON for ever.

**What the prototype gave (148 hosts)**

| Result | Hosts |
|---|---|
| `photom` as in the committed JSON, apart from the reference codes | 137 |
| A small shift in literature SDSS magnitudes | 5 |
| Empty (masked) table entries that must be filtered out; no real change | 6 |

- **No survey value was lost or changed**, and all 118 old reference codes in `photom` became the new ones (for example `Shannon2024` to `Shannon2025`). That was the purpose of option (a) of QL20.
- **The five SDSS cases** are 20190608B, 20211212A, 20220319D, 20230216A and 20230307A. When the SDSS survey is queried, its own extinction values are applied to the literature SDSS magnitudes too. Without the query, the E(B-V) of the JSON is used, as for every other filter. The shift is at most 0.003 mag, except for 20220319D (up to 0.06 mag).

**What it cannot do**

- **Moved hosts.** The stored magnitudes and E(B-V) belong to the old position. The largest shift between `public_hosts.csv` and a JSON is now 0.2″ (20190711A), which is harmless. Priority 2, prompt 4 may move some hosts by several arcseconds, so the option should stop when the shift is above 0.5″ and ask for a survey query.
- **Hosts without photometry.** 35 JSONs have an empty `photom`, among them 20240203C, 20240312D and 20240525A. The option leaves them empty, with no E(B-V). They need one survey query at some point.
- **A wrong survey match.** `Survey_match` has no effect without a query. `Bad_photom` still works.
- **A new E(B-V).** Three hosts have an open E(B-V) (20220912A, 20221027A, 20240310A; Priority 2, prompt 8). If one changes, the kept magnitudes can be shifted to the new value without a query, because the correction in magnitudes is proportional to E(B-V) to better than 1%. The exception is survey SDSS magnitudes, which use the extinction of SDSS.
- **The laptop.** Hosts with pPXF, CIGALE or Galfit products still need `$FRB_GDB`, so the rebuild stays on `profx`. It should be much faster and more repeatable than before, since no online service is needed.

**What I would write:** the option in `build_hosts.py`, a `--keep-photom` flag in `prompts/rebuild_pr_hosts.py`, and a test. You could then rebuild the six hosts of prompt 3 first, and all the others when you like.

#### Questions

- **QP5. Go ahead?** Shall I implement `keep_photom` as described? It would replace QL20.
>A.  Yes, go ahead.

- **QP6. Default or option?** I recommend an option, with the survey query as the default, so that new hosts still get their photometry. The rebuild driver would use the option when you pass the flag. Agreed?
>A. Yes, an optional flag

- **QP7. The five SDSS hosts.** Do you accept the small shifts (at most 0.003 mag, and 0.06 mag for 20220319D)? I recommend yes: these literature magnitudes would then be corrected like all the others.
>A. Yes, accept the small shifts.

- **QP8. The 35 hosts without photometry.** Leave them for a later survey query, or query them in this round? I recommend later, together with the 25 new FRBs from the sheet.
>A. Leave them.  I will only rebuild the Priority 1 hosts.

#### Answers to prompt 5 (2026-12-28, Claude Opus 5.6)

`keep_photom` is in the code, and the commands for `profx` are in prompt 6.

| File | Change |
|---|---|
| `frb/builds/build_hosts.py` | The option `keep_photom`, as described in the answers to prompt 4. It stops if the host has no JSON, or has moved by more than 0.5″ |
| `frb/scripts/build.py` | Help text: `frb_build Hosts --options keep_photom` |
| `prompts/rebuild_pr_hosts.py` | The flag `--keep-photom` |
| `frb/tests/test_build.py` | Two tests that need neither the network nor `$FRB_GDB` |

**Checks**
- **All 148 hosts**, built with the real code in a temporary folder (without Galfit, pPXF and CIGALE, and with every query blocked): no error, and no survey magnitude changed. The only shifts are the five SDSS hosts of QP7.
- **Four of the six Priority 1 hosts** can be built on the laptop, and give what we expect. 20121102A and 20200906A need `$FRB_GDB`, so `profx` is their first full test.
- **Tests:** the two new ones pass, and so do `test_frbhosts.py` and `test_galaxies.py`.

**Things to know**
- **A correction to the answers to prompt 4.** I said that empty table entries had to be filtered out for six hosts with "no real change". In fact their committed JSONs hold 24 empty (`null`) magnitudes, all from `PastorMarazuela2025` (20220222C, 20230125D, 20230503E, 20230613A, 20230814F, 20231020B). The new option does not write them, so the driver will flag `lost_bands` when you rebuild these hosts one day. None of them is a Priority 1 host.
- **`P_Ox` is new in the JSONs.** The current build writes a `path` section with `P_Ox`, which the committed JSONs do not have, except 20171020A. The six hosts will gain it. For a host without a P(O|x) the build wrote `NaN`, which is not valid JSON and may break a web page, so I made it leave the value out. This was not in your request.
- **`P_Ox` of 20171020A** is 0 in its JSON and 0.9845 in `public_hosts.csv`. A rebuild fixes it. `public_hosts.csv` is the source for the package, so nothing else is affected.
- **`NaN` elsewhere:** 13 committed host JSONs have other `NaN` values (redshifts, offsets, and some errors). This matters if the website reads the JSONs directly. I changed nothing there.

No new questions.

#### Answers to prompt 7 (2026-12-28, Claude Opus 5.6)

**Why it failed.** The build did not find the pPXF file of this host, so it had no `Hbeta` to remove.

1. The build reads the pPXF file from `$FRB_GDB/<Project>/<Reference>/`. We renamed the reference `Bhandari2021` to `Bhandari2022` in `public_hosts.csv`, so it now looks in `Realfast/Bhandari2022/`.
2. On `profx` the folder is probably still `Realfast/Bhandari2021/` (you planned to rename it; QL3 in `prompts_compare.md`). **I can't see `profx`, so step (a) below has to confirm this.**
3. A missing pPXF file is only a printed line, "No pPXF file to read". The build went on, and stopped at `Bad_EM_lines` = `Hbeta`, which we added in prompt 3.

On the laptop, the committed code gives the same `KeyError: 'Hbeta'` when a pPXF file is in the folder with the old name. With the folder renamed, the host builds, with SFR 1.60 and no `Hbeta`.

The crash was useful: without the `Hbeta` entry, the host would have been written without any of its pPXF lines.

**What I changed.** The build still stops in this case, but the error now names the missing line, the folders searched, and those not on disk. I did not make it skip the missing line, because that would lose the other lines. A new test, `test_bad_em_lines`, covers both cases.

**What you need to do.** Commit and push the changes on the laptop. Then, on `profx`:

```bash
cd <FRB repo on profx>
conda activate astro
git pull
export FRB_GDB=/mnt/tank/Astronomy/Galaxy_DB

# (a) Which folders still have the old name? (Changes nothing)
while read old new; do
    [ -d "$FRB_GDB/$old" ] && echo "$old -> $new  (new exists: $([ -d "$FRB_GDB/$new" ] && echo yes || echo no))"
done <<EOF
Realfast/Bhandari2021 Realfast/Bhandari2022
CRAFT/Bhandari2019 CRAFT/Bhandari2020
CRAFT/shannon2024 CRAFT/shannon2025
CRAFT/Shannon2024 CRAFT/Shannon2025
CRAFT/muller2025 CRAFT/muller2026
CHIME/ibik2024a CHIME/ibik2024
CHIME/Kirsten2021 CHIME/Kirsten2022
CHIME/eftekhari2024 CHIME/eftekhari2025
CHIME/hewitt2024 CHIME/hewitt2024b
CHIME/moroianu2025 CHIME/moroianu2026
CHIME/ravi2023 CHIME/ravi2023b
EOF
ls $FRB_GDB/Realfast/Bhandari202*/HG20200906A*

# (b) If (a) lists Realfast/Bhandari2021 with "new exists: no", rename it
mv -n $FRB_GDB/Realfast/Bhandari2021 $FRB_GDB/Realfast/Bhandari2022

# (c) Rebuild the host
python prompts/rebuild_pr_hosts.py --hosts 20200906A --keep-photom --report rebuild_report_20200906A.md
cat rebuild_report_20200906A.md
```

- **If (a) says "new exists: yes"**, do not run the `mv`: it would put the old folder inside the new one. Compare the contents first.
- **If (a) does not list `Realfast/Bhandari2021`**, my explanation is wrong or incomplete. Send me the output of (a).
- **Expected in (c):** SFR 0.426 to 1.603, and the flags `lost_neb_lines` (Hbeta) and `lost_derived` (AV_nebular). Any other flag is a problem: do not commit the host.
- If the build then stops on the Galfit file, the cause is probably the same, with `CRAFT/shannon2024`; rename that folder too.

**Other hosts at risk.** Rename the other folders that (a) lists before you rebuild any of these 16 hosts. They use pPXF, CIGALE or Galfit results, and have a renamed reference: 20180301A, 20180924B, 20181112A, 20190102C, 20190523A, 20190608B, 20190611B, 20190711A, 20190714A, 20191001A, 20191228A, 20200120E, 20200430A, 20210807D, 20211127I, 20211212A. A missing pPXF or CIGALE file does not stop the build; the driver flags the lost values. The five hosts that you rebuilt are not affected.

No new questions.

### Priority 2

#### Answers to prompt 1 (2026-12-28, Claude Opus 5.6)

**Result.** The sheet copies Marnoch2026 correctly for 10 of the 11 hosts. The 11th, 20231230A, is a sheet error: the paper does not contain this FRB, and 0.992 is its value for 20231230**D**.

| Host | Paper = sheet | Repo now | Repo `adopted.csv` | Verdict |
|---|---|---|---|---|
| 20181112A | 0.761 | 0.927 | 0.879 | still open |
| 20190102C | 0.981 | 1.000 | 1.000 | still open |
| 20190611B | 0.803 | 0.980 | 0.970 | still open |
| 20190711A | 0.935 | 1.000 | 0.956 | still open |
| 20191228A | 0.987 | 1.000 | 0.969 | still open |
| 20220501C | 0.984 | 1.000 | 1.000 | still open |
| 20220918A | 0.973 | 1.000 | 0.999 | still open |
| 20231230A | not in the paper (sheet: 0.992) | 0.918 | no row | **keep repo** |
| 20240117B | 0.984 | 1.000 | no row | still open |
| 20240201A | 0.989 | 1.000 | 0.994 | still open |
| 20240210A | 0.954 | 1.000 | 0.959 | still open |

- **Why "still open":** the paper confirms the number in the sheet, not that it is the better one. Prompt 2 compares it with the origin of the Repo value.
- **`adopted.csv`** is the Repo's PATH run of 2026-12-24, with P(U) from Andersen et al. (2026). `public_hosts.csv` does not use it for these hosts.

**How the paper derived the values**

The values are in Table 1 (p. 5). The text (Sect. 2, p. 4) says only that PATH (Aggarwal et al. 2021) was run on the VLT/FORS2 images. It gives no P(U), prior, search radius or PATH version. The rest of this table comes from the authors' public code (`craft-optical-followup`, tag `v0.6dev-marnoch+2026`) and data, so these are the defaults of the code, not statements of the paper.

| Item | Setting | Source |
|---|---|---|
| PATH version | Not given. Run through `frbassociate.py` of this Repo | code |
| P(O) | `inverse` (weight 1 / number density at the galaxy magnitude) | code |
| Offset prior | Exponential, scale 0.5, maximum 6 (as Shannon2025) | code |
| P(U) | 0.1. The code also runs 0, 0.2 and a calculated value, but stores the 0.1 run as the host result | code |
| Candidates | Segmentation of the FORS2 image itself (not a survey catalogue); sources brighter than 17 mag removed; corrected for Galactic extinction | code |
| Search radius | 40" by default (Repo: 10" for most hosts) | code |
| Image | FORS2 g, I or R. Table 1 lists the band of the Galfit fit, which is by default the PATH image | paper, code |
| FRB localisation | Day et al. (2021) for 20181112A, 20190102C and 20190611B; the CRAFT "CELEBI spreadsheet" for the others. Statistical and systematic errors are combined, and the astrometric error of the image is added | data, code |

The FRB positions are the same as in the Repo, within 0.2", for the nine hosts that are in the authors' table under the same name.

**Test of these settings.** The authors' data include the FORS2 images of five other hosts. I ran PATH on them with the settings above:

| Host | Paper | My run, P(U) = 0.1 | P(U) = 0 |
|---|---|---|---|
| 20190714A | 0.999 | 0.999 | 1.000 |
| 20191001A | 0.997 | 0.996 | 0.998 |
| 20200906A | 0.998 | 0.998 | 1.000 |
| 20210320C | 0.999 | 0.999 | 1.000 |
| 20210807D | 0.972 | 0.927 | 0.968 |

Four of five agree within 0.001; 20210807D does not, and I did not find out why. So P(U) = 0.1 is well supported but not proven. None of the 11 hosts could be tested, because their images are not public.

**Why the paper and the Repo differ**

- **P(U).** The Repo values for these hosts come mostly from runs with P(U) = 0 (`scale0.5.csv`, and Shannon2025 Tables C1 and C2). With one plausible galaxy, P(U) = 0 forces P_host to 1. This is the main reason for the many 1.000s.
- **Search radius and image.** A 40" field has more candidates, which share the prior, and the band or image can differ. I could not separate these effects for the 11 hosts.
- **Size of the effect.** For eight of the ten hosts the association is secure either way (0.93 or more). Only 20181112A (0.761) and 20190611B (0.803) fall below 0.9. With 0.761, 20181112A would also fail the `P_Ox` > 0.8 cut in `mag_dm.py` and `r_vs_dm.py`.
- **20181112A.** The paper itself says that newer priors (James et al. 2026) raise it to about 0.95, so 0.761 is already out of date.

**A Repo error, for prompt 2.** The 1.000 of 20240201A does not belong to the host. The row in `scale0.5.csv`, and in Shannon2025 Table C2, is a source of magnitude 26.2 that lies 6.4" from the host. `adopted.csv` has the right galaxy, with 0.994.

**Also checked:** the three sheet-only P_host values from this paper (20240203C 0.991, 20240525A 0.998, 20240615B 0.999; Missing data) agree with Table 1.

#### Questions

- **QP9. P(U) of Marnoch2026.** Could you ask Lachlan Marnoch which P(U), search radius and image the `P(O|x)` of Table 1 used? His photometry table has columns for P(U) and the image (`path_pu`, `path_img`), but it is not in the public data. This is not needed to start prompt 2.
>A.

#### Answers to prompt 2 (2026-12-28, Claude Opus 5.6)

**Result.** I recommend that the website shows the values of `PATH/adopted.csv`, the Repo's own PATH run of 2026-12-24, for the hosts that have one. For 11 of the 15 hosts the verdict is therefore `neither`: both the Repo and the sheet value would be replaced. One row is `keep repo`, and three stay open because a PDF is missing. This depends on your answer to QP10.

| Host | Repo now | Sheet | **Show** | Verdict |
|---|---|---|---|---|
| 20181112A | 0.9274 | 0.761 | **0.8790** | neither |
| 20190102C | 1.0000 | 0.981 | **0.9997** | neither |
| 20190523A | 0.8407 | 0.815 | **0.7926** | neither |
| 20190611B | 0.9799 | 0.803 | **0.9704** | neither |
| 20190711A | 1.0000 | 0.935 | **0.9559** | neither |
| 20191228A | 1.0000 | 0.987 | **0.9687** | neither |
| 20220501C | 1.0000 | 0.984 | **0.9999** | neither |
| 20220918A | 0.9999 | 0.973 | **0.9986** | neither |
| 20240201A | 1.0000 | 0.989 | **0.9944** | neither |
| 20240210A | 1.0000 | 0.954 | **0.9595** | neither |
| 20240310A | 0.9994 | 0.988 | **0.9991** | neither |
| 20201123A | 0.8371 | 0.915 | 0.8139, provisional | still open: Rajwade2022 |
| 20240117B | 0.9999 | 0.984 | 0.984, provisional | still open: Muller2026 |
| 20250613A | 0.954 | 0.999 | 0.954, provisional | still open: Dial2026 |
| 20231230A | 0.9176 | 0.992 (wrong FRB) | **0.9176** | keep repo; CHIME2025 would confirm it |

**Where the Repo values come from**

| Source | Hosts |
|---|---|
| `PATH/scale0.5.csv`, your run of 2024-11-05, P(U) = 0 | 20190102C, 20190523A, 20190711A, 20191228A, 20220501C, 20220918A, 20240201A, 20240210A, 20240310A |
| The same file, but P(U) = 0.1 | 20201123A |
| Shannon2025, Table C1, P(U) = 0; entered in the data audit of 2026-12-23 | 20181112A (0.886 before), 20190611B (0.805 before) |
| Typed in by hand from the paper cited; no PATH run in the Repo | 20231230A, 20240117B, 20250613A |

All the PATH runs use the `inverse` magnitude prior and an exponential offset prior with a maximum of 6. They differ in the offset scale, P(U), the image and the FRB position.

**Why `adopted.csv`**

- **P(U) is not zero.** With P(U) = 0, a host that is the only candidate gets 1.000 whatever its offset. `adopted.csv` takes P(U) from Andersen et al. (2026) for each survey and image depth: 0.01 for ASKAP with deep images, 0.07 for DSA, 0.1 for 20201123A. You already chose P(U) = 0.1 over 0 for 20190110C and 20200223B (Q3 in `prompts/add_frbs.md`).
- **It uses the current FRB positions.** 20190711A moved by 1.2" in July 2024, and its host offset is now 1.4" and not 0.5". Bhandari2022 and Shannon2025 used the old position.
- **It has the right galaxy for 20240201A.** The `scale0.5.csv` row is a faint source 6.4" away.
- **One method for all 38 hosts**, which can be run again. Marnoch2026 covers 34 hosts and does not state its settings.

**How much P(U) matters.** I recomputed P_host from the Repo's candidate tables (scale 0.5, 10" radius):

| Host | P(U) = 0 | 0.01 | 0.1 | Marnoch2026 |
|---|---|---|---|---|
| 20181112A | 0.897 | 0.883 | 0.765 | 0.761 |
| 20190611B | 0.974 | 0.971 | 0.943 | 0.803 |
| 20190711A | 0.958 | 0.956 | 0.944 | 0.935 |
| 20191228A | 1.000 | 0.976 | 0.785 | 0.987 |
| 20240210A | 1.000 | 0.966 | 0.718 | 0.954 |

The other five hosts with a table stay above 0.95 in all three columns. The 0.803 of 20190611B cannot be explained by P(U). It is close to your 2024-11-05 run (0.805), so it probably comes from the image or the candidate list.

**Two things in the sources that you should know**

- **`public_hosts.csv` is not a list of published values**, although `docs/frb_data_audit_2026-12.md` says so. Most entries for these hosts are the unrounded numbers of `scale0.5.csv`. Published values differ, for example 0.9884 in Shannon2025 for 20240310A against 0.9994 here.
- **Shannon2025 mixes two offset priors.** The text says that scale 0.5 is used throughout. But several rows of its Tables C1 and C2 match your 2024-11-05 run with scale 1, and not the one with 0.5: 20210320C, 20220918A (0.9965), 20221106A (0.9708), 20230526A (0.9970) and 20240310A (0.9884).

**The four rows that are not in Marnoch2026**

- **20190523A.** The sheet's 0.815 is correct for Bhandari2022 (Table A2), which used scale 1 and P(U) = 0. The new value, 0.793, falls below the `P_Ox` > 0.8 cut of `mag_dm.py` and `r_vs_dm.py`, so this host would leave those samples. Bhandari2022 also left it out of its sample (P < 0.9).
- **20240310A.** The sheet is correct for Shannon2025 (Table C2). All values agree that the host is secure.
- **20201123A.** The candidate list and the localisation map are in the Repo, so I ran it here: 0.814 with P(U) = 0.1, 0.871 with 0.05 and 0.930 with 0. I could not reproduce 0.915.
- **20250613A.** Both sides cite Dial2026 with different values, and only the paper can settle it.

**What I did not check:** the P(U) values of `pu_prior.py` against the paper of Andersen et al. (2026), and the image runs of `adopted.csv`, because the images are only on `profx`.

#### Questions

- **QP10. Which rule for P_host on the website?** (a) The values of `adopted.csv` where they exist, otherwise the published value; or (b) the value published in the association paper. I recommend (a). It reverses a decision of the data audit, which kept `adopted.csv` out of `public_hosts.csv`, so please check with Sunil. With (b), the sheet is right for 20190523A and 20240310A, and Shannon2025 would give P(U) = 0 values for the other nine.
>A.  Adopted is generated by the PATH code.  But, I am now deprecating its use.
Where possible, we will adopt the literature values.

- **QP11. The other hosts of `adopted.csv`.** With (a), shall I change all 38 hosts and not only the 12 above? I recommend yes, otherwise the column mixes two methods. Most change by less than 0.004. The larger changes are 20180301A (1.000 to 0.965), 20180916B (1.000 to 0.918), 20190608B (1.000 to 0.996), 20210807D (1.000 to 0.984) and 20211127I (1.000 to 0.990). None falls below 0.9.
>A.  See above; let us avoid `adopted.csv` altogether if we can.

- **QP12. PDFs.** Could you download Rajwade2022, Muller2026, Dial2026 and CHIME2025? They settle the last three rows and confirm 20231230A.
>A.

#### Answers to prompt 2b (2026-12-28, Claude Opus 5.6)

**Marnoch2026 is adopted.** The 11 open rows with a Marnoch2026 value now have `decision` = `approve` and `decided_by` = `JXP`. These verdicts replace those of prompt 2, and `adopted.csv` is no longer proposed anywhere.

| Host | Repo now | New |
|---|---|---|
| 20181112A | 0.927 | 0.761 |
| 20190102C | 1.000 | 0.981 |
| 20190611B | 0.980 | 0.803 |
| 20190711A | 1.000 | 0.935 |
| 20191228A | 1.000 | 0.987 |
| 20220501C | 1.000 | 0.984 |
| 20220918A | 1.000 | 0.973 |
| 20240117B | 1.000 | 0.984 |
| 20240201A | 1.000 | 0.989 |
| 20240210A | 1.000 | 0.954 |
| 20240310A | 0.999 | 0.998 (the sheet has 0.988, from Shannon2025, so the verdict is `neither`) |

**One consequence:** 20181112A falls below the `P_Ox` > 0.8 cut of `mag_dm.py` and `r_vs_dm.py` and leaves those samples. 20190611B passes only just.

**The other four rows.** The new PDFs settle all of them. I did not sign these for you, because Marnoch2026 does not cover them (QP13).

| Host | Repo now | Sheet | Paper | Verdict |
|---|---|---|---|---|
| 20190523A | 0.841 | 0.815 | 0.8154: Bhandari2022, Table A2 | keep sheet |
| 20201123A | 0.837 | 0.915 | 0.915: Rajwade2022, Table 3 | keep sheet |
| 20250613A | 0.954 | 0.999 | Dial2026, Sect. 2.2.1, has both: 0.954 from the DESI image with P(U) = 0.2, and 0.999 from a deeper SOAR image | keep sheet |
| 20231230A | 0.918 | 0.992 | 0.918: CHIME2025, Table 1 | keep repo |

**Are there other `P_host` values to reconcile? Yes.** They were not in the decisions file, because the two sides agree within the tolerance (0.01), or only one side has a value.

1. **23 more hosts in Marnoch2026** (QP14):
   - 20 have another value in the Repo: 20180924B 0.990, 20190608B 0.992, 20190714A 0.999, 20191001A 0.997, 20200430A 0.998, 20200906A 0.998, 20210117A 0.993, 20210320C 0.999, 20210807D 0.972, 20211127I 0.998, 20211203C 0.998, 20211212A 0.997, 20220105A 0.957, 20220725A 0.999, 20221106A 0.995, 20230708A 0.997, 20230902A 0.999, 20231226A 0.996, 20231230D 0.992, 20240304A 0.994. The Repo has 0.996 to 1.000 for all of them. For eight of them the sheet cites Shannon2025 or Muller2026 instead: 20210320C, 20210807D, 20220105A, 20220725A, 20221106A, 20230708A, 20230902A, 20231230D.
   - 3 are blank in the Repo: 20240203C 0.991, 20240525A 0.998, 20240615B 0.999.
2. **7 hosts whose Repo value is an unpublished PATH run** (`scale0.5.csv`), and which are not in Marnoch2026 (QP15):

   | Host | Repo now | Published |
   |---|---|---|
   | 20121102A | 1.0 | 1.0000 (Bhandari2022) |
   | 20180301A | 0.9999999977 | 0.9993 (Bhandari2022) |
   | 20180916B | 1.0 | 1.0000 (Bhandari2022) |
   | 20201124A | 1.0 | 1.0000 (Shannon2025) |
   | 20210410D | 0.9956501685 | Not found. The sheet cites Gordon2023 for 0.996, but that paper says only that P is at least 0.9 |
   | 20220610A | 1 | 1.0000 (Shannon2025); 100% (Muller2026) |
   | 20230526A | 0.9999741496 | 0.9970 (Shannon2025); 99.99% (Muller2026) |

3. **Blank in the Repo, with a value in the sheet:** 20190614D 0.583 (0.5825 in Bhandari2022, Table A2; corrected on 2026-12-31: that row is for the other candidate galaxy, see QI16 in `prompts_ingest.md`), 20240312D 0.990 (Jahns-Schindler2026), 20190425A 0.790 (Bhardwaj2024a), 20181030A 1.000 (Bhardwaj2021b) and 20210603A 1.000 (no reference). Do not ingest the last three without a check: the Repo notes say that Bhardwaj2024a and Bhardwaj2021b did not run PATH.
4. **Small differences that need a PDF:** 20171020A (0.9845; sheet 0.980, Lee-Waddell2023), 20190417A (1.0; sheet 0.995, Ibik2024a), 20190520B (0.9984; sheet 1.000, Niu2022), 20220529A (0.999 from Li2025; sheet 0.990 from Dong2026).
5. **No action:**
   - All 30 Sharma2024 hosts agree with the paper exactly; the sheet has rounded values.
   - The CHIME2025 hosts of its Table 1 and of its silver sample that I compared (21) agree with the paper.
   - 20190110C and 20200223B were your decision (P(U) = 0.1).

**A larger sheet error for 20231230A.** The sheet also gives this FRB the four line fluxes of 20231230**D** (Muller2026, Table 2). `reconcile_ingest.csv` lists them as "ingest from paper" for 20231230A. They must go to 20231230D, and its Hβ value of 13.6 is an upper limit. This matters for Missing data, prompt 2.

**The reference of `P(O|x)` in the host JSONs**

This is not a problem, and little code is needed. I changed nothing yet.

- **Today:** `public_hosts.csv` has `P_Ox` but no reference for it, and the build has only a comment, "Reference would go here". The list of allowed keys already has `PATH_Ref`, which nothing uses.
- **Proposal:**
  1. A new column `P_Ox_ref` in `public_hosts.csv`, next to `P_Ox`, with one reference code per host.
  2. The build writes it to the JSON next to the value: `"path": {"P_Ox": 0.761, "P_Ox_ref": "Marnoch2026"}`. I prefer `P_Ox_ref` to `PATH_Ref`, because all other references in the JSON end in `_ref`.
  3. The build stops if a host has a `P_Ox` and no reference.
- **Why not use `References`:** that list does not say which paper gave which number. It also needs a matching `Projects` entry, and is used to find folders in `$FRB_GDB`. With a separate column, Marnoch2026 does not have to be added there.
- **What needs a decision:** only 3 of the 148 host JSONs have a `path` section now. Adding it to the rest means a rebuild of all hosts, or a small script that writes only the `path` section. I recommend the script: it runs on the laptop, needs no `$FRB_GDB` and no survey queries, and avoids the folder names that broke 20200906A.
- **Filling the column:** I can fill it for most hosts from the papers above and from the sheet's `ref_P_host`. I would mark those that I could not check against a PDF.

#### Questions

- **QP13. The four rows above.** Do you approve the verdicts? For 20250613A I recommend 0.999, because the image is deeper.
>A. Yes, I approve those verdicts.  Sign with my initials.

- **QP14. The other 23 Marnoch2026 hosts.** Shall I apply the Marnoch2026 values to them as well? I recommend yes. I read "adopt the Marnoch2026 values" that way, but these hosts have no row in the decisions file.
>A. Yes, apply the Marnoch2026 values to them as well.

- **QP15. The 7 unpublished PATH values.** Shall I replace them with the published values in the table? For 20230526A I recommend 0.9999 (Muller2026), which used scale 0.5. For 20210410D, keep 0.9957 with the reference "FRB repo (PATH)", or look in Caleb2023?
>A.  Ignore those for now

- **QP16. `P_Ox_ref`.** Do you agree with the column, the JSON key, and the script that writes only the `path` section? If so, I would do it together with prompt 9, when the values change.
>A.  Yes, update prompt 9 to include this, but assume that we will re-run on all hosts so we don't need to write only the `path` section.  Do update the `public_hosts.csv` now.

#### Answers to prompt 2c (2026-12-28, Claude Opus 5.6)

**`public_hosts.csv` is updated.** 37 values of `P_Ox` changed, and there is a new column `P_Ox_ref` next to it. No other column changed.

| Hosts | New `P_Ox` | `P_Ox_ref` |
|---|---|---|
| 34 hosts: the 11 of prompt 2b and the 23 of QP14 | Table 1 of the paper | `Marnoch2026` |
| 20190523A | 0.8154 | `Bhandari2022` |
| 20201123A | 0.915 | `Rajwade2022` |
| 20250613A | 0.999 | `Dial2026` |

- **QP13:** the four rows are signed `approve`, `JXP`. 20231230A keeps its value (reference `Leung+2025`).
- **QP14:** I added 23 signed rows to the decisions file, so that your approval is on record there. It now has 125 rows.
- **QP15:** the seven values are unchanged, and their `P_Ox_ref` is blank.
- **QP16:** prompt 9 now includes the JSON key, the check in the build, and the rebuild of all hosts. I did not change `build_hosts.py` for this.

**The new column.** Of the 138 hosts with a `P_Ox`, 129 have a reference. The codes are those of `FRBs_base.csv`.

| | Hosts | References |
|---|---|---|
| Value checked against the PDF | 92 | Marnoch2026 (34), Sharma2024 (30), Leung+2025 (23), and one each from Bhandari2022, Rajwade2022, Rajwade2024, Glowacki2024 and Dial2026 |
| Not checked, no PDF. From the sheet, the Repo's reference list or the notes in `prompts/add_frbs.md` and `docs/` | 37 | Connor2025 (9), PastorMarazuela2025 (8), Dong2026 (7), Ibik2024 (20190110C, 20200223B), LeeWaddell2023 (20171020A), Kirsten2022 (20200120E), Moroianu2026 (20190417A), Ravi2023b (20220912A), Tian2024 (20240114A), Shah2025 (20240209A), Hewitt2024b (20190208A), Deller2026 (20210912A), McKinven2025 (20221022A), Li2025 (20220529A), Caleb2026 (20240304B) |
| Blank | 9 | The seven of QP15, 20190520B and 20180814A (QP17) |

**Things to know**

- **20250613A differs between two files for now:** 0.999 in `public_hosts.csv` and 0.954 in `FRBs_base.csv`. You asked for `public_hosts.csv` only, so the second is in prompt 9.
- **The sample of `mag_dm.py` and `r_vs_dm.py`** (`P_Ox` > 0.8): 20181112A leaves it. 20240203C, 20240525A and 20240615B now pass this cut; before, they had no `P_Ox`.
- **Three P_host rows still differ from the sheet**, all by your decision: 20210807D (0.972; sheet 1.000), 20220105A (0.957; sheet 0.998) and 20231230A (0.918; sheet 0.992, the wrong FRB).
- **Two small code changes** that the new data needed: `reconcile_lib/cmp_host.py` now uses `P_Ox_ref` as the Repo reference of P_host, and `test_keep_photom` uses 20240318A as its host without a `P_Ox`, because 20240203C now has one.

#### Questions

- **QP17. The nine hosts without a reference.** In prompt 9 the build will stop for them. I recommend these codes, with no change to the values:
  - `FRB_PATH` ("unpublished PATH run of the FRB Repo") for the seven hosts of QP15: 20121102A, 20180301A, 20180916B, 20201124A, 20210410D, 20220610A, 20230526A.
  - `Michilli_priv` for 20180814A: the 0.34 came from Dr. Michilli, and is not in Michilli2023.
  - 20190520B (0.9984): I could not find its source. You entered it on 2025-03-24 (commit f28709c8), in place of a 0. Do you remember where it is from? The sheet has 1.000 from Niu2022.
>A. `FRB_PATH` is fine.  `Michilli_priv` is good.  Use `FRB_PATH` for 20190520B; I believe I estimated it from my own image.

#### Answers to prompt 2d (2026-12-28, Claude Opus 5.6)

**P(O|x) is closed for now.** All 138 hosts with a `P_Ox` in `public_hosts.csv` have a `P_Ox_ref`, so the check in prompt 9 will not stop the build. No value changed.

| `P_Ox_ref` | Hosts |
|---|---|
| `FRB_PATH` | 20121102A, 20180301A, 20180916B, 20190520B, 20201124A, 20210410D, 20220610A, 20230526A |
| `Michilli_priv` | 20180814A |

**Meaning of the two codes,** which are not papers:
- `FRB_PATH`: an unpublished PATH value from the FRB Repo or from Xavier. For 20190520B (0.9984) it is Xavier's estimate from his own image, as he remembers it.
- `Michilli_priv`: private communication from Dr. Michilli.

**PDFs to download for prompt 3 (redshifts)**

Nine papers, for `~/Astronomy/FRB/website/papers/`:

| File name | FRB | Why |
|---|---|---|
| [`Bannister2019.pdf`](https://ui.adsabs.harvard.edu/abs/2019Sci...365..565B/abstract) | 20180924B | The sheet value, 0.3214 |
| [`Bhandari2020a.pdf`](https://ui.adsabs.harvard.edu/abs/2020ApJ...895L..37B/abstract) | 20190102C | The sheet value, 0.2913 |
| [`Heintz2020.pdf`](https://ui.adsabs.harvard.edu/abs/2020ApJ...903..152H/abstract) | 20180924B, 20190102C | Probably the Repo values, 0.3212 and 0.29117 |
| [`Ibik2024.pdf`](https://ui.adsabs.harvard.edu/abs/2024ApJ...961...99I/abstract) | 20191106C | The sheet value, 0.10775 |
| [`Koss2022.pdf`](https://ui.adsabs.harvard.edu/abs/2022ApJS..261....6K/abstract) | 20200120E | The sheet value, 0.00013 |
| [`Bhardwaj2021a.pdf`](https://ui.adsabs.harvard.edu/abs/2021ApJ...910L..18B/abstract) | 20200120E | Possibly the Repo value, 0.0008 |
| [`Ryder2023.pdf`](https://ui.adsabs.harvard.edu/abs/2023Sci...382..294R/abstract) | 20220610A | The sheet value, 1.016 |
| [`Springbob2005.pdf`](https://ui.adsabs.harvard.edu/abs/2005ApJS..160..149S/abstract) | 20250316A | The sheet value, 0.006354 |
| [`Dong2026.pdf`](https://ui.adsabs.harvard.edu/abs/2026arXiv260928629D/abstract) | 20250316A | The Repo value, 0.0069 |

- **No download needed:** 20220717A (Rajwade2024) and 20231230D (Gordon2025, Muller2026).
- **Only if the nine leave a question open:** Mannings2021, Simha2021a, Kirsten2022 and Gordon2024, which are also in the reference lists of these hosts.
- **Most useful again later:** Heintz2020, Bhandari2020a, Bhardwaj2021a, Dong2026 and Ryder2023 are also cited for prompts 4 to 7.

**A first look at the PDFs that are there** (not yet a verdict):

| Row | Found |
|---|---|
| 20180924B | 0.3212 in Gordon2023 and Bhandari2022; 0.3214 in Shannon2025 |
| 20190102C | 0.2912 in Gordon2023, Bhandari2022 and Shannon2025 |
| 20191106C | 0.1079 in CHIME2025, as 20231128A |
| 20220610A | 1.017 in Muller2026; Shannon2025 has both 1.015 and 1.016 |
| 20220717A | Rajwade2024 has both numbers: 0.36295 ± 0.00018 in the text, and 0.3633 in a figure caption |
| 20231230D | 0.505 in Muller2026; 0.506 in Gordon2025 |

No new questions.

#### Answers to prompt 3 (2026-12-28, Claude Opus 5.6)

**Result.** All eight rows have a verdict. Three redshifts should change in the Repo, and five should stay. Nothing is applied; `decision` and `decided_by` are yours (QP18).

| Host | Repo | Sheet | Papers | Verdict | New z |
|---|---|---|---|---|---|
| 20191106C | 0.1079 | 0.10775 | 0.10775 ± 0.00001 (Ibik2024, from SDSS); 0.1079 (CHIME2025) | keep sheet | **0.10775** |
| 20220717A | 0.3633 | 0.36295 | 0.36295 ± 0.00018 in the text of Rajwade2024; 0.3633 in the caption of its Fig. 6 | keep sheet | **0.36295** |
| 20250316A | 0.0069 | 0.006354 | **0.0065** (Dong2026) | neither | **0.0065** |
| 20180924B | 0.3212 | 0.3214 | 0.3214 ± 0.0002 (Bannister2019, Bhandari2020a); 0.3212 (Heintz2020, Gordon2023, Bhandari2022) | keep repo | |
| 20190102C | 0.29117 | 0.2913 | 0.2913 ± 0.0002 (Bhandari2020a); 0.2912 (Heintz2020 and later papers) | keep repo | |
| 20200120E (M81) | 0.0008 | 0.00013 | No well-defined value, see below | keep repo | |
| 20220610A | 1.017 | 1.016 | 1.016 ± 0.002 (Ryder2023); 1.017 (Muller2026) | keep repo | |
| 20231230D | 0.505 | 0.506 | 0.505 (Muller2026); 0.506 (Gordon2025) | keep repo | |

**20250316A: Dong2026 does not have the Repo value**
- You asked for Dong2026. It gives 0.0065, in Table 1 and in Fig. 2. I could not find where the Repo's 0.0069 comes from. The other seven redshifts of that table agree with the Repo.
- **For your information:** 0.0065 is itself a little high. SDSS DR16 has 0.00633 for the nucleus, and NED has 0.006354 ± 0.000009 (Springbob2005, the sheet value). Dong2026 says that it used the SDSS spectrum, and does not explain the difference of about 45 km/s.
- **Effect:** the projected offset goes from 3.42 to 3.23 kpc.

**20200120E: you are right about M81**
- M81 is so near that its own motion outweighs the expansion. It is in fact **blueshifted**: NED gives z = -0.00013. The sheet has +0.00013, so it lost the minus sign. The sheet cites Koss2022, but the PDF has no redshift for M81.
- The Repo's 0.0008 is not a measurement. It corresponds to a luminosity distance of 3.5 Mpc, close to the 3.6 Mpc of M81, so the physical offset (20 kpc) comes out right. With 0.00013 it would be about 3 kpc.
- **I recommend** keeping 0.0008 and saying so in the `Comments` column of `public_hosts.csv`.

**Why two redshifts changed on 2026-12-23**
- The data audit of that day replaced both with the values of Muller2026, Table 3 (`docs/frb_data_audit_2026-12.md`; commit a7773e2e). That paper re-derived the redshifts of its hosts from X-Shooter spectra.
- **20231230D:** Gordon2025 took its 0.506 from Muller et al., so the paper that made the measurement now has 0.505.
- **20220610A:** 1.017 is within the error of Ryder2023. Muller2026 gives no error. The host's `References` do not list this paper yet.
- The other ten hosts of that table agree with the Repo within 0.0001.

**The other rows**
- **20191106C:** the same galaxy in both papers. SDSS DR16 confirms the sheet value (0.107755 ± 0.000007).
- **20220717A:** the value in the text is the one with an error. The difference is just what one gets by using air instead of vacuum wavelengths for the lines (0.36295 becomes 0.3633), but I can't prove that this is the cause.
- **20180924B and 20190102C:** both Repo values are your own measurements, according to `old_build_hosts.py`, and later papers use them. They differ from the sheet by no more than its error.

**Papers**
- **Dong2026 is not in the papers folder.** I read arXiv:2609.28629v1. Your `~/Downloads/dong2026.pdf` has the same text; please move it to the folder as `Dong2026.pdf`, because later prompts need it.
- **Bhardwaj2021a and Springbob2005 are also missing.** They are not needed for these verdicts.

#### Questions

- **QP18. The eight verdicts.** Do you approve them, and shall I sign them with your initials? The three new redshifts would go into `public_hosts.csv` and `FRBs_base.csv` with prompt 9.
>A. Yes, do so.

- **QP19. 20250316A.** Is 0.0065 (Dong2026) still what you want, now that the paper differs from the Repo? The alternative is 0.00635, which is what the catalogues measure. I recommend 0.00635; the verdict above follows your instruction.
>A. Ok, use 0.00635 and be sure to reference its origin

- **QP20. Two small additions to `public_hosts.csv`.** (a) The comment on z for M81; (b) `muller2026` in the `References` of 20220610A, with the project `CRAFT`. I recommend both, with prompt 9.
>A. Agreed, but you should add these now.

#### Answers to prompt 3b (2026-12-28, Claude Opus 5.6)

**Your answers are applied.** All eight redshift rows are signed `approve`, `JXP`.

| File | Change |
|---|---|
| `public_hosts.csv` and `FRBs_base.csv` | `z`: 20191106C 0.10775, 20220717A 0.36295, 20250316A 0.00635 |
| `public_hosts.csv`, `Comments` | 20250316A: the value is from Springbob2005, and Dong2026 has 0.0065. 20200120E: z is effective, for the distance of M81 |
| `public_hosts.csv`, `References` | 20220610A: `muller2026` added, with the project `CRAFT` |
| `reconcile_decisions.csv` | 20250316A is now `keep sheet`, because 0.00635 is the sheet value to three digits |

- **I applied the three redshifts now**, and not with prompt 9, because you asked me to update the other files too. The host and FRB JSONs keep the old values until the rebuild.
- **20250316A:** I have not read Springbob2005. The value and its reference are those of NED; SDSS DR16 (0.00633) supports it.

**Tracking the origin of the redshifts: for discussion.** Nothing below is done yet.

**1. The column.** I propose `z_ref` in `public_hosts.csv`, next to `z`, with one code per host as in `P_Ox_ref`. The build writes it to the JSON as `"redshift": {"z": 0.10775, "z_ref": "Ibik2024", ...}`, and stops if a host has a `z` and no `z_ref`. It needs one new entry in `valid_z` (`frb/galaxies/defs.py`). `FRBs_base.csv` has the same redshifts; I would keep the reference in one place only.

**2. A problem to fix before all hosts are rebuilt: photometric redshifts.** The build writes every redshift as spectroscopic. 20190614D is photometric (0.59 ± 0.12). Its JSON is correct now, but a rebuild would label it `z_spec` and lose the error. I propose a second column, `z_type` (`spec`, `phot`, or `eff` for M81), which the build uses. It would also need a `z_err` column, at least for this host.

**3. What does "origin" mean?** Often three papers give the same number: the survey or paper that measured it, the FRB paper that adopted it, and a later compilation. I recommend **the paper that made the measurement**, when its value is the one in the Repo. For about 120 of the 140 hosts with a redshift there is only one candidate, for example Sharma2024 (30). These need a choice:

| Host | z | Candidates | I recommend |
|---|---|---|---|
| 20171020A | 0.00867 | Meyer2004 (HI; sheet), Mahony2018 (FRB paper) | Meyer2004 |
| 20180924B | 0.3212 | Your measurement; Heintz2020 Table 3 | Heintz2020 |
| 20190102C | 0.29117 | Your measurement; Heintz2020 Table 3 (0.2912) | Heintz2020 |
| 20190523A | 0.660 | Ravi2019, Bhandari2020a (sheet) | Ravi2019 |
| 20190608B | 0.1177805 | SDSS; Bhandari2020a (0.11778) | Bhandari2020 |
| 20190614D | 0.5905 (phot) | Law2020; the build code averaged a photo-z distribution | Law2020, to be checked against the PDF |
| 20190711A | 0.52172 | You entered 0.52172 on 2020-03-18 (commit ad727c12), without a source; Heintz2020 has 0.522 | 0.522 with Heintz2020 (QP24) |
| 20200120E | 0.0008 | Not a measurement; listed in Bhandari2022 | Bhandari2022, with `z_type` = `eff` |
| 20200430A | 0.1608 | Your DEIMOS measurement; Bhandari2022 (Heintz2020 has 0.161) | Bhandari2022 |
| 20201124A | 0.0979 | Fong2021, Gordon2023; the sheet has 0.0978 from Piro2021 | Fong2021, to be checked |
| 20210410D | 0.1415 | Caleb2023 (sheet), Gordon2023 | Caleb2023 |
| 20190303A | 0.0644 | Michilli2023 (sheet), CHIME2025 | Michilli2023 |
| 20231206A | 0.0659 | Rines2000, cited by CHIME2025 | Rines2000 |
| 20231229A | 0.0190 | Yu2022, cited by CHIME2025 | Yu2022 |
| 20231230A | 0.0298 | Rines2003, cited by CHIME2025 | Rines2003 |
| 20240201A | 0.042729 | Albareti2017 (SDSS; sheet), Shannon2025 | Albareti2017 |
| 20240210A | 0.023686 | DaCosta1998 (sheet), Shannon2025 | DaCosta1998 |
| 20240114A | 0.1306 | Chen2025 (the data audit), Bruni2025 (sheet) | Chen2025 |
| 20240117B | 0.643 | Muller2026, Gordon2025 (sheet) | Muller2026 |

The five hosts of prompt 3 that are not in this table would get: 20191106C Ibik2024, 20220610A and 20231230D Muller2026, 20220717A Rajwade2024, 20250316A Springbob2005.

**4. What I can check.** For 110 of the 140 redshifts, the Repo number appears in a PDF that I have, although not always in the paper that measured it. The other 30, with the papers that would confirm them: Connor2025 (9), Pastor-Marazuela2026 (6), Bhardwaj2024a (4), and one each from Niu2022, Law2020, Michilli2023, Ibik2024a, Ravi2023b, Chen2025, Bhardwaj2021b, Springbob2005, Cassanelli2023, McKinven2025 and Caleb2025. I would fill these from the sheet and list them as not checked, as for `P_Ox_ref`.

**5. Errors.** The sheet has `err_z` for most hosts, and the Repo has none. We could fill `z_err` at the same time. I suggest leaving that for the Missing data prompts, except for 20190614D.

#### Questions

- **QP21. `z_ref`.** Do you agree with the column, the JSON key and the check in the build (point 1)? I would fill the column now, and add the build code to prompt 9, as for `P_Ox_ref`.
>A. Yes, that is good

- **QP22. Photometric redshifts.** Do you agree with `z_type` and `z_err` (point 2)? Without this, 20190614D has to be left out of the rebuild.
>A. Yes, add `z_type`

- **QP23. The rule.** Should `z_ref` name the paper that made the measurement (point 3)? The alternative is the FRB paper that we took the number from, which is easier to check but hides the original source. If you agree, please correct the table where you know better.
>A. Yes, name the paper that made the measurement.

- **QP24. 20190711A.** Do you remember the source of 0.52172? It is probably your own measurement: the old build code says "JXP estimated from X-Shooter; should be improved", for 0.522. If not, I recommend 0.522 (Heintz2020).
>A. I am sure it is my own measurement.  Use it and reference Heintz2020.

#### Answers to prompt 3c (2026-12-29, Claude Opus 5.6)

**`public_hosts.csv` now tracks the origin of the redshifts.** There are three new columns after `z`; no redshift and no other column changed. The build does not use them yet: that is now in prompt 9 (ii-b).

| Column | Content |
|---|---|
| `z_ref` | The paper that made the measurement, for all 140 hosts with a `z` |
| `z_type` | `spec` (136), `phot` (3: 20190614D, 20240119A, 20240229A), `eff` (1: M81) |
| `z_err` | Only for 20190614D (0.115, from its JSON), so that the rebuild does not lose it |

**Two redshifts in the Repo are photometric, and were taken as spectroscopic.** Connor2025, Table 1, marks 20240119A and 20240229A as photometric. The sheet lists both as spectroscopic, with a "Photo-z (?)" note for the second. For 20240119A the paper also contradicts itself (QP25).

**The three new papers**

| Paper | Redshifts | P(O\|x) |
|---|---|---|
| Connor2025 (9 hosts) | 8 agree with its Table 2; 20240119A, see QP25. Table 1 has 0.5535 for 20230814B (Table 2: 0.553, under the name 20230814A) | All 9 agree |
| Pastor-Marazuela2026 (6 with z) | All agree | All 8 agree |
| Bhardwaj2024 (4) | All agree. The one of 20190425A is from SDSS | Did not run PATH; blank in the Repo |

So 109 of the 129 published `P_Ox` values are now checked against a PDF (92 before).

**How well the 140 references are checked**

| Check | Hosts |
|---|---|
| Value read in the paper itself, as printed there | 110 |
| Value confirmed in the SDSS database (DR16, DR17) | 4: 20190425A, 20190608B, 20191106C, 20240201A |
| Value read only in a later paper or NED, not in the paper named | 16: 20171020A, 20180916B, 20181112A, 20190303A, 20190523A, 20200223B, 20201124A, 20210117A, 20210410D, 20220529A, 20231206A, 20231229A, 20231230A, 20240209A, 20240210A, 20250316A |
| Not checked, no PDF | 10: 20180814A, 20181030A, 20190417A, 20190520B, 20190614D, 20210603A, 20220912A, 20221022A, 20240114A, 20240304B |

**Where I departed from the sheet or from the table in prompt 3b.** All follow from your rule (QP23):

| Host | `z_ref` | Reason |
|---|---|---|
| 20190608B | `Ahn2012` (prompt 3b: Bhandari2020) | SDSS DR9, according to Bhandari2020a |
| 20191106C | `Alam2015` (prompt 3b: Ibik2024) | SDSS DR12, according to Ibik2024 |
| 20190425A | `Abdurrouf2022` (sheet: Bhardwaj2024a) | SDSS DR17, according to Bhardwaj2024 |
| 20200223B | `Cui2012` (sheet: Ibik2024) | LAMOST DR5; Cui2012 is the telescope paper that Ibik2024 cites |
| 20210320C, 20210807D, 20211203C, 20220105A | `Gordon2023` (sheet: Shannon2025) | Its Table 2 lists the spectra as its own |
| 20210117A | `Bhandari2023` (sheet: Shannon2025) | According to Table 2 of Gordon2023 |
| 20191001A | `Heintz2020` (sheet: Bhandari2020b) | Same source; Heintz2020 describes the measurement |

20190711A keeps your 0.52172, with `Heintz2020`.

**Other points**
- **20240201A:** the text of Shannon2025 has z = 0.047279, but its tables have 0.042729. SDSS confirms the Repo value, 0.042729.
- **For later:** Table 1 of Connor2025 has very different redshifts for two Sharma2024 hosts: 20221027A (0.229, against 0.5422) and 20231120A (0.070, against 0.0368). I kept the Sharma2024 values, which the sheet also has.
- **20230503E** has no z in the Repo, but a photometric one in Pastor-Marazuela2026 (0.32 ± 0.15). With `z_type` it could now be added, in the Missing data prompts.
- `reconcile_lib/cmp_host.py` now uses `z_ref` as the Repo reference of z.

#### Questions

- **QP25. 20240119A.** Table 1 of Connor2025 has 0.3700 (photometric), and Table 2 has 0.3760, without a mark. The Repo and the sheet have 0.376; a note in the sheet says that the value was corrected to 0.3700, but the cell was not. Which one do you want? You could ask Liam Connor. The PDF is arXiv v2, so the published version may have settled it. I left 0.376.
>A. Use 0.370.  Reference Connor2025.

- **QP26. Errors of the two photometric redshifts.** Connor2025 gives none for 20240119A and 20240229A. Shall we leave `z_err` blank for them? I recommend yes.
>A. Yes, leave them blank.

#### Answers to prompt 4 (2026-12-29, Claude Opus 5.6)

**Result.** Of the 12 positions, 5 should stay, 6 should change, and 1 is still open, although its Repo value is wrong. None of it changes a P(O|x), and only two offsets change by much. No Repo data are changed; `decision` and `decided_by` are yours (QP27).

| Host | Shift | Verdict | Why | Offset now → new |
|---|---|---|---|---|
| 20231229A | 12.3″ | keep sheet | The Repo has the position printed in CHIME2025, but it is a spot in the outer disk of UGC 1234. The sheet has the nucleus | **18.3″ → 9.3″** (7.3 → 3.7 kpc) |
| 20221022A | 6.8″ | **still open** | The Repo has a Milky Way star, not the galaxy. The sheet is about 4″ off too | 19.5″ → about 20″ |
| 20220610A | 0.77″ | neither | HST resolves the host (Gordon2024). The sheet has the position of the burst | 0.75″ → 0.18″ (6.2 → 1.5 kpc) |
| 20171020A | 4.6″ | keep sheet | LeeWaddell2023 and NED (1.0″) support the sheet. I found no source for the Repo value | 1109″ → 1113″ |
| 20211203C | 0.53″ | keep sheet | Gordon2025, Shannon2025 and the Repo's PATH table all have the sheet position | 0.74″ → 0.60″ |
| 20240312D | 0.50″ | keep sheet | The Repo is what Gordon2025 prints, but the nucleus and NED are at the sheet position | 6.88″ → 6.48″ |
| 20250613A | 0.63″ | keep sheet | The Repo is what Dial2026 prints, but the galaxy is 0.04″ from the sheet in the image that the paper used | 0.41″ → 0.27″ |
| 20181030A | 4.6″ | keep repo | The Repo is near the nucleus of NGC 3252 (NED 1.1″) | 50.5″ |
| 20200120E | 1.7″ | keep repo | The Repo has the nucleus of M81 (NED 0.02″) | 1175″ |
| 20230718A | 1.4″ | keep repo | The sheet has the H I position of Glowacki2024, not AllWISE as it says | 2.68″ |
| 20180301A | 0.83″ | keep repo | The Repo position gives the offset of Bhandari2022 (10.2 kpc) | 2.08″ |
| 20220319D | 0.54″ | keep repo | NED and Pan-STARRS are within 0.1″ of the Repo | 9.24″ |

The offsets are the distance from the Repo's FRB position to the host (`ang_best`).

**Does it matter?**
- **For the offset:** clearly for 20231229A and 20220610A. For the other hosts the change is smaller than the FRB error. For 20171020A and 20181030A the FRB error (1008″ and 78″) makes any host position good enough.
- **For P(O|x):** no value needs to change. I did not run PATH again. The published values stand, and in each field the same galaxy is still the host. 20220610A needs a decision (QP28).

**The three cases to look at**

- **20231229A.** Pan-STARRS splits this spiral into several detections. The position in CHIME2025, Table 2, is one of them, 12″ south of the nucleus. The text of the paper says that the host is UGC 1234, and NED puts UGC 1234 at the sheet position (0.5″). **The photometry in our host JSON is affected too:** its Pan-STARRS magnitudes (r = 15.35) are of that detection, while the paper has 14.27 for the galaxy.
- **20221022A.** The Repo position is the one in NED. Gaia DR3 has a star there (0.1″; G = 11.96, parallax 2.0 mas). McKinven2025 says that the galaxy is blended with this star, TYC 4624-565-1. With the star masked, I measure a centre on the Pan-STARRS image at about 03h14m20.0s +86d52m01s, uncertain by about 2″. The preprint prints no host position.
- **20220610A.** Ryder2023, Table 1, lists 23:24:17.569 −33:30:49.37 as a property of the burst, and the sheet entered it as the host. The Repo has the centre of the blended light in ground-based images, as Muller2026 and Shannon2025 do. HST shows several galaxies, and Gordon2024 names one, G1, as the host.

**What applying the changes needs (for prompt 9)**
- **Literature tables:** the build finds a host in them by position, within 1″. So `leung2025b_cigale_derived.csv` (20231229A) and `mahony2018_derived.csv` (20171020A) must get the new position too. Otherwise the build silently drops their M* and SFR.
- **`--keep-photom`** stops when a host moves by more than 0.5″, which is the case for all seven. 20231229A, 20211203C and 20220610A have photometry in their JSONs, so they need new survey queries. The other four have none.

**Papers**
- **Please download [`McKinven2025.pdf`](https://www.nature.com/articles/s41586-024-08184-4)**, the published version. It is the only one needed to close this prompt.
- **I read the arXiv versions of eight papers that are not in the folder:** [Mahony2018](https://arxiv.org/abs/1810.04354), [LeeWaddell2023](https://arxiv.org/abs/2305.17960), [Bhardwaj2021a](https://arxiv.org/abs/2103.01295), [Bhardwaj2021b](https://arxiv.org/abs/2108.12122), [Kirsten2022](https://arxiv.org/abs/2105.11445), [Law2024](https://arxiv.org/abs/2307.03344), [Ibik2024a](https://arxiv.org/abs/2409.11533) and [Gordon2024](https://arxiv.org/abs/2311.10815). For McKinven2025 I read [the preprint](https://arxiv.org/abs/2402.09304), and Wang2025b is [ATel 17257](https://www.astronomerstelegram.org/?read=17257). You need these PDFs only for your folder; Bhardwaj2021a, Kirsten2022 and Ibik2024a (possibly the Repo's Ibik2024b) are cited again in prompt 7.
- **Images and catalogues used as a check:** NED, Gaia DR3, Pan-STARRS, Legacy Survey and DECaPS2. VizieR, SIMBAD, IRSA and the NOIRLab Data Lab did not respond.

#### Questions

- **QP27. The verdicts.** Do you approve the 10 rows other than 20220610A and 20221022A, and shall I sign them with your initials? For 20231229A, 20240312D and 20250613A this means leaving the printed position of the paper for the centre seen in the images. For the last two the change is small, so keeping the printed position is also defensible.
>A.  Yes, sign them.  And it is ok to move to the centers measured from the images in all cases.

- **QP28. 20220610A.** Do you want G1 (Gordon2024) as the host position? I recommend yes: it is the galaxy that the paper identifies. One drawback is that our photometry and P(O|x) = 1 are for the blended system. For G1 alone, Gordon2024 finds 0.87.
>A.  Yes, use G1.

- **QP29. 20221022A.** If the published McKinven2025 has no position either, shall I use my measured centre, with a note in `Comments`? I recommend yes. The present value is a star.
>A. Yes.

- **QP30. The position in CHIME2025.** Do you want to tell the CHIME authors about 20231229A? Their optical magnitude and stellar mass may be for the whole galaxy, but the printed position is not its centre.
>A.  I will relay the message.

#### Answers to prompt 4b (2026-12-29, Claude Opus 5.6)

**Your answers are applied.** All 12 host position rows are signed `approve`, `JXP`, and seven positions changed in `public_hosts.csv`. The reference column is only proposed below; nothing of it is done.

| Host | New `Coord` | Moved by | Offset from the FRB |
|---|---|---|---|
| 20171020A | 22h15m24.750s -19d35m07.01s | 4.6″ | 1109″ → 1113″ |
| 20211203C | 13h38m15.030s -31d22m48.50s | 0.53″ | 0.74″ → 0.60″ |
| 20220610A | 23h24m17.573s -33d30m49.725s (G1) | 0.79″ | 0.75″ → 0.18″ |
| 20221022A | 03h14m22.06s +86d51m58.6s | 5.8″ | 19.5″ → 21.7″ |
| 20231229A | 01h45m51.810s +35d06m39.19s | 12.3″ | 18.3″ → 9.3″ |
| 20240312D | 03h26m29.474s -54d35m57.12s | 0.50″ | 6.88″ → 6.49″ |
| 20250613A | 04h36m33.016s -44d31m58.49s | 0.64″ | 0.41″ → 0.27″ |

**20221022A: a better centre than the one I gave in prompt 4.**
- The published McKinven2025 prints no host position either, so I used a measured centre (QP29). But my provisional one (03h14m20.0s +86d52m01s) was 3″ off: I had measured it on a JPEG image.
- I fitted the galaxy on the Pan-STARRS r and i FITS images, with the star masked. The two bands and three mask sizes agree within 0.4″.
- **Independent check:** Fig. 1e of the paper draws an ellipse around the galaxy. I converted its centre to coordinates with 24 Gaia stars of the figure, and it is 0.3″ from my value.
- The sheet is 1.7″ off, not 4″ as I wrote. The verdict is now `neither`. The method is described in `Comments`.

**Not changed yet**
- **Two literature tables** still have the old positions of 20171020A and 20231229A. If you rebuild these two hosts before prompt 9, they lose their stellar mass (and the SFR of 20171020A). I added the fix to prompt 9 (i).
- **The host JSONs** have the old positions until the rebuild.

**The reference of the host positions: for discussion**

**1. The column.** I propose `Coord_ref` in `public_hosts.csv`, next to `Coord`, with one code per host. The build writes it to the JSON as `"coord_ref"`, next to `ra` and `dec`, and stops if a host has none. This needs a small change in `frbgalaxy.py` (read and write one more key), besides `build_hosts.py`.

**2. The rule.** `Coord_ref` names the source of **the position that is in the Repo**. I would use the sheet's `ref_coords` where the two positions agree, and another code where they do not. The Repo's codes are used, for example `Leung+2025` for the sheet's `CHIME2025`.

| Group | Hosts |
|---|---|
| The sheet's `ref_coords` | 112 |
| `Mannings2021` (point 3) | 8 |
| Another code (point 4) | 27 |
| Not in the sheet: 20231020A, `Leung+2025` | 1 |

Of the 112, 76 are printed in the PDF of the paper named (within 0.2″), and 27 match only the Repo's literature table of that paper. I could not confirm nine: 20180301A, 20190208A, 20190425A, 20191228A, 20200223B, 20221106A, 20231123B, 20240210A and 20240304B. For most of these the paper is missing, or its printed position is rounded or differs by 0.3 to 0.9″.

**3. Eight hosts where the build ignores `Coord`.** For 20121102A, 20180916B, 20180924B, 20190102C, 20190608B, 20190711A, 20190714A and 20191001A, the build replaces the position by the HST one of Mannings2021. So the JSON does not have the position of `public_hosts.csv`, although they differ by 0.2″ at most. I recommend putting the HST positions into `public_hosts.csv` too, with `Mannings2021`, so that table, JSON and reference agree.

**4. The 27 hosts with another code**

| Code | Hosts | Reason |
|---|---|---|
| `Gordon2023` | 20210807D, 20211127I, 20211212A, 20220105A | Repo position; the sheet has Pan-STARRS or Shannon2025 |
| `Muller2026` | 20230526A, 20230902A, 20231230D | Printed there, or in its Repo table (20231230D) |
| `Gordon2025` | 20240201A, 20240615B | Printed there; the sheet has Pan-STARRS or Cutri2013 |
| `Sharma2024` | 20220319D, 20221219A | Its Repo table; the sheet has Law2024 or Legacy Survey |
| `Gordon2024` | 20220610A | G1 |
| `LeeWaddell2023` | 20171020A | Mahony2018 prints only a catalogue name |
| `Law2024` | 20220920A | Printed there; the sheet says Sharma2024 |
| `Bhardwaj2021b` | 20181030A | Its Repo table |
| `Fong2021` | 20201124A | Its Repo table; the sheet has Xu2022 |
| `Cassanelli2023` | 20210603A | Its Repo table; the sheet has Pan-STARRS |
| `Deller2026` | 20210912A | Its Repo table |
| `Li2025` | 20220529A | Its Repo table; the sheet has Dong2026 |
| `Bhardwaj2025` | 20240114A | Its Repo table; the sheet has Tian2024 |
| `Eftekhari2025` | 20240209A | Its Repo table; Gordon2025 is 0.17″ away |
| `NED` | 20200120E | The nucleus of M81 |
| `FRB_IMG` | 20221022A, 20230718A, 20231229A, 20240312D, 20250613A | See point 5 |

**5. A code for positions that no paper prints.** `FRB_IMG` would mean "centre of the galaxy in survey images, adopted by the FRB Repo", like `FRB_PATH` for P(O|x). The survey would be named in `Comments`: Pan-STARRS for 20221022A and 20231229A, Legacy Survey for 20240312D and 20250613A, DECaPS2 for 20230718A. I measured only 20221022A myself. For the other four I confirmed the adopted value on the images, to 0.3″ or better.

#### Questions

- **QP31. `Coord_ref`.** Do you agree with the column, the JSON key `coord_ref` and the check in the build (point 1)? I would fill the column next, and add the build code to prompt 9.
>A. Yes, use that

- **QP32. The rule and the codes.** Do you agree with points 2, 4 and 5? Please correct the table where you know better. The alternative is to copy `ref_coords` for all hosts, but for these 27 it would name a paper that does not give our position.
>A. I agree with points 2, 4 and 5.

- **QP33. The eight HST hosts.** Shall I put the Mannings2021 positions into `public_hosts.csv` (point 3)? I recommend yes. It changes no JSON.
>A. Yes, put those in public_hosts.csv.

- **QP34. P(O|x) of 20220610A.** The host position is now G1, but `P_Ox` is still 1 (`FRB_PATH`), which is for the blended system. Shall I change it to 0.87 with `Gordon2024`, its value for G1? I recommend yes, so that both numbers describe the same galaxy.
>A.  No, keep it as 1

#### Answers to prompt 4c (2026-12-29, Claude Opus 5.6)

**The host positions are done.** `public_hosts.csv` has a `Coord_ref` for all 148 hosts, and the two literature tables have the new positions.

| File | Change |
|---|---|
| `public_hosts.csv`, `Coord_ref` | New column after `Coord` (QP31, QP32) |
| `public_hosts.csv`, `Coord` | The HST positions of Mannings2021 (QP33). Seven hosts move, by 0.2″ at most; 20121102A already had it |
| `public_hosts.csv`, `Comments` | The survey used, for the other four `FRB_IMG` hosts: 20230718A, 20231229A, 20240312D, 20250613A |
| `mahony2018_derived.csv` | 20171020A: 333.853125, -19.585281 |
| `leung2025b_cigale_derived.csv` | 20231229A: 26.465875, 35.110886 |

- **QP34:** `P_Ox` of 20220610A stays 1 (`FRB_PATH`).
- **Codes that are not papers:** `FRB_IMG` is a galaxy centre in survey images, adopted by the FRB Repo; `NED` is the NED position (M81).
- **`Ibik2024b`** is the Repo's code for the sheet's `Ibik2024a` (20190417A). `Coord_ref` uses the Repo's codes, as `z_ref` does.

**Literature tables.** I compared which rows of all the tables in `all_refs.csv` match each host within 1″, before and after. No host loses a match, and 20171020A and 20231229A have theirs again. I changed only these two tables. Those of 20211203C, 20220610A and 20250613A keep their published positions, 0.5 to 0.6″ from the new `Coord`; the build still finds them.

**Still open**
- **The build does not use `Coord_ref` yet.** I added this to prompt 9, as (ii-c).
- **The host JSONs** of the seven hosts of prompt 4b have the old positions until the rebuild. 20231229A, 20211203C and 20220610A need new survey queries.
- **Nine references are not confirmed** against a paper or its table; they are listed in the answers to prompt 4b.

No new questions.

#### Answers to prompt 5 (2026-12-29, Claude Opus 5.6)

**Result.** Of the 15 rows, 12 should stay as in the Repo, 2 should go back to the sheet value, and 1 needs a value that neither has. All three changes are ellipses from Shannon2025. No Repo data are changed; `decision` and `decided_by` are yours (QP35).

**Rows to change**

| FRB | Repo now | Sheet | Shannon2025, Table A2 | Verdict |
|---|---|---|---|---|
| 20220501C | 0.44 × 0.43, PA 66.8 | 0.42 × 0.42 | 0.42 × 0.42, PA 66.8 | keep sheet |
| 20240201A | 0.457 × 0.432, PA −30.0 | 0.52 × 0.46 | 0.52 × 0.46, PA −30.0 | keep sheet |
| 20210807D | 0.5 × 0.5 | 0.4 × 0.4 (Woodland2023) | 0.6 in RA, 0.6 in Dec, no PA | neither: 0.6 × 0.6 |

- **20220501C and 20240201A.** The Repo had the paper values until your commit `d5fbc4b8` (2026-02-11), which entered new numbers for 28 ASKAP FRBs. For the others, position and ellipse now agree with the paper, apart from 20210912A, which you have since moved to Deller2026. For these two, they are in no version of Shannon2025 (journal, arXiv v1 and v2). The positions moved too, by 0.17″ and 0.22″, so position and ellipse should go back together (QP36).
- **20210807D.** The position is the one of Shannon2025, but I found no paper with 0.5.

**Rows to keep**

| FRB | Quantity | Repo (keep) | Sheet | Shift |
|---|---|---|---|---|
| 20191001A | position, ellipse | Shannon2025: 0.46 × 0.43, PA 81.9 | Woodland2023: 0.27 × 0.19, PA 79 | 0.34″ |
| 20210117A | position, ellipse | Shannon2025: 0.42 × 0.42, PA 73 | Bhandari2023: 0.13 × 0.12 | 0.27″ |
| 20230718A | position, ellipse | Shannon2025: 0.61 × 0.60, PA −20.4 | Glowacki2024: 0.39 × 0.37, PA −2.3 | 0.92″ |
| 20210912A | position, ellipse | Deller2026: 0.31 × 0.30, PA 66 | Shannon2025: 0.44 × 0.43, PA 66.2 | 0.52″ |
| 20210807D | position | Shannon2025 | Woodland2023 | 1.12″ |
| 20190608B | ellipse | Day2021: 0.38 × 0.35, PA 90 | Day2021, rounded: 0.4 × 0.38, PA 0 | – |
| 20190714A | ellipse | Day2021: 0.55 × 0.39, PA 90 | Heintz2020: 0.4 × 0.3, PA 90 | – |
| 20231226A | ellipse | Shannon2025: 0.51 × 0.48, PA −13.2 | 0.53 × 0.49, in no version of the paper | – |

- **Why the Repo:** it has the later reduction in each case. The sheet has the discovery paper, or Shannon2025 where Deller2026 has improved on it.
- **20191001A:** Bhandari2020b and Day2021 applied the Dec correction (0.81″) in the wrong direction, as Woodland2023 notes. Repo and sheet are both corrected.
- **20190608B:** the long axis is along RA (0.38). The sheet took the Dec error as 0.4, which is 0.35 rounded up, and so exchanged the axes.

**What each paper gives for the ellipse**

| Paper | Statistical and systematic | Confidence level | Position angle |
|---|---|---|---|
| Shannon2025, Table A2 | Total only, no split. For the FRBs taken from Day2021 it lists the **systematic part only** | 1σ, stated in a figure caption, not in the table | East of North |
| Day2021, Table 3 | Total and systematic. The systematic part is scaled by 1.79; the statistical part is not printed | 1σ | None. Errors in RA and Dec, so PA is 90 if RA is larger, else 0 |
| Deller2026, Sect. 2.1 | Total, with the error of the RACS correction | 1σ | 66°, used as East of North |
| Woodland2023, Table 2 | Total (stat + sys) | 1σ | 79° for 20191001A |
| Glowacki2024, Sect. 2.1 | Total | 1σ | −2.3° |
| Bhandari2023 | Both: about 0.1″ statistical, 0.08″ systematic | 1σ (figure caption) | None (RA and Dec) |
| Heintz2020 | Both, added in quadrature | 1σ | None (RA and Dec) |
| Marnoch2023 | Total | 68% | None (RA and Dec) |
| Scott2025 | **Has no positions or ellipses** | – | – |

The Repo uses the same convention: 68%, PA East of North, statistical and systematic parts added in quadrature. For 20190608B and 20190714A it has both parts, so its ellipse is slightly larger than the one in Shannon2025. That is right.

**Does it matter?** Hardly. With the paper positions, the offset of 20220501C goes from 0.30″ to 0.13″, inside its error, and that of 20240201A from 3.33″ to 3.22″. I did not run PATH again.

**All the other ASKAP FRBs.** I compared every ASKAP row of `FRBs_base.csv` that is in Table A2. All other positions agree within 0.1″. Outside the 15 rows I found:
- **20190611B, Repo error (Priority 3).** The Repo has the RA and Dec parts mixed, with PA 0. Day2021 has the larger error in RA (1.164″), so the sheet is right: 1.164 × 1.1, PA 90. The sizes differ by less than 0.02″.
- **20191001A, references.** They list `Shannon2023`, which is in no list of papers. The values are those of Shannon2025, so I take it as a typo (QP37).
- **Sheet errors, for the Italian group:** 20200906A has PA −39, the paper +39. 20240208A has the position of arXiv v1, which v2 and the journal replaced (4.8″ away); its ellipse is the new one.

**Papers.** You do not need to download anything for this prompt. I read the arXiv versions of six papers, which you need only for your folder: [Bhandari2020b](https://arxiv.org/abs/2008.12488), [Bhandari2023](https://arxiv.org/abs/2211.16790), [Day2020](https://arxiv.org/abs/2005.13162), [Marnoch2023](https://arxiv.org/abs/2307.14702), [Woodland2023](https://arxiv.org/abs/2312.01578) and [Deller2026](https://arxiv.org/abs/2612.26082).

#### Questions

- **QP35. The verdicts.** Do you approve the 15 verdicts, and shall I sign them with your initials?
>A.  I approve; please sign them with JXP

- **QP36. 20220501C and 20240201A.** Where did the values of `d5fbc4b8` come from? If they are a newer CRAFT reduction, we could keep them, but they need a reference. If not, I recommend going back to Shannon2025 for both position and ellipse. The verdicts assume this.
>A. They were provided to me by Ryan Shannon.  But the paper supersedes them.

- **QP37. Two small fixes in `FRBs_base.csv`.** Shall I add them to the changes: `Shannon2023` → `Shannon2025` for 20191001A, and the ellipse of 20190611B as in Day2021? I recommend yes.
>A.  Yes.

#### Answers to prompt 5b (2026-12-29, Claude Opus 5.6)

**Done.** `FRBs_base.csv` has the agreed ASKAP values and a new column, `Coord_ref`, filled for all 236 FRBs. You wrote "host coords"; I took this to mean the FRB positions and ellipses of prompt 5, and changed no host position.

**Values changed**

| FRB | Position | Ellipse | Source |
|---|---|---|---|
| 20220501C | 352.379112500 −32.490730556 → 352.379166667 −32.490722222 | 0.44 × 0.43 → 0.42 × 0.42 | Shannon2025 |
| 20240201A | 149.905608333 14.087972222 → 149.905583333 14.088027778 | 0.457 × 0.432 → 0.52 × 0.46 | Shannon2025 |
| 20210807D | as before | 0.5 × 0.5 → 0.6 × 0.6 | Shannon2025 |
| 20190611B | as before | 1.170 × 1.117, PA 0 → 1.164 × 1.1, PA 90 | Day2021 |

**20190611B** now has the total error only. The statistical part is larger in Dec and the systematic part in RA, and the Repo has one angle for both, so it cannot hold the split.

**The new column `Coord_ref`**
- **Meaning:** the paper that the present position and ellipse come from. It stands after `dec`, and uses the Repo's codes, as `Coord_ref` of `public_hosts.csv` does.
- **184 of the 236 are checked against the paper.** I found the Repo position in the text or table of the paper named, including all 83 of `Leung+2025` and all 52 ASKAP FRBs except 20251019A.
- **The other 52 are not checked.** For most, the paper is the only one that the Repo lists, or the notes in `add_frbs.md` name it. The largest group is `Sharma2024` (19 FRBs): its positions are not in the PDF, and I rely on the sheet, which cites the same paper.
- **Two parts from different places:** the ellipse of 20181112A is the one of Prochaska2019 scaled by the factor of Day2021 (1.79). I put `Day2021`. For 20250227A and 20250316A the ellipse is in Dong2026, but the position, with more digits, is the one in [Simha2026](https://arxiv.org/abs/2610.07325), so I put `Simha2026`.

**`refs` changed for seven FRBs,** so that each `Coord_ref` is also in `refs`:
- 20191001A: `Shannon2023` → `Shannon2025` (QP37).
- 20191228A, 20200430A, 20200906A: `Shannon2025` added.
- 20220825A: `Law2024` added.
- 20250227A, 20250316A: `Simha2026` added. This code is new in the Repo.

**Decisions.** The 15 rows are signed `approve`, `JXP`.

**Not done yet**
- **The FRB JSONs** still have the old values, and the host JSONs of the four FRBs above have offsets from them. Prompt 9 rebuilds both. I built nine of the FRB JSONs in a scratch folder as a test, and they have the new values.
- **The build does not write `Coord_ref` to the JSONs.** I added this to prompt 9, as (ii-d).
- **P(O|x)** was not computed again for the four FRBs. The published values stand.

#### Questions

- **QP38. 20250316A.** The sheet cites `Cook2025` for this position, with one more digit (0.07″ from ours), and Simha2026 says that it took the position from CHIME/FRB Collaboration (2025). Shall I use that original paper in prompt 6? I recommend yes. I would need the PDF.
>A.  it is fine to use Simha2026.

#### Answers to prompt 6 (2026-12-29, Claude Opus 5.6)

**Result.** Of the 15 rows, 11 should stay as in the Repo and 4 should take the sheet value. I also found a few errors outside the 15 rows (QP40), and a question about the confidence level of the DSA errors (QP42). No Repo data are changed; `decision` and `decided_by` are yours (QP39). As you answered in QP38, `Simha2026` stays for 20250316A.

**Rows to change (keep sheet)**

| FRB | Repo ellipse | Paper | Why |
|---|---|---|---|
| 20221022A | 18 × 14 | McKinven2025: 22 × 14 | The Repo read the RA error as seconds of time. Note b of Table 1 says that it is in arcsec on the sky |
| 20201123A | 30 × 30 | Rajwade2022: 25 × 25 | 30″ is not in the paper |
| 20221116A | 1 × 1 | Sharma2024, supplement: 1.0 × 0.6 | – |
| 20230814B | 1.7 × 0.5 | Connor2025: 1.70 × 0.39 | The Repo cites Connor2025 for the position. Ocker2026 has 0.5 |

**Rows to keep**

| FRB | Quantity | Repo (keep) | Sheet |
|---|---|---|---|
| 20181220A | position, ellipse | Bhardwaj2024: 28 × 20 | Amiri2023: 27 × 18, 27.6″ away |
| 20181223C | position | Bhardwaj2024 | Amiri2023, 13″ away |
| 20190110C | position, ellipse | CHIME2023, all bursts: 21.9 × 19.7 | Amiri2023, one burst: 26 × 25, 8.3″ away |
| 20200223B | ellipse | CHIME2023, 90% error / 1.645: 17.5 × 15.3 | The 90% error, rounded: 30 × 30 |
| 20190208A | ellipse | Hewitt2024b, 260 mas (2σ) / 2: 0.13 × 0.13 | 0.265 × 0.127: a fit to the map that the paper says is not a confidence ellipse |
| 20220529A | ellipse | Li2025, VLA: 0.3 × 0.3 | Dong2026, CHIME Outriggers: 1.39 × 0.64 |
| 20231025B | ellipse | CHIME2025: PA 9.95 | PA 9.2 |
| 20231025C | ellipse | CHIME2025: PA 9.23 | PA 10.0 |
| 20240209A | ellipse | Shah2025: 2.12 × 1.08 | 2.13 × 1.9; the 1.9 is not in the paper |

- **20231025B and 20231025C:** the angles are exchanged in the sheet, not in the Repo.
- **20181220A and 20181223C:** two analyses of the same CHIME data that differ by about 1σ or less. Amiri2023 prints more digits, so it is defensible too. I prefer Bhardwaj2024 because it is the paper that identifies the hosts, and the Repo uses it for 20190418A and 20190425A as well.

**The Dong2026 FRBs with rounded positions**
- **No better position found** for 20250206A, 20250410E, 20250507A, 20250515A and 20250704A, in Dong2026 or in a web search. 20250227A and 20250316A already have full positions, from Simha2026.
- **The Repo's error is too large in Dec.** Rounding to 1 s of time matters in RA (3.7 to 5.1″) but only 0.3″ in Dec. The Repo adds the RA value to both axes. The ellipses should be:

| FRB | Repo total | Rounding in RA and Dec apart | Host offset now |
|---|---|---|---|
| 20250206A | 5.3 × 5.1 | 5.3 × 0.9, PA 91 | 2.1″ |
| 20250410E | 5.4 × 5.2 | 5.2 × 1.8, PA 88 | 4.5″ |
| 20250507A | 3.7 × 3.7 | 3.7 × 0.45, PA 90 | 5.6″ |
| 20250515A | 5.0 × 5.0 | 5.05 × 0.5, PA 90 | 10.3″ |
| 20250704A | 4.6 × 4.6 | 4.6 × 0.4, PA 90 | 1.4″ |

- **The offsets are mostly rounding noise,** because the paper's own ellipses are 0.04 to 1.9″. The website should not show them as measurements. The authors have the full positions (QP41).

**Errors outside the 15 rows (QP40).** I checked the DSA rows against the supplement of Sharma2024, which is not in our PDF:
- **20221027A and 20221029A, wrong angle in the Repo.** The larger error (0.8″) is in Dec, so PA is 0, not 90. The sheet is right.
- **20221203A, same problem.** Ocker2026 lists 0.46 in RA and 0.56 in Dec.
- **Three positions differ from the supplement:** 20230124A by 0.89″, 20221027A by 0.25″ and 20230501A by 0.15″. The Repo values are those of the online DSA-110 archive. For 20230124A the offset would go from 1.46″ to 0.64″.
- All other Sharma2024 rows agree with the supplement, in position and ellipse.

**Confidence level of the DSA errors (QP42).** The papers contradict each other on the same numbers:

| Source | What it says |
|---|---|
| Law2024, Table 1 | 1σ, statistical + systematic |
| DSA-110 archive | The 90% ellipse is 2.15 times the value listed (for example 0.63″ for 20220207C). It also calls that value a "full-width at half-max", which does not fit the factor 2.15 |
| Sharma2024, supplement, Table 1 | 90% uncertainties |
| Connor2025, Table 2 | Not stated in the table |

The Repo uses them as 1σ, and I think that is right: two of the three sources agree, and 2.15 is the factor between 1σ and 90% for a two-dimensional Gaussian. If they were 90%, all the DSA ellipses in the Repo would be about twice too large.

**Papers.** You do not need to download anything for this prompt. I read these on arXiv; you need them only for your folder: [Amiri2023](https://arxiv.org/abs/2311.00111), [CHIME2023](https://arxiv.org/abs/2301.08762), [Hewitt2024b](https://arxiv.org/abs/2410.17044), [Li2025](https://arxiv.org/abs/2503.04727), [Shah2025](https://arxiv.org/abs/2410.23374), [Eftekhari2025](https://arxiv.org/abs/2410.23336), [Ocker2026](https://arxiv.org/abs/2611.28250) and [Pandhi2026](https://arxiv.org/abs/2602.22309). Also used: the [supplement of Sharma2024](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08074-9/MediaObjects/41586_2024_8074_MOESM1_ESM.pdf), [Table 2 of Connor2025](https://www.nature.com/articles/s41550-025-02566-y/tables/2) and the [DSA-110 archive](https://code.deepsynoptic.org/dsa110-archive/).

#### Questions

- **QP39. The verdicts.** Do you approve the 15 verdicts, and shall I sign them with your initials and apply the four changes to `FRBs_base.csv`?
>A. I approve the 15 verdicts; sign them with my initials

- **QP40. The errors outside the 15 rows.** Shall I also set PA to 0 for 20221027A, 20221029A and 20221203A, and take the positions of 20230124A, 20221027A and 20230501A from the supplement of Sharma2024? I recommend yes.
>A. Yes

- **QP41. The five rounded Dong2026 positions.** Can you ask the authors for the full positions? Until then, shall I use the ellipses in the table above, so that Dec is no longer blurred? I recommend both.
>A. We will await the final positions to be published.  For now, use the ellipses in the table above, so that Dec is no longer blurred.

- **QP42. The DSA errors.** Shall we keep them as 1σ? I recommend yes, and asking one of the authors of Sharma2024 to confirm.
>A. Yes, keep them as 1 sigma

#### Answers to prompt 6b (2026-12-29, Claude Opus 5.6)

**Done.** `FRBs_base.csv` has the agreed values for 14 FRBs. No `Coord_ref` had to change: each one already names the paper of the new value.

**Positions (QP40)**, from the supplement of Sharma2024:

| FRB | Old | New | Shift | Host offset |
|---|---|---|---|---|
| 20230124A | 231.917 70.968086 | 231.916250000 70.968111111 | 0.89″ | 1.46″ → 0.64″ |
| 20221027A | 130.872 72.100944 | 130.871791667 72.100972222 | 0.25″ | 1.12″ → 1.36″ |
| 20230501A | 340.027083 70.922139 | 340.027166667 70.922172222 | 0.15″ | 0.97″ → 0.83″ |

**Ellipses**

| FRB | Old | New | `Coord_ref` |
|---|---|---|---|
| 20221022A | 18 × 14, PA 90 | 22 × 14, PA 90 | McKinven2025 |
| 20201123A | 30 × 30 | 25 × 25 | Rajwade2022 |
| 20221116A | 1 × 1, PA 90 | 1.0 × 0.6, PA 90 | Sharma2024 |
| 20230814B | 1.7 × 0.5, PA 90 | 1.7 × 0.39, PA 90 | Connor2025 |
| 20221027A, 20221029A | 0.8 × 0.7, PA 90 | 0.8 × 0.7, PA 0 | Sharma2024 |
| 20221203A | 0.56 × 0.46, PA 90 | 0.56 × 0.46, PA 0 | Ocker2026 |
| 20250206A | 5.3 × 5.1, PA 102 | 5.3 × 0.9, PA 91 | Dong2026 |
| 20250410E | 5.4 × 5.2, PA 17 | 5.2 × 1.8, PA 88 | Dong2026 |
| 20250507A | 3.7 × 3.7, PA 1 | 3.7 × 0.45, PA 90 | Dong2026 |
| 20250515A | 5.0 × 5.0, PA 15 | 5.05 × 0.5, PA 90 | Dong2026 |
| 20250704A | 4.6 × 4.6, PA 12 | 4.6 × 0.4, PA 90 | Dong2026 |

- **The five Dong2026 FRBs** now have the total error only: `ee_a_sys` and `ee_b_sys` are blank. The Repo has one angle for both parts, so it cannot hold them apart. The paper's own ellipses are recorded in `reconcile_decisions.csv`. When the full positions are published, replace the position and the ellipse together.
- **The DSA errors** stay as 1σ (QP42). Nothing to change.
- **References:** the check in prompt 6 covered the 19 FRBs with `Coord_ref` = `Sharma2024`, and the three that differed are now corrected. So 203 of the 236 positions are checked against the paper (184 after prompt 5b).

**Decisions.** The 15 rows are signed `approve`, `JXP`. I added 11 signed rows for the changes of QP40 and QP41, which had no row; the file now has 137.

**Not done yet**
- **The FRB and host JSONs** still have the old values. Prompt 9 rebuilds them. I built five of the FRB JSONs in a scratch folder as a test, and they have the new values.
- **P(O|x)** was not computed again. The published values stand.

No new questions.

### More Priority 2

#### Answers to prompt 7 (2026-12-29, Claude Opus 5.6)

**Result.** Of the 16 rows, 8 should stay as in the Repo, 7 should take the sheet value, and 1 should take neither. No Repo data are changed; `decision` and `decided_by` are yours (QP43). DM is in pc/cm³ and RM in rad/m².

**DM (12 rows)**

| FRB | Repo | Sheet | Show | Why |
|---|---|---|---|---|
| 20180924B | 362.16 ± 0.01 (Day2020) | 361.42 ± 0.06 (Bannister2019) | Repo | Same burst. Day2020 fits DM and scattering together, at high time resolution |
| 20190417A | 1378.9 ± 1.4 (Moroianu2026) | 1378.2 ± 0.2 (Fonseca2020, quoted by Michilli2023) | **Sheet** | They agree. The sheet value maximises the burst structure; the Repo value maximises S/N |
| 20201124A | 411 ± 1 (source not found) | 413.52 ± 0.05 (CHIME, quoted by Ravi2022) | **412.0 ± 0.7** (Nimmo2022) | Maximises the burst structure, and is the paper of the position |
| 20210117A | 730 ± 1 (Shannon2025) | 729.1 ± 0.3 (Bhandari2023) | **Sheet** | Maximises the burst structure. Scott2025 also has 729.1 |
| 20220529A | 249.4 ± 3.5 (Li2025, FAST) | 245.6 ± 0.8 (Dong2026) | **Sheet** | The median of the CHIME bursts of Pandhi2026. The DM really changes: it falls by about 0.9 per year, from 246.4 to 243.7 |
| 20220717A | 634.69 ± 0.10 | 637.34 ± 3.52 | Repo | Both are in Rajwade2024. The Repo has the DM corrected for scattering, the sheet the one that maximises S/N |
| 20230124A | 590 (Verdi2026) | 590.6 (Connor2025) | Repo | See below |
| 20230307A | 610.15 (Verdi2026) | 608.9 (Connor2025) | Repo | See below |
| 20230501A | 533.7 (Verdi2026) | 532.5 (Connor2025) | Repo | See below |
| 20230521B | 1345.65 (Verdi2026) | 1342.9 (Connor2025) | Repo | See below |
| 20240312D | 330, no error | 333.8 ± 3.8 (Jahns-Schindler2026) | **Sheet** | That paper lists 330 as the DM of the real-time search, and 333.8 as the fit |
| 20241027B | 323.0, no error | 320 (TNS) | Repo | Dial2026b, [arXiv:2609.21177](https://arxiv.org/abs/2609.21177): 323.0 (+14.5, −12.7). The error should be added |

**The four DSA FRBs.** For these, Connor2025 lists the DM of the real-time search. The DSA-110 archive has 590.574, 608.854, 532.471 and 1342.88, and says that its DMs come from the real-time system; rounded, they are the values of Connor2025. For most other FRBs, Connor2025 and Verdi2026 have the same refined DM. For 20230307A, Ocker2026 gives 610.577 ± 0.005, which also supports the Repo.

**RM (4 rows)**

| FRB | Repo | Sheet | Show | Why |
|---|---|---|---|---|
| 20180916B | −114.6 ± 0.6 (CHIME 2019, quoted by Marcote2020) | −56.14 ± 0.06 (Ng2024, 2024-05-20) | **Sheet** | Different epochs. All ten values from 2022 to 2024 are between −52 and −60 |
| 20200120E | −29.8 ± 0.5 (Bhardwaj2021a, 2020-01-20) | −24.45 ± 0.13 (Ng2024, 2023-10-01) | **Sheet** | Different epochs, nearly stable. Bhardwaj2021a has a further systematic error of 1.0 |
| 20201124A | −613 ± 2 (Kumar2021, April 2021) | −602.01 ± 0.05 (Ng2024, 2021-05-26) | **Sheet** | Different epochs. It changed from −544 to −602 within two months. The Repo value is from the first arXiv version of Kumar2021; the final one has −614 |
| 20220610A | 217 ± 2 (Scott2025) | 215 ± 2 (Ryder2023) | Repo | One burst analysed twice, and the two agree. The Repo uses Scott2025 for the other ASKAP RMs too |

- **No single RM is right for a repeater.** The sheet takes the latest burst in Ng2024. I recommend that rule because it is simple, and because four more RMs to ingest (20190110C, 20190208A, 20190303A, 20200223B) come from the same paper (QP44).
- **The small errors** of these RMs (0.05 to 0.13) are those of one burst. They do not describe the spread between epochs.

**Outside the 16 rows: 20190711A (QP45).** Both sides have 594.6 ± 0.5 from Shannon2025, so it was not a difference. Scott2025 has 587.74 ± 0.03 for the DM that maximises the structure, and Day2020 used 587.87. This burst drifts in frequency, which makes the S/N-maximising DM too high. I compared the other ASKAP FRBs of Scott2025 in the same way: the rest differ by 1.5 or less, or have errors of several units.

**What I could not check**
- **Connor2025:** I read arXiv v2, not the table of the published version.
- **TNS** refuses automated access, so the 320 of 20241027B is not confirmed.

**Papers.** You do not need to download anything for this prompt: I read the missing papers on arXiv, and Nimmo2022 in the journal. For your folder: [Day2020](https://arxiv.org/abs/2005.13162), [Bhandari2023](https://arxiv.org/abs/2211.16790), [Bhardwaj2021a](https://arxiv.org/abs/2103.01295), [Fonseca2020](https://arxiv.org/abs/2001.03595), [Jahns-Schindler2026](https://arxiv.org/abs/2608.10452), [Kumar2021](https://arxiv.org/abs/2109.11535), [Marcote2020](https://arxiv.org/abs/2001.02222), [Michilli2023](https://arxiv.org/abs/2212.11941), [Moroianu2026](https://arxiv.org/abs/2509.05174), [Ng2024](https://arxiv.org/abs/2411.09045), [Nimmo2022](https://doi.org/10.3847/2041-8213/ac540f), [Ravi2022](https://arxiv.org/abs/2106.09710). Li2025, Ocker2026 and Pandhi2026 are linked in the answers to prompt 6.

#### Questions

- **QP43. The verdicts.** Do you approve the 16 verdicts, and shall I sign them with your initials and apply the changes to `FRBs_base.csv`? That is five new DMs, three new RMs, one new `DM_err`, and the papers added to `refs`.
>A. Yes, I approve the 16 verdicts; sign them with my initials

- **QP44. RMs of repeaters.** Do you agree with the rule "the latest burst in Ng2024"? The alternative is to keep the first published value. I recommend the rule, with a note on the website that the RM varies.
>A. That is fine

- **QP45. 20190711A.** Shall I change its DM from 594.6 ± 0.5 to 587.74 ± 0.03 (Scott2025)? I recommend yes. It reverses a change of the data audit of 2026-12-23, which took the value of the survey paper.
>A. Yes, update it using Scott

- **QP46. References for DM and RM.** Shall I add the columns `DM_ref` and `RM_ref` to `FRBs_base.csv`, as we did for `Coord_ref`? I recommend yes: for several of these rows the source was hard to find. For 20241027B the code would be `Dial2026b`, which the Repo already uses for FRBs of arXiv:2609.21177.
>A. Yes, add the columns `DM_ref` and `RM_ref` to `FRBs_base.csv`, and use `Dial2026b` for 20241027B.

#### Answers to prompt 7b (2026-12-29, Claude Opus 5.6)

**Done.** `FRBs_base.csv` has the approved DMs and RMs for nine FRBs, and two new columns: `DM_ref` (all 236 FRBs) and `RM_ref` (the 67 FRBs with an RM).

**Values changed**

| FRB | Quantity | Old | New | Reference |
|---|---|---|---|---|
| 20190417A | DM | 1378.9 ± 1.4 | 1378.2 ± 0.2 | Fonseca2020 |
| 20190711A | DM | 594.6 ± 0.5 | 587.74 ± 0.03 | Scott2025 (QP45) |
| 20201124A | DM | 411 ± 1 | 412.0 ± 0.7 | Nimmo2022 |
| 20210117A | DM | 730.0 ± 1 | 729.1 ± 0.3 | Bhandari2023 |
| 20220529A | DM | 249.4 ± 3.5 | 245.6 ± 0.8 | Dong2026 |
| 20240312D | DM | 330, no error | 333.8 ± 3.8 | Jahns-Schindler2026 |
| 20241027B | DM error | none | 13.6 (DM stays 323.0) | Dial2026b |
| 20180916B | RM | −114.6 ± 0.6 | −56.14 ± 0.06 | Ng2024 |
| 20200120E | RM | −29.8 ± 0.5 | −24.45 ± 0.13 | Ng2024 |
| 20201124A | RM | −613 ± 2 | −602.01 ± 0.05 | Ng2024 |

**The new columns.** Each holds one code: the paper that the present value comes from, which is not always the first paper to give a DM or RM.

- **Codes** are those of `refs`. Where the paper was missing from `refs` I added it. Besides the FRBs in the table, this concerns 20121102A (Spitler2016, Michilli2018), 20181112A (Scott2025), 20210912A (Shannon2025), 20220914A (Sherman2024) and 20240525A (Dial2026b).
- **`TNS`** is used for four DMs that I found in no paper: 20231230D, 20240117B, 20240203C and 20240615B. TNS refuses automated access, so these are not checked. `TNS` is not added to `refs`.
- **`Leung+2025`** is used for 83 CHIME FRBs. The Repo has more digits than the paper: 76 agree within 0.06, and the other seven differ by 0.1 to 0.5 (20230222B, 20230730A, 20231007B, 20231011A, 20231017A, 20231025B, 20231025C).
- **RMs:** I found all 67 in the paper named. For 20220905A, Rajwade2024 has −83.1 in the table (as in the Repo) and −83.81 in the text.

**DMs that do not match their paper.** While looking for the sources I found eight more DMs that are not exactly what a paper gives. I did not change them; `DM_ref` names the paper in the third column. The differences are at most 1.3 pc/cm³.

| FRB | Repo now | `DM_ref` | What the papers have | Proposal |
|---|---|---|---|---|
| 20191001A | 507 ± 0.07 | Bhandari2020b | 507.90 ± 0.07 (structure) and 506.92 ± 0.04 (detection) | 507.90 ± 0.07: the error shows that the Repo value lost its decimals |
| 20191228A | 298 ± 0.05 | Bhandari2022 | 297.5 ± 0.05 | 297.5 ± 0.05 |
| 20200430A | 380, no error | Shannon2025 | 380.1 ± 0.2 | 380.1 ± 0.2 |
| 20210320C | 384.593 ± 1 | Scott2025 | 384.59 ± 0.03; Shannon2025: 384.8 ± 0.3 | 384.59 ± 0.03 |
| 20210912A | 1235 ± 1 | Shannon2025 | 1234.5 ± 0.2; Marnoch2023: 1233.696 ± 0.006; Scott2025: 1233.72 | 1233.696 ± 0.006, `DM_ref` = Marnoch2023 |
| 20211127I | 234.97 ± 1 | Shannon2025 | 234.83 ± 0.08; Scott2025: 234.86 | 234.83 ± 0.08 |
| 20221219A | 706.708 | Verdi2026 | 706.70; 706.708 is the real-time value of the DSA-110 archive | 706.70 |
| 20240525A | 491.23, no error | Dial2026b | 491.23 (+1.19, −0.82) | add the error, 1.0 |

Two smaller points, for which I propose no change: Bhandari2022 prints 577.8 ± 0.02 for 20200906A (Repo 577.84), and 536 (+8, −13) for 20180301A (Repo 536 ± 13).

**The comparison.** The script now shows `DM_ref` and `RM_ref` as the Repo reference, and compares positions with `Coord_ref` instead of `refs`. There are 226 differences, down from 232: seven are gone, and 20190711A is new because the sheet still has 594.6. All DM and RM differences of Priority 2 now have a decision.

**Until the rebuild (prompt 9)** the FRB JSONs still have the old DMs and RMs, and do not have the two new keys. The report lists these FRBs. Prompt 9 now has a step for the new keys (ii-e).

#### Questions

- **QP47. The eight DMs above.** Shall I change them as proposed? I recommend yes. 20191001A and 20210912A are choices between methods; I propose the structure-maximising value, as for 20190711A.
>A.  Yes, please update those

- **QP48. The code `PastorMarazuela2025b`.** The Repo uses it only for 20240619D. Position and DM are both those of [arXiv:2505.08372](https://arxiv.org/abs/2505.08372), whose first author is J. Tian; I. Pastor-Marazuela is second. Shall I rename the code? I recommend `Tian2025b`, because the sheet already uses `Tian2025` for an ATel. For now `DM_ref` has the old code.
>A.  Yes, update the code

#### Answers to prompt 7c (2026-12-30, Claude Opus 5.6)

**Done.** Both updates are in `FRBs_base.csv`. There are no new questions.

**The eight DMs (QP47)**

| FRB | Old | New | `DM_ref` |
|---|---|---|---|
| 20191001A | 507 ± 0.07 | 507.90 ± 0.07 | Bhandari2020b |
| 20191228A | 298 ± 0.05 | 297.5 ± 0.05 | Bhandari2022 |
| 20200430A | 380, no error | 380.1 ± 0.2 | Shannon2025 |
| 20210320C | 384.593 ± 1 | 384.59 ± 0.03 | Scott2025 |
| 20210912A | 1235 ± 1 | 1233.696 ± 0.006 | Marnoch2023 (was Shannon2025) |
| 20211127I | 234.97 ± 1 | 234.83 ± 0.08 | Shannon2025 |
| 20221219A | 706.708, no error | 706.70, no error | Verdi2026 |
| 20240525A | 491.23, no error | 491.23 ± 1.0 | Dial2026b |

**The code (QP48).** `PastorMarazuela2025b` is now `Tian2025b` in `Coord_ref`, `DM_ref` and `refs` of 20240619D, the only FRB that has it. `FRB20240619D.json` keeps the old code until the rebuild; the script knows the old code and reports it.

**The comparison.** There are 228 differences, two more than after prompt 7b: the DMs of 20191001A and 20210912A. The sheet has the detection DM (506.92) for the first and the value of Shannon2025 (1234.5) for the second. Both have a decision, so neither is open.

**One small thing for the rebuild.** The build adds the references of `FRB_pulses.csv` to the JSON. That file still has an old-style code, `Bhandari+2020`, for 20191001A, which should be `Bhandari2020b`. I did not change it.

#### Answers to prompt 8 (2026-12-30, Claude Opus 5.6)

**Done: all 14 rows have a verdict** in `reconcile_decisions.csv`: 8 `keep repo`, 5 `keep sheet`, 1 `neither`. `decision` and `decided_by` are empty. I changed no Repo data.

| FRB | Quantity | Sheet | Repo | Verdict |
|---|---|---|---|---|
| 20220912A | E(B-V) | 0.5311 | 0.203 | keep repo |
| 20221027A | E(B-V) | 0.0216 | 0.0325 | keep repo |
| 20240310A | E(B-V) | 0.0622 | 0.0093 | keep repo |
| 20180301A | Hα, [NII], [OIII] (1e-16) | 3.49, 0.58, 1.13 | 16.97, 4.32, 12.75 | keep sheet (Eftekhari2023) |
| 20180301A | nebular SFR | 1.93 | 3.24 | neither: 1.03, from the new fluxes |
| 20201124A | Hα, [NII], [SII] 6717, 6731 (1e-15) | 7.4, 3.9, 2.9, 2.2 | 5.69, 2.53, 1.08, 0.84 | keep repo (Fong2021) |
| 20221027A | SFR from the SED | 0.56 | 2.55 | keep sheet (Sharma2024) |
| 20221029A | SFR from the SED | 5.21 | 44.93 | keep sheet (Sharma2024) |
| 20191228A | nebular SFR | 0.50 | 0.028 | keep repo, as a lower limit |

**E(B-V).** A new IRSA query at the host positions gives exactly the Repo values: 0.2030, 0.0325 and 0.0093. For 20240310A I found the slip in the sheet: IRSA gives 0.0622 at Dec +44.44, so the minus sign was lost. I did not find where the other two sheet values come from.

**20180301A, line fluxes.** Both sides use the same Keck/DEIMOS spectrum, but the flux scale differs.

- **Repo:** the pPXF fluxes, the same as in Bhandari2022. **Sheet:** Eftekhari2023, which uses the method of Gordon2023. That method normalises the spectrum to the photometry.
- **The Repo fluxes are too bright for the galaxy.** With the *r*, *i* and *z* magnitudes, they need a rest-frame Hα equivalent width of 110 to 210 Å. The fluxes of Eftekhari2023 need 23 to 44 Å. The SFR from the SED (1.91) corresponds to an Hα flux of 10 before any dust, and the Repo has 17.
- **The line ratios agree with this.** Hα/Hβ is 2.18 in Bhandari2022, which is not physical, and 3.53 in Eftekhari2023.
- **This host stands out.** For the eleven other hosts in both tables, the Hα of Bhandari2022 is 0.3 to 1.5 times that of Eftekhari2023. Here it is 4.9 times.

**20180301A, nebular SFR.** The published 1.93 comes from the fluxes that are too bright, lowered by a negative A_V (−0.78). With the fluxes of Eftekhari2023 the Repo code gives A_V = 0.59 and SFR = 1.03. The SED gives 1.91 (+0.64, −0.55).

**20201124A, line fluxes.** The sheet mixes two papers. Its Hα, [NII] and [SII] are from Piro2021 (Table E.1), and its Hβ and [OIII] from Fong2021; the reference in the sheet, Bhandari2022, has only the Fong2021 values. Fong2021 has all the lines from one spectrum, scaled to the *r* magnitude. Hα and [NII] agree within the errors; the [SII] lines of Piro2021 are higher by about 2σ.

**20221027A and 20221029A, SFR from the SED.** The Repo table `sharma2024_orig.csv` is not the published version for these two hosts. Supplementary Table 6 of Sharma2024 has the values of the sheet. I compared all 30 hosts of the Repo table with it: in the other 28, log M*, both SFRs and A_V agree.

| Host | Quantity | Repo table | Published |
|---|---|---|---|
| 20221027A | log M* | 9.94 | 9.47 (+0.07, −0.04) |
| | SFR (100 Myr) | 2.55 | 0.56 (+0.16, −0.09) |
| | A_V, old stars | 0.20 | 0.20 (the same) |
| 20221029A | log M* | 11.03 | 10.59 (+0.14, −0.10) |
| | SFR (100 Myr) | 44.93 ± 0.0001 | 5.21 (+5.54, −2.52) |
| | A_V, old stars | 1.50 | 0.80 (+0.38, −0.26) |

The host JSONs have the total mass formed (`Mtotal`: 1.4e10 and 1.7e11), which is from the old fits too. The paper does not give this quantity.

**20191228A, nebular SFR.** Both sides have the same Hα flux. The published 0.50 needs a large dust correction from an Hβ that is not detected (0.02 ± 0.02), so it has no real basis. The Repo value has no dust correction. The 2σ limit on Hβ gives Hα/Hβ > 5, so A_V > 1.6 and SFR > 0.09. The true value is therefore well above 0.028.

**Papers.** You do not need to download anything for this prompt. For your folder: [Eftekhari2023](https://arxiv.org/abs/2307.03766), [Fong2021](https://arxiv.org/abs/2106.11993) and [Piro2021](https://arxiv.org/abs/2107.14339).

#### Questions

- **QP49. The verdicts.** Do you approve the 14 verdicts, and shall I sign them with your initials? The three questions below are about how to apply them.
>A.  I approve; please sign JXP

- **QP50. Line fluxes of 20180301A.** Shall I add a literature table `eftekhari2023_nebular.csv` with the four lines of this host? `Bad_EM_lines` would change from `Hbeta` to `Hgamma`: the new Hβ is good, and the only pPXF line left would be Hγ, on the old flux scale. I recommend yes. The alternative is to rescale the spectrum to the photometry on `profx` and run pPXF again.
>A. Yes, add a new literature table and proceed as you suggest.

- **QP51. The two hosts of Sharma2024.** Shall I put the published SFR, A_V and stellar mass (as `Mstar`) of 20221027A and 20221029A in `sharma2024_derived.csv`, and blank their `Mtotal`? I recommend yes. The table has no `Mstar` column yet. The other 28 hosts need one too (Missing data: M* of the DSA hosts), so I could add it for all 30 at once.
>A. Yes, do so.

- **QP52. Nebular SFR of 20191228A.** Shall I set `Spec_scaled` to `False` for this host in `public_hosts.csv`? The build then marks the SFR as a lower limit (`SFR_nebular_err` = −998). I recommend yes. The name of the column does not fit well, because the reason here is the dust, so I would explain it in `Comments`.
>A.  Do as you recommend.

#### Answers to prompt 8b (2026-12-30, Claude Opus 5.6)

**Done.** The 14 rows are signed `JXP`, and the approved changes are in the tables. There are no new questions. The host JSONs change at the rebuild (prompt 9).

| File | Change |
|---|---|
| `Literature/eftekhari2023_nebular.csv` (new) | Hα, Hβ, [NII] 6584 and [OIII] 5007 of 20180301A, from Table 3 of Eftekhari2023 (corrected for Galactic extinction). Asymmetric errors are stored as their mean |
| `Literature/all_refs.csv` | The new table, with DOI 10.3847/1538-4357/acf843 |
| `Literature/sharma2024_derived.csv` | New columns `Mstar`, `Mstar_loerr`, `Mstar_uperr` for all 30 hosts. Published SFR for 20221027A and 20221029A, published A_V for 20221029A, and a blank `Mtotal` for both |
| `public_hosts.csv` | 20180301A: `Bad_EM_lines` from `Hbeta` to `Hgamma`. 20191228A: `Spec_scaled` = `False`. Both have the reason in `Comments` |
| `frb/tests/test_build.py` | A new test: the literature fluxes of 20180301A replace those of pPXF, and Hγ is removed |

**What the rebuild will change.** I built these hosts in a temporary folder, without survey queries:

| Host | Quantity | Now | After the rebuild |
|---|---|---|---|
| 20180301A | Hα (1e-16) | 16.97 | 3.49 |
| | nebular SFR | 3.24 | 1.03, with A_V = 0.59 |
| 20221027A | SFR from the SED | 2.55 | 0.56 |
| | log M* | none | 9.47 |
| 20221029A | SFR from the SED | 44.93 | 5.21 |
| | log M* | none | 10.59 |
| 20191228A | nebular SFR | 0.028 | 0.028, marked as a lower limit |
| The 28 other Sharma2024 hosts | log M* | none | 9.24 to 11.21; nothing else changes |

For 20180301A and 20191228A I used a stand-in for the pPXF file, because the real files are only on `profx`.

**Three things to know**

- **`sharma2024_orig.csv` is unchanged.** It still has the older fits of the two hosts. If you run the notebook `Massage_Sharma2024.ipynb` again, it will bring them back into `sharma2024_derived.csv`.
- **The other pPXF results of 20180301A stay in its JSON.** `Mstar_spec` (9.3e10) comes from the spectrum that is too bright, and is 21 times the mass from the SED (4.4e9). It should not be used.
- **Stellar masses against the sheet:** 27 of the 30 agree. The other three are 20220207C (sheet 9.91, table 9.95), 20220319D (9.93, 10.10) and 20221012A (10.99, 10.96). The published table supports the Repo values; the sheet cites Law2024 for the first and the last. They belong to `Missing data`, prompt 1.

#### Answers to prompt 8c (2026-12-30, Claude Fable 5.2)

**The new doc is `website/prompts_build+ingest.md`.** It has everything of prompt 9 and of the four `Missing data` prompts, in 30 small prompts. Here, prompt 9 and the `Missing data` prompts are replaced by a note that points to it. Nothing else changed: no data, no code, no JSON.

**How it guards the JSONs.** Every build follows five rules:

1. **Staging:** a build writes to a folder outside the Repo.
2. **Expected changes:** a file lists, before the build, every JSON key that should change, with the old and the new value.
3. **Audit:** a script compares each staged JSON with the committed one, and sorts every difference into `expected`, `unexpected`, or `expected but missing`.
4. **Promote:** only the JSONs that pass are copied into the Repo.
5. **Small batches:** a pilot of about six hosts first, then batches of at most 40, with one commit each.

If an audit shows anything unexpected, the work stops until you answer.

**The parts**

| Part | What | Prompts |
|---|---|---|
| 1 | Baseline, last table edits, the expected-changes file, the audit tool | 1.1 to 1.4 |
| 2 | FRB JSONs: code for `coord_ref`, `DM_ref`, `RM_ref`; trial; build | 2.1 to 2.5 |
| 3 | Host JSONs: code for `P_Ox_ref`, the redshift keys and `coord_ref`, one prompt each; trial on the laptop; batches | 3.1 to 3.5 |
| 4 | Host JSONs on `profx`: pilot, then batches | 4.1 to 4.5 |
| 5 | The seven hosts that moved, one at a time | 5.1 to 5.3 |
| 6 | Final check | 6.1 |
| 7 | Missing data: DSA stellar masses, plan, one paper at a time, values with no source | 7.1 to 7.7 |

**What differs from the old prompts**

- **The two new scripts** (`build_expected.py`, `build_audit.py`) are not written yet. They are prompts 1.3 and 1.4.
- **The FRB JSONs come first.** They are simpler, and they test the method before any host is built.
- **The seven moved hosts are apart.** `keep_photom` stops for them, and three of them need new survey queries.
- **Each paper of the missing data** is checked in one prompt, and written and built in the next.
- **Questions in the new doc** are numbered `QB1`, `QB2`, and so on.

#### Questions

- **QP53. Order.** The new doc does the rebuild first, and the missing data after it. The changes of the rebuild are already decided, so they are easier to check alone. The cost is that hosts with new literature values are built twice. Do you agree?
>A.  yes, this is fine.

- **QP54. The four moved hosts with no photometry** (20171020A, 20221022A, 20240312D, 20250613A). `keep_photom` stops for them, so they need another option. I recommend building them without any survey query, so that they stay without photometry, like the other 31 hosts of QP8. The alternative is to query the surveys for them now. Which do you prefer?
>A. Build them without any survey query.

### Missing data

### Wrap-up

#### Answers to prompt 1 (2027-01-01, Claude Fable 5.2)

**Both documents are written.** No data, no JSON and no build code changed, and there is no new question.

| File | Content |
|---|---|
| `website/link_sheet_and_repo.md` | Rewritten for the state of today: the agreed mapping, the conventions, the new reference keys, the crosswalk of 13 code pairs, and the 25 FRBs that only the sheet has |
| `website/reconcile_summary.md` (new) | Part 1: what changed in the Repo. Part 2: what is open. Part 3: the sheet cells that look wrong, for Tarraneh and Matteo |

**What changed in the Repo, in short**
- **Decisions:** 148 differences were checked against the papers. The sheet value was taken for 67, the Repo value kept for 53, and a third value went in for 28.
- **Tables:** 5 FRB positions, 16 ellipses, 16 DMs, 21 RMs (17 new), 8 redshifts, 14 host positions and 39 P(O|x).
- **Host JSONs:** stellar masses for 118 hosts (60 before), line fluxes for 50 (17), Galfit sizes for 42 (19), and E(B-V) for all 148.
- **References:** each position, redshift, P(O|x), DM and RM has its own.

**What remains open**
- **Authors:** the 12 questions of `questions_to_ask.md` are not sent. Three hold back 25 values: 15 RMs (Verdi2026), nine lines of 20190520B, and the stellar mass of 20230526A.
- **Preprints:** the values of Dong2026 and Dial2026, and the RM of 20221022A, need a check when the papers are published.
- **Website:** `build_hosts_web.py` does not use the new reference keys yet, and takes nothing from the sheet (`GalID`, `RM_MW`).
- **New FRBs:** the 25 that only the sheet has.
- **Git:** no pull request is open for `web_page_reconcile`.

**The list for Tarraneh and Matteo** has about 75 entries in Part A (errors) and about 20 in Part B (the Repo differs on purpose). The ones that matter most:
- **20231230A** has the P_host and the four line fluxes of 20231230D.
- **Decimal degrees that contradict the sexagesimal columns,** for six hosts and three FRBs. The worst is 20220208A, by 31″.
- **20190102C:** two digits of the DM are exchanged.
- **20171020A:** its nine "fluxes" are line ratios.
- **20180301A and 20190520B:** the RMs are not those of the papers that the sheet cites.

**Two things that I did beyond the prompt**
- **Ran `reconcile_website.py`** after the build of the 36 hosts. No value is open now: 1733 agree, 263 differ (all settled or with nothing to do), and 137 are only in the sheet (112 settled, 25 waiting for authors).
- **Changed two notes of that script.** I took out "possible copy between rows" for 20230526A and 20231226A: Muller2026 has the same SFR and metallicity for both, so the sheet is right. The report now points to the new summary.

**One correction of an earlier count.** The sheet codes `Sharma2025` and `Sharma2026` are still in the December export (20221029A and 20221101B).

#### Answers to prompt 2 (2027-01-01, Claude Opus 5.6)

**`all_refs.csv` is complete: each of the 111 reference codes of papers in the Repo now has a DOI,** or an arXiv number if I found no published version. It had 52 codes, those with a literature table. I added 59: papers that only give a position, redshift, P(O|x), DM or RM, or that are only listed in the `refs` of an FRB or in the `References` of a host. No data and no JSON changed.

**How the new rows look.** They are at the end of the file, with `no_table` in the `Table` column, so the order of the tables is as before:

```
no_table,,Yu2022,10.3847/1538-4365/ac626b
```

**Checks**
- **DOIs:** I looked up every DOI in CrossRef, or the arXiv number on arXiv, and compared author, year and title. The 52 old codes were all right.
- **Build:** a trial build of all 148 hosts gives the same JSONs with the old and the new file.
- **From now on:** the new test `test_references_have_doi` fails if a code is used without a row, or if a row has no DOI.

**Still preprints (7 codes):** Deller2026, Dial2026, Dial2026b, Dong2026, Marnoch2026, Ocker2026 and Verdi2026. Their rows need the DOI when they are published.

**Simha2026 is now published** ([ApJL 1014, L19](https://doi.org/10.3847/2041-8213/aec554)). We took the positions of 20250227A and 20250316A from the arXiv version, so they should be checked against the journal. I need the PDF for that, as `Simha2026.pdf`.

**Codes that are not papers** have no row, but a comment in the file lists them: `FRB_IMG`, `FRB_PATH`, `Michilli_priv`, `NED`, `TNS` and `burst:<FRB>`.

**Left as they are**
- **Three tables on disk that are not in `all_refs.csv`,** so the build does not use them: `rajwade2021_photom.ascii`, `bhandari2022_photom_180301.ascii` and `sharma2024_orig.csv` (the raw source of the two Sharma2024 tables).
- **Two folder names in the `References` column of `public_hosts.csv`:** `simha2021a` (20180924B) and `mannings2022` (20201124A). They only say where the files are in `$FRB_GDB`; no value cites them.

#### Questions

- **QP55. Papers of the sheet that the Repo does not use.** The `References` tab of the sheet has 31 more papers and ATels, for example Xu2022, Piro2021, Koss2022, and the ATels of the FRBs that we do not have yet. No value in the Repo cites them. Shall I add them too? I recommend no: the file then lists exactly what the Repo uses, and the new test keeps it so when we add an FRB.
>A. No, do not add them.
- **QP56. Six codes that do not match their paper.** You prefer the year of publication, and two names are misspelled. Shall I rename them? I recommend yes. It changes seven JSONs (five FRBs, two hosts), only in the reference keys, so it needs a small build on staging and a promote step.

| Now | Would be | Paper | JSONs |
|---|---|---|---|
| `Niu2021` | `Niu2022` | The same paper as `Niu2022`, which the host already cites | FRB 20190520B |
| `Kumar2021` | `Kumar2022` | MNRAS 512, 3400 (2022) | FRB 20201124A |
| `Ravi2023` | `Ravi2025` | AJ 169, 330 (2025) | FRB 20220319D |
| `Li2025` | `Li2026` | Science 391, 280 (2026) | Host 20220529A |
| `MacQuart2020` | `Macquart2020` | Spelling | FRBs 20190611B, 20190711A |
| `Springbob2005` | `Springob2005` | Spelling; the sheet has it too | Host 20250316A |

>A. Yes, make all of these changes.

#### Answers to prompt 2b (2027-01-02, Claude Opus 5.6)

**QP55:** the 31 papers are not added.

**QP56: the six codes are renamed in the tables** (`FRBs_base.csv`, `public_hosts.csv` and `all_refs.csv`). The JSONs still have the old codes, and need the small build below. `all_refs.csv` now has 110 codes, because `Niu2021` is gone.

**One correction of my table in QP56: eight JSONs change, not seven.** The FRB 20220529A cites `Li2025` too, as well as its host.

**What keeps its old name**
- **The folder names `Niu2021` and `li2025`** in the `References` column of `public_hosts.csv`, because they point to folders in `$FRB_GDB`.
- **The file name `li2025_derived.csv`.**
- **The sheet:** it still has `Li2025`, `Ravi2023a` and `Springbob2005`. The crosswalk in `link_sheet_and_repo.md` has these pairs.

**The test `test_references_have_doi` fails until the JSONs are promoted,** because they still have the old codes. In a copy of the Repo with the eight new JSONs it passes.

**The build.** On `profx`, in one terminal. Commit and push the edits on the laptop first.

```bash
# (a) Setup. git status must show nothing
cd /mnt/tank/Astronomy/FRBs/FRB
conda activate astro
git pull
git status --short
echo $FRB_GDB

# (b) Build into two staging folders (which must not exist yet)
export STAGE_F=/mnt/tank/Astronomy/FRBs/staging/codes_frb
export STAGE_H=/mnt/tank/Astronomy/FRBs/staging/codes_host
export FRBS=20190520B,20190611B,20190711A,20201124A,20220319D,20220529A
export HOSTS=20220529A,20250316A
ls $STAGE_F $STAGE_H
frb_build FRBs --frb $FRBS --out_path $STAGE_F
frb_build Hosts --frb $HOSTS --options keep_photom --out_path $STAGE_H

# (c) Audit. Copies nothing. Do not use --no-gdb
python website/build_audit.py $STAGE_F --kind frb --names $FRBS
python website/build_audit.py $STAGE_H --kind host --names $HOSTS
```

Expected:
- (a) Nothing from `git status`; then the path of the data folder.
- (b) `ls` says that the folders do not exist; then `All done!` twice.
- (c) `6 JSONs: 6 passed` with 9 expected changes, and `2 JSONs: 2 passed` with 4. All are reference keys; 0 unexpected and missing. **If a JSON does not pass, do not promote.** Commit and push the reports only, and tell Claude.

```bash
# (d) Promote, and look
python website/build_audit.py $STAGE_F --kind frb --names $FRBS --promote
python website/build_audit.py $STAGE_H --kind host --names $HOSTS --promote
git status --short
pytest frb/tests/test_build.py -k references_have_doi

# (e) Commit and push
git add frb/data/FRBs frb/data/Galaxies website/build_reports/codes_frb.md website/build_reports/codes_host.md
git commit -m "Six reference codes renamed"
git push
```

Expected (d): `Promoted: 6` and `Promoted: 2`; then only these eight JSONs and the two reports; then `1 passed`. To undo (d) before the commit: `git restore frb/data/FRBs frb/data/Galaxies`.

Do not run the audit again after the commit. Then, on the laptop: `git pull`, and `python website/reconcile_website.py`.

**Still waiting for the PDF `Simha2026.pdf`** (see the answers to prompt 2). It is not in the papers folder yet.

## Logs

### Wrap-up, prompt 2b (2027-01-02, Claude Opus 5.6)

- **Read** the answers to QP55 (no) and QP56 (yes).
- **Renamed** six codes in `FRBs_base.csv`, `public_hosts.csv` and `all_refs.csv`: Niu2022, Kumar2022, Ravi2025, Li2026, Macquart2020, Springob2005. No value changed.
- **Updated** the crosswalk in `reconcile_lib/common.py` and `link_sheet_and_repo.md`, the notes on Niu2021, and a comment in `frb/galaxies/defs.py` that had old codes. `selfcheck.py` no longer takes `Macquart2020` for an old code.
- **Ran** `build_expected.py`: 13 changes in eight JSONs (six FRBs, two hosts), all in reference keys.
- **Built** these eight on trial, outside the Repo: all pass the audit. In a trial build of all 148 hosts, only the two hosts differ from the build before the renames.
- **Tested** a copy of the Repo with the eight new JSONs: `test_build` (without `test_host_build`), `test_frb` and `test_frbhosts` pass. In the Repo itself, `test_references_have_doi` fails until the promote step.
- **Ran** `reconcile_website.py`: 263 differences, as before.
- **Wrote** the build commands. No JSON in the Repo changed, and no question is open.

### Wrap-up, prompt 2 (2027-01-01, Claude Opus 5.6)

- **Collected** every reference code in `FRBs_base.csv`, `FRB_pulses.csv`, `public_hosts.csv`, the literature tables and the JSONs: 111 papers, of which 59 had no row in `all_refs.csv`.
- **Added** the 59 rows, with `no_table` as the table, and checked all DOIs of the file in CrossRef and arXiv.
- **Changed** `build_expected.py`, `reconcile_lib/papers.py` and `prompts/check_repo_csvs.py` to skip the `no_table` rows. `build_hosts.py` needs no change.
- **Added** the test `test_references_have_doi`, and a section on references in `docs/adding_host.rst`.
- **Updated** `link_sheet_and_repo.md` (the file, the codes that are not papers, 85 tables instead of 78), and the note on Niu2021 and Niu2022 in `reconcile_summary.md` and `reconcile_website.py`.
- **Tested:** `test_build` passes without `test_host_build`, and so do `test_frb`, `test_frbobs`, `test_photom`, `test_galaxies`, `test_galfit`, `test_offset` and `test_frbhosts`. In the other files that I ran, `test_associate` fails as before (it needs a FITS file that is not on the laptop), and `test_frb_pzdm_mag` fails because I had blocked the network.
- **Ran** `reconcile_website.py`: the same 263 differences. Only the DOIs and the "reference in the Repo" flag of Chen2025 and Alam2015 changed.
- **Changed no data and no JSON.** Two questions (QP55, QP56) are open.

### Wrap-up, prompt 1 (2027-01-01, Claude Fable 5.2)

- **Read** the three prompt docs, the report, the two decisions files and `questions_to_ask.md`.
- **Rewrote** `website/link_sheet_and_repo.md` for the state of today.
- **Wrote** `website/reconcile_summary.md`: the changes in the Repo, what is open, and the sheet cells that look wrong.
- **Checked** the counts against the tables and JSONs of today and of commit `e95f4379` (2026-12-28), and the sheet entries against the December export.
- **Ran** `reconcile_website.py`, after changing two of its notes and one line that printed an empty list.
- **Changed no data, no JSON and no build code.** No question is open.

### Even more Priority 2, prompt 8c (2026-12-30, Claude Fable 5.2)

- **Wrote** `website/prompts_build+ingest.md`: prompt 9 and the four `Missing data` prompts, as 30 smaller prompts in seven parts, with staging, an expected-changes file, an audit and a promote step for every build.
- **Replaced** prompt 9 and the `Missing data` prompts in this doc by a note that points to the new doc. The Wrap-up prompt stays here.
- **Changed no data, no code and no JSON.** Two questions (QP53, QP54) are in `Q&A/More Priority 2`.
- **Later the same day:** read the answers to QP53 (yes) and QP54 (no survey query), and recorded them in the new doc: the order of the work, the risk table, and prompts 1.1 and 5.1.

### Even more Priority 2, prompt 8b (2026-12-30, Claude Opus 5.6)

- **Read** the answers to QP49 to QP52, and recorded `approve` and `JXP` for the 14 rows in `website/reconcile_decisions.csv`.
- **Added** `eftekhari2023_nebular.csv` (20180301A) and its entry in `all_refs.csv`.
- **Changed** `sharma2024_derived.csv` (`Mstar` for 30 hosts, published values for 20221027A and 20221029A) and two rows of `public_hosts.csv` (20180301A, 20191228A).
- **Changed** `reconcile_lib/cmp_derived.py` and `reconcile_website.py`, which now take the DSA stellar masses from `sharma2024_derived.csv`, and a comment in `frb/galaxies/defs.py`.
- **Added** the test `test_literature_lines`. The offline tests pass (`test_frb`, `test_offset`, `test_galaxies`, `test_frbhosts`, `test_build` without `test_host_build`). Trial builds of 31 hosts outside the Repo have the new values.
- **Ran** `reconcile_website.py`: 228 differences, as before, because it compares the host JSONs, which are not rebuilt yet.

### Even more Priority 2, prompt 8 (2026-12-30, Claude Opus 5.6)

- **Queried** IRSA for the E(B-V) of 20220912A, 20221027A and 20240310A: the Repo values are confirmed.
- **Read** Bhandari2022, Eftekhari2023, Fong2021, Piro2021, Gordon2023 and the supplement of Sharma2024.
- **Compared** all 30 hosts of `sharma2024_orig.csv` with Supplementary Table 6 of Sharma2024: two have values from an older version of the fits.
- **Recorded** 14 verdicts in `website/reconcile_decisions.csv`: 8 `keep repo`, 5 `keep sheet`, 1 `neither`. `decision` and `decided_by` are empty.
- **Ran** `reconcile_website.py`: 228 differences, as before. Every Priority 1 and 2 row now has a verdict.
- **Changed no Repo data and no code.** Four questions (QP49 to QP52) are open.

### Even more Priority 2, prompt 7c (2026-12-30, Claude Opus 5.6)

- **Read** the answers to QP47 and QP48.
- **Changed** `FRBs_base.csv`: DM or its error for eight FRBs, `DM_ref` of 20210912A, and the code `PastorMarazuela2025b` to `Tian2025b` for 20240619D.
- **Added** eight rows, signed `JXP`, to `website/reconcile_decisions.csv` (QP47), and the old code to `reconcile_lib/common.py`.
- **Ran** `reconcile_website.py`: 228 differences (226 before), the two new ones decided. The offline tests pass (as in prompt 7b, without `test_host_build`), and trial builds of the nine changed FRB JSONs, written outside the Repo, have the new values.

### Even more Priority 2, prompt 7b (2026-12-29, Claude Opus 5.6)

- **Read** the answers to QP43 to QP46.
- **Recorded** `approve` and `JXP` for the 16 rows of prompt 7 in `website/reconcile_decisions.csv`, and added a signed row for the DM of 20190711A (QP45).
- **Changed** `FRBs_base.csv`: DM or its error for seven FRBs, RM for three, the new columns `DM_ref` (236 FRBs) and `RM_ref` (67 FRBs), and `refs` of 13 FRBs.
- **Searched** the papers for the source of the DMs and RMs. Four DMs have only `TNS` as a source, and eight do not match their paper exactly (QP47).
- **Changed** `reconcile_website.py` and `reconcile_lib/cmp_frb.py`: the Repo reference of DM and RM is the new column, positions are compared with `Coord_ref`, and the report lists the FRB JSONs with an older DM or RM.
- **Ran** `reconcile_website.py`: 226 differences (232 before). The offline tests pass (`test_frb`, `test_offset`, `test_galaxies`, `test_frbhosts`, `test_build` without `test_host_build`), and trial builds of the nine changed FRB JSONs, written outside the Repo, have the new values.
- **Extended** prompt 9 with `DM_ref` and `RM_ref` (ii-e). Two questions, QP47 and QP48, are open.

### Even more Priority 2, prompt 7 (2026-12-29, Claude Opus 5.6)

- **Read** the papers of both sides for the 16 rows: those in the folder, fifteen more on arXiv or in the journal, and the DSA-110 archive.
- **Recorded** the verdicts in `website/reconcile_decisions.csv`: 8 `keep repo`, 7 `keep sheet`, 1 `neither`. `decision` and `decided_by` are empty.
- **Compared** the DMs of all DSA FRBs with Connor2025 and Verdi2026, and those of the ASKAP FRBs with Scott2025. One more DM looks wrong on both sides: 20190711A (QP45).
- **Ran** `reconcile_website.py`: 232 differences, as before.
- **Changed no Repo data and no code.** Four questions (QP43 to QP46) are in the new section `Q&A/More Priority 2`.

### Priority 2, prompt 6b (2026-12-29, Claude Opus 5.6)

- **Read** the answers to QP39 to QP42.
- **Recorded** `approve` and `JXP` for the 15 rows of prompt 6 in `website/reconcile_decisions.csv`, and added 11 signed rows for QP40 and QP41.
- **Changed** `FRBs_base.csv`: positions of 20230124A, 20221027A and 20230501A, and ellipses of 12 FRBs. `Coord_ref` and `refs` are unchanged.
- **Changed** `reconcile_lib/cmp_frb.py`, so that it explains the ellipses of the five rounded Dong2026 FRBs, and ran the script: 232 differences (241 before).
- **Tests:** the offline tests of `test_frb.py`, `test_offset.py`, `test_galaxies.py`, `test_frbhosts.py` and `test_build.py` pass; `test_host_build` was not run. `prompts/check_repo_csvs.py` now also lists 20221027A, 20230124A and 20230501A, whose FRB JSONs have the old position.
- **Changed no JSON and no code of the package.** No new questions.

### Priority 2, prompt 6 (2026-12-29, Claude Opus 5.6)

- **Read** the answer to QP38: `Simha2026` stays for 20250316A.
- **Read** Bhardwaj2024, CHIME2025, Connor2025, Dong2026, McKinven2025, Rajwade2022 and Sharma2024 in the folder; eight more papers on arXiv; the supplement of Sharma2024; and the DSA-110 archive.
- **Recorded** the verdicts of the 15 rows in `website/reconcile_decisions.csv`: 11 `keep repo`, 4 `keep sheet`. `decision` and `decided_by` are empty.
- **Compared** the Sharma2024 and Law2024 rows of `FRBs_base.csv` with the supplement of Sharma2024. This also checks the 19 `Coord_ref` = `Sharma2024` that were open after prompt 5b: 16 positions agree, three differ by 0.15 to 0.89".
- **Searched** for better positions of the five rounded Dong2026 FRBs, and found none.
- **Ran** `reconcile_website.py`: 241 differences, as before.
- **Changed no Repo data.** Four questions (QP39 to QP42) are in `Q&A/Priority 2`.

### Priority 2, prompt 5b (2026-12-29, Claude Opus 5.6)

- **Read** the answers to QP35 to QP37.
- **Recorded** `approve` and `JXP` for the 15 rows of prompt 5 in `website/reconcile_decisions.csv`.
- **Changed** `FRBs_base.csv`: positions of 20220501C and 20240201A, ellipses of these two, 20210807D and 20190611B, the new column `Coord_ref` (236 FRBs), and `refs` of seven FRBs.
- **Checked** 184 of the 236 references against the text of the paper. The other 52 rest on `refs`, the sheet or the notes in the Repo.
- **Changed** `reconcile_lib/cmp_frb.py` and `reconcile_website.py` (they show `Coord_ref`, the cause for 20210807D, and which FRB JSONs are old), and ran the script: 241 differences (246 before).
- **Extended** prompt 9 with the build code for `Coord_ref` (ii-d), and the rebuild of all FRB JSONs.
- **Tests:** the offline tests of `test_frb.py`, `test_frbhosts.py`, `test_galaxies.py`, `test_offset.py` and `test_build.py` pass; `test_host_build` was not run. `prompts/check_repo_csvs.py` now also lists 20220501C and 20240201A, whose FRB JSONs have the old position.
- **Changed no JSON and no code of the package.** One question (QP38) is in `Q&A/Priority 2`.

### Priority 2, prompt 5 (2026-12-29, Claude Opus 5.6)

- **Read** Shannon2025, Day2021, Scott2025, Glowacki2024 and Heintz2020 in the folder, and the arXiv versions of Bhandari2020b, Bhandari2023, Day2020, Marnoch2023, Woodland2023 and Deller2026.
- **Recorded** the verdicts of the 15 rows in `website/reconcile_decisions.csv`: 12 `keep repo`, 2 `keep sheet`, 1 `neither`. `decision` and `decided_by` are empty.
- **Compared** all ASKAP rows of `FRBs_base.csv` with Table A2 of Shannon2025, and the three versions of that table for the rows in doubt.
- **Traced** the values of 20220501C and 20240201A to commit `d5fbc4b8` (2026-02-11).
- **Ran** `reconcile_website.py`: 246 differences, as before.
- **Changed no Repo data.** Three questions (QP35 to QP37) are in `Q&A/Priority 2`.

### Priority 2, prompt 4c (2026-12-29, Claude Opus 5.6)

- **Read** the answers to QP31 to QP34.
- **Changed** `public_hosts.csv`: the new column `Coord_ref` (148 hosts), seven `Coord` (Mannings2021) and four `Comments`.
- **Changed** the position of 20171020A in `mahony2018_derived.csv` and of 20231229A in `leung2025b_cigale_derived.csv`. No host loses a match in any literature table.
- **Extended** prompt 9 with the build code for `Coord_ref` (ii-c), and removed the two tables from (i).
- **Changed** `reconcile_lib/cmp_host.py` (the reference of the host position), and ran `reconcile_website.py`: 246 differences (247 before).
- **Tests:** the offline tests of `test_build.py`, `test_frb.py`, `test_frbhosts.py` and `test_galaxies.py` pass; `test_host_build` was not run. `prompts/check_repo_csvs.py` no longer lists the two literature tables. It still lists the seven hosts whose JSON has the old position.
- **Changed no JSON and no code of the package.** No new questions.

### Priority 2, prompt 4b (2026-12-29, Claude Opus 5.6)

- **Read** the answers to QP27 to QP30, and the published McKinven2025. It has no host position.
- **Measured** the centre of the host of 20221022A again, on Pan-STARRS FITS images. It replaces the provisional value of prompt 4, which was 3″ off, and agrees with Fig. 1e of the paper within 0.3″.
- **Recorded** `approve` and `JXP` for the 12 host position rows in `website/reconcile_decisions.csv`. The verdict of 20221022A is now `neither`.
- **Changed** `public_hosts.csv`: seven `Coord`, and the `Comments` of 20221022A.
- **Wrote** the discussion of `Coord_ref` in `Q&A/Priority 2`, after comparing the 148 positions with the sheet, the PDFs and the literature tables. Nothing of it is applied.
- **Found** that the build replaces the position of eight hosts by the one of Mannings2021.
- **Extended** prompt 9 (i) with the two literature tables that must get the new positions, and updated the list of PDFs in the Context.
- **Changed** two notes in `reconcile_lib/cmp_host.py`, and ran `reconcile_website.py`: 247 differences (252 before). All 66 rows with a verdict have a decision.
- **Tests:** the offline tests of `test_build.py`, `test_frb.py` and `test_frbhosts.py` pass; `test_host_build` was not run. `prompts/check_repo_csvs.py` now lists the seven hosts whose JSON has the old position, and the two literature tables; prompt 9 fixes both.
- **Changed no JSON, no literature table and no code of the package.** Four questions (QP31 to QP34) are in `Q&A/Priority 2`.

### Priority 2, prompt 4 (2026-12-29, Claude Opus 5.6)

- **Read** the host positions in Bhandari2022, CHIME2025, Dial2026, Glowacki2024, Gordon2023, Gordon2025, Muller2026, Ryder2023 and Shannon2025, in the arXiv versions of nine more papers, and in ATel 17257.
- **Checked** the positions against NED, Gaia DR3 and survey images. VizieR, SIMBAD, IRSA and Data Lab did not respond.
- **Recorded** the 12 verdicts in `website/reconcile_decisions.csv`: 5 `keep repo`, 5 `keep sheet`, 1 `neither`, 1 `still open`. `decision` and `decided_by` are empty.
- **Found** that the Repo position of 20221022A is a Milky Way star, and that the one of 20231229A (from CHIME2025) is in the outer disk of the galaxy, which also affects its photometry.
- **Ran** `reconcile_website.py`: 252 differences, as before, and 443 one-sided values. The new one is Hβ of 20200906A, which the rebuilt JSON leaves out on purpose (QP3); it should not be ingested.
- **Changed no Repo data, no JSON and no code.** Four questions (QP27 to QP30) are in `Q&A/Priority 2`.

### Priority 2, answers to QP25 and QP26 (2026-12-29, Claude Opus 5.6)

- **Changed** the redshift of 20240119A from 0.376 to 0.370 in `public_hosts.csv` and `FRBs_base.csv` (QP25). `z_type` (`phot`) and `z_ref` (`Connor2025`) were already there.
- **Added** a signed row for it to `website/reconcile_decisions.csv`, which now has 126 rows.
- **QP26:** nothing to change; `z_err` is blank for 20240119A and 20240229A.
- **Ran** `reconcile_website.py`: 252 differences (251 before). The new one is this redshift, because the sheet has 0.376.
- **Changed no JSON.** The FRB and host JSONs of 20240119A have the old z until they are rebuilt.

### Priority 2, prompt 3c (2026-12-29, Claude Opus 5.6)

- **Read** the answers to QP21 to QP24, and the host tables of Connor2025, Pastor-Marazuela2026 and Bhardwaj2024.
- **Changed** `public_hosts.csv`: new columns `z_err`, `z_type` and `z_ref`. No redshift changed.
- **Found** that 20240119A and 20240229A have photometric redshifts.
- **Checked** 17 more `P_Ox` values (Connor2025, Pastor-Marazuela2026); all agree. Confirmed four redshifts in the SDSS database.
- **Extended** prompt 9 with the build code for the redshifts, and updated the list of PDFs in the Context.
- **Changed** `reconcile_lib/cmp_host.py` (the reference of z), and ran `reconcile_website.py`: 251 differences, as before.
- **Tests:** the offline tests of `test_build.py`, `test_frb.py` and `test_frbhosts.py` pass. `prompts/check_repo_csvs.py` has no new message.
- **Changed no JSON and no code of the package.** Two questions (QP25, QP26) are in `Q&A/Priority 2`.

### Priority 2, prompt 3b (2026-12-28, Claude Opus 5.6)

- **Read** the answers to QP18 to QP20.
- **Recorded** `approve` and `JXP` for the eight redshift rows in `website/reconcile_decisions.csv`. The row of 20250316A now has 0.00635 (Springbob2005).
- **Changed** `public_hosts.csv` (three `z`, two `Comments`, one reference) and `FRBs_base.csv` (three `z`).
- **Wrote** the discussion of `z_ref` in `Q&A/Priority 2`, after comparing the 140 redshifts of the Repo with the sheet and with the PDFs. Nothing of it is applied.
- **Found** that the build labels every redshift as spectroscopic, which is wrong for 20190614D.
- **Ran** `reconcile_website.py`: 251 differences (254 before).
- **Tests:** the offline tests of `test_build.py`, `test_frb.py` and `test_frbhosts.py` pass. `prompts/check_repo_csvs.py` has three new messages: the FRB JSONs of the three FRBs have the old z until they are rebuilt.
- **Changed no JSON and no code of the package.** Four questions (QP21 to QP24) are in `Q&A/Priority 2`.

### Priority 2, prompt 3 (2026-12-28, Claude Opus 5.6)

- **Read** the redshifts in Bannister2019, Bhandari2020a, Heintz2020, Ibik2024, Koss2022, Ryder2023 and Dong2026 (from arXiv), and in the PDFs that were already there.
- **Queried** NED (M81, NGC 4141) and SDSS DR16 (the hosts of 20191106C and 20250316A) as an independent check.
- **Recorded** the eight verdicts in `website/reconcile_decisions.csv`: 5 `keep repo`, 2 `keep sheet`, 1 `neither`. `decision` and `decided_by` are empty.
- **Found** that Dong2026 has 0.0065 for 20250316A and not the Repo's 0.0069, and that the sheet lost the minus sign of M81.
- **Traced** the changes of 2026-12-23 to Muller2026.
- **Ran** `reconcile_website.py`: 254 differences, as before.
- **Changed no Repo data and no code of the package.** Three questions (QP18 to QP20) are in `Q&A/Priority 2`.

### Priority 2, prompt 2d (2026-12-28, Claude Opus 5.6)

- **Read** the answer to QP17.
- **Filled** the last nine `P_Ox_ref` in `public_hosts.csv`: `FRB_PATH` (8) and `Michilli_priv` (1). No value of `P_Ox` changed.
- **Listed** the nine PDFs needed for prompt 3, and searched the PDFs that are there for the eight redshifts. No verdict recorded yet.
- **Updated** the list of PDFs in the Context.
- **Ran** `reconcile_website.py`: 254 differences and 442 one-sided values, as before. The offline tests of `test_build.py` pass.
- **Changed no JSON and no code of the package.**

### Priority 2, prompt 2c (2026-12-28, Claude Opus 5.6)

- **Read** the answers to QP13 to QP16.
- **Changed** `frb/data/Galaxies/public_hosts.csv`: 37 values of `P_Ox`, and the new column `P_Ox_ref` (129 of 138 filled). The Marnoch2026 values were read from the PDF by script.
- **Recorded** `approve` and `JXP` for the four rows of QP13, and added 23 rows for QP14, in `website/reconcile_decisions.csv`.
- **Rewrote** prompt 9, with the JSON key `P_Ox_ref` and the rebuild of all hosts.
- **Changed** `reconcile_lib/cmp_host.py` (the reference of P_host) and one host name in `test_build.py`.
- **Ran** `reconcile_website.py`: 254 differences (266 before) and 442 one-sided values (445 before). All 45 rows with a verdict have a decision.
- **Tests:** the offline tests of `test_build.py`, and `test_frb.py`, `test_frbhosts.py` and `test_galaxies.py`, pass. `test_host_build` was not run; it needs `$FRB_GDB`. The only new message of `prompts/check_repo_csvs.py` is the P(O|x) of 20250613A, which prompt 9 fixes.
- **Changed no JSON.** One question (QP17) is in `Q&A/Priority 2`.

### Priority 1, prompt 7 (2026-12-28, Claude Opus 5.6)

- **Read** the rebuild report, the file search in `build_hosts.py`, and the history of the 20200906A row in `public_hosts.csv`.
- **Found** the likely cause: the pPXF file was not found, because its reference was renamed in `public_hosts.csv` and the folder on `profx` probably was not. Reproduced the error on the laptop with a made-up pPXF file; not confirmed on `profx`.
- **Changed** `build_hosts.py`: a line of `Bad_EM_lines` that was not read now gives an error that names the folders searched. Added `test_bad_em_lines` to `test_build.py`.
- **Tests:** the three offline tests of `test_build.py`, `test_frb.py`, `test_frbhosts.py` and `test_galaxies.py` pass. The `keep_photom` check on all 148 hosts gives the same result as in prompt 5. `test_host_build` was not run; it needs `$FRB_GDB`.
- **Wrote** the commands for `profx` in `Q&A/Priority 1`.
- **Left for later:** the notes on the SFR of 20121102A and 20200906A in `reconcile_website.py`. I will update both when 20200906A is rebuilt.
- **Changed no Repo data and no committed JSON.**

### Priority 2, prompt 2b (2026-12-28, Claude Opus 5.6)

- **Read** the answers to QP10 and QP11, and the PATH parts of Muller2026, Dial2026, CHIME2025 and Rajwade2022.
- **Recorded** `approve` and `JXP` for the 11 rows with a Marnoch2026 value in `website/reconcile_decisions.csv`. The other four P_host rows have a verdict and no decision (QP13).
- **Compared** `P_Ox` of all Repo hosts with the sheet, and with the papers that I have. More values to reconcile are listed in `Q&A/Priority 2`.
- **Found** that the sheet gives 20231230A the line fluxes of 20231230D.
- **Proposed** how to track the reference of `P(O|x)` in the JSONs (QP16).
- **Ran** `reconcile_website.py`: 266 differences as before; 22 rows with a verdict, 18 with a decision.
- **Changed no code of the package and no Repo data.** Four questions (QP13 to QP16) are in `Q&A/Priority 2`.

### Priority 2, prompt 2 (2026-12-28, Claude Opus 5.6)

- **Traced** the `P_Ox` of the 15 hosts through the git history of `public_hosts.csv` and of the PATH tables, and compared them with Shannon2025 (Tables C1, C2), Bhandari2022 (Table A2) and Marnoch2026 (Table 1).
- **Recomputed** P_host for other values of P(U) from the Repo's candidate tables, and ran PATH for 20201123A.
- **Recorded** the verdicts in `website/reconcile_decisions.csv`: 11 `neither` (use `PATH/adopted.csv`), 1 `keep repo` (20231230A), 3 `still open` (20201123A, 20240117B, 20250613A). `decision` and `decided_by` are empty.
- **Ran** `reconcile_website.py`; counts unchanged.
- **PDFs needed:** Rajwade2022, Muller2026, Dial2026, CHIME2025.
- **Changed no code of the package and no Repo data.** Three questions (QP10 to QP12) are in `Q&A/Priority 2`.

### Priority 2, prompt 1 (2026-12-28, Claude Opus 5.6)

- **Read** Sect. 2 and Table 1 of Marnoch2026, the PATH part of Shannon2025, and the PATH tables of the Repo.
- **Downloaded** the public code and data of the paper (GitHub, and the Google Drive file that its script `00-retrieve.py` names) to a temporary folder, to find the PATH settings that the paper does not give.
- **Ran** PATH with those settings on five hosts whose images are public: four agree with the paper within 0.001, 20210807D does not (0.927 against 0.972).
- **Recorded** the 11 rows in `website/reconcile_decisions.csv`: `keep repo` for 20231230A (sheet error), `still open` for the other ten, which prompt 2 settles. `decision` and `decided_by` are empty.
- **Ran** `reconcile_website.py`, so the verdicts are in `reconcile_differences.csv` and in the report.
- **Changed no code of the package and no Repo data.** One question (QP9) is in `Q&A/Priority 2`.

### Priority 1, prompt 5 (2026-12-28, Claude Opus 5.6)

- **Read** the answers to QP5 to QP8.
- **Added** the option `keep_photom` to `build_hosts.py`, the flag `--keep-photom` to `prompts/rebuild_pr_hosts.py`, and two tests. The build no longer writes a `NaN` for a missing `P_Ox`.
- **Checked** the code on all 148 hosts in a temporary folder: no survey magnitude changes.
- **Wrote** the commands for `profx`, with the expected results, in prompt 6.
- **Not tested:** the full build of 20121102A and 20200906A, and `test_host_build`; they need `$FRB_GDB`.
- **Changed no Repo data and no committed JSON.**

### Priority 1, prompt 4 (2026-12-28, Claude Opus 5.6)

- **Read** the photometry part of `build_hosts.py`, `parse_photom`, the extinction code, and QL20 in `prompts_compare.md`.
- **Prototyped** (outside the Repo) keeping the survey photometry of the JSONs and rebuilding the literature values, for all 148 hosts: no survey value changes, and five hosts get small shifts in literature SDSS magnitudes.
- **Wrote** the discussion and four questions (QP5 to QP8) in `Q&A/Priority 1`.
- **Changed no code of the package and no Repo data.**

### Priority 1, prompt 3 (2026-12-28, Claude Opus 5.6)

- **Applied** the seven approved changes: five rows of `public_hosts.csv`, four rows of `FRBs_base.csv`, and the nebular A_V block of `build_hosts.py`. Added a second `CRAFT` to `Projects` of 20230718A, which the build needs.
- **Tested** the new block on the committed line fluxes, and the four FRB JSONs in a temporary folder.
- **Ran** `prompts/check_repo_csvs.py`: the only new messages are the three FRB JSONs with the old z, which the rebuild fixes.
- **Tests:** `test_frb.py`, `test_frbhosts.py` and `test_galaxies.py` pass. `test_build.py` (a full host build that queries the surveys) did not finish in 100 s, nor in a second run with a limit of 9 minutes, so it gave no result. It cannot pass on the laptop, because `$FRB_GDB` points to a folder that is not there; run it on `profx`.
- **Ran** `reconcile_website.py`: 266 differences, 2 of them Priority 1 (the nebular SFRs, until the hosts are rebuilt).
- **To rebuild on `profx`:** 4 FRB JSONs and 6 host JSONs. The commands are in `Q&A/Priority 1`.
- **Changed no JSON.**

### Priority 1, prompt 2b (2026-12-28, Claude Opus 5.6)

- **Read** the answers to QP2 to QP4.
- **Recorded** `approve` and `JXP` for the two nebular SFR rows in `website/reconcile_decisions.csv`, and put the answers into their `proposed_change` and `note`.
- **Ran** `reconcile_website.py`: all seven Priority 1 rows have a decision.
- **Changed no code of the package and no Repo data.**

### Priority 1, prompt 2 (2026-12-28, Claude Opus 5.6)

- **Read** the nebular code of `build_hosts.py`, `old_build_hosts.py`, `nebular.py` and `frbgalaxy.py`, and the line and SFR tables of Tendulkar2017 and Bhandari2022.
- **Recomputed** A_V and SFR for the 17 hosts with Hα or Hβ. With `min_AV=0`, only 20121102A (0.130 to 0.147) and 20200906A (0.426 to 1.60) change.
- **Recorded** the verdict `neither` and the proposed change for both rows in `website/reconcile_decisions.csv`. `decision` and `decided_by` are empty.
- **Traced** A_V = 2.42 to Tendulkar2017 (Schlegel et al. 1998), and computed the fluxes for the Repo's E(B-V).
- **Ran** `reconcile_website.py`; the report now shows a verdict for all seven Priority 1 rows.
- **Changed no code of the package and no Repo data.** Three questions (QP2 to QP4) are in `Q&A/Priority 1`.

### Priority 1, prompt 1b (2026-12-28, Claude Opus 5.6)

- **Read** the answer to QP1 (yes).
- **Recorded** `approve` and `JXP` for the five rows of prompt 1 in `website/reconcile_decisions.csv`, and added the new reference to the proposed change of `20230718A:P_host`.
- **Ran** `reconcile_website.py`, so the decisions are in `reconcile_differences.csv` and in the report.
- **Changed no Repo data.**

### Priority 1, prompt 1 (2026-12-28, Claude Opus 5.6)

- **Read** the relevant tables and sections of Gordon2025, Glowacki2024 and Sherman2024, and searched Shannon2025 for 20230718A.
- **Recorded** the paper value, its location, the verdict and the proposed change for the five rows in `website/reconcile_decisions.csv`. All five are `keep sheet`.
- **Ran** `reconcile_website.py`, so the verdicts are in `reconcile_differences.csv` and in the report. Counts unchanged.
- **Not read:** Law2024 and Ravi2023a (no PDFs); not needed, because Sherman2024 gives the RM.
- **Changed no Repo data.** One question (QP1) is in `Q&A/Priority 1`.

### Setup, prompt 2 (2026-12-28, Claude Fable 5.2)

- **Read** the answers to QS1 to QS5. No further questions.
- **Capitalised** the two lower-case PDF names (QS3): one line in `reconcile_lib/papers.py`, and three `pdfs` cells of `reconcile_decisions.csv` by hand.
- **Ran** the script: counts unchanged; 10 of 81 PDFs are there.
- **Updated** the Context: the list of PDFs, and the file name for QL20.
- **Changed no Repo data.**

### Setup, prompt 1 (2026-12-28, Claude Fable 5.2)

- **Read** this doc and `reconcile_report.md`.
- **Created** `website/reconcile_decisions.csv`: 102 rows (7 Priority 1, 95 Priority 2), 18 columns, hand columns empty.
- **Changed** `reconcile_website.py`: it reads the decisions file, copies `verdict`, `decision`, `decided_by` and `note` into `reconcile_differences.csv`, adds the report section "Checks and decisions" with the PDFs per prompt, and has the option `--new-decisions`. Tested that it never rewrites the file.
- **Corrected** `prompts/` to `website/` in the script, `reconcile_lib/common.py`, `reconcile_lib/README.md` and the report text.
- **Ran** the script: the counts are unchanged (271 differences, 445 one-sided values, 80 papers).
- **Updated** the Context of this doc: the products table and the warning.
- **Listed** the PDFs per prompt in `Q&A/Setup`: 73 of 81 are missing. Priority 1 (both prompts), Priority 2 prompt 1 and Missing data prompt 1 can run with the PDFs that are there.
- **Changed no Repo data.** Five questions are in `Q&A/Setup`.

### Creation of this doc (2026-12-28, Claude Fable 5.2)

Written for prompt 4 under `Prompts/Comparison` of `prompts/reconcile_for_website.md`, from the products of the comparison and the answers to QC15 to QC19.
