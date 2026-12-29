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
| `reconcile_decisions.csv` | 102 rows, one per Priority 1 and Priority 2 difference: the checks against the papers and the decisions. Filled in by hand; the script only reads it (added by Setup, prompt 1) |
| `reconcile_ingest.csv` | 445 values that only one side has, with a `suggested_action` |
| `reconcile_papers.csv` | 80 papers: DOI or link, how many open rows each settles, the PDF name to use, `have_pdf` |
| `reconcile_website.py`, `reconcile_lib/` | The script that writes the four files above, and its modules |
| `link_sheet_and_repo.md`, `link_sheet_and_repo.csv`, `link_sheet_refs.csv` | The mapping. The `.md` still describes the October state |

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
- **There on 2026-12-28:** Bhandari2022, Glowacki2024, Gordon2023, Gordon2025, Marnoch2026, Scott2025, Shannon2025, Sharma2024, Sherman2024, Tendulkar2017.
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

### Priority 2

Work through one quantity at a time. In each prompt: read the PDFs that are available, record the paper value and its location in `website/reconcile_decisions.csv`, give a verdict (`keep repo`, `keep sheet`, `neither`, or `still open` with the PDF that is needed), and change no Repo data.

1. **P_host, part 1 (11 rows).** Read Marnoch2026. Describe how its P_host values were derived (PATH version, priors, P(U), candidate catalogue, FRB localisation used), and compare its values with the sheet for the 11 hosts.
Use Opus. Log your work.

2. **P_host, part 2.** Reconstruct where the Repo's `P_Ox` comes from for the same 11 hosts and for the four other open P_host rows (20190523A, 20201123A, 20240310A, 20250613A): the PATH tables in the Repo, the priors, and the papers in each host's list. Then recommend, host by host, which value the website should show.
Use Opus. Log your work.

3. **Redshifts (8 rows).** Check each against the papers of both sides. Two of them (20220610A, 20231230D) changed in the Repo on 2026-12-23 (commit a7773e2e); find out why.
Use Opus. Log your work.

4. **Host positions (12 rows).** These are the shifts above 0.5″ that are not sheet typos, including 20231229A (12″), 20221022A (6.8″), 20181030A (4.6″) and 20171020A (4.6″). For each, find the position in the papers, and say whether the difference matters for the offset and for P_host.
Use Opus. Log your work.

5. **FRB positions and ellipses, ASKAP (15 rows).** Use Shannon2025, Scott2025, Day2021 and the other papers listed for these rows. For each ellipse say what the paper gives: statistical and systematic parts, confidence level, and the convention for the position angle.
Use Opus. Log your work.

6. **FRB positions and ellipses, other telescopes (15 rows).** CHIME, DSA, EVN, MeerKAT and VLA. Include the two CHIME FRBs whose position angles look exchanged (20231025B, 20231025C) and the Dong2026 FRBs whose Repo positions are rounded to whole seconds.
Use Opus. Log your work.

7. **DM and RM (16 rows).** For each, say which paper gives which value, and whether the two are different measurements (for example a structure-maximising DM, or the RM of a repeater at another epoch). Recommend which one the website should show.
Use Opus. Log your work.

8. **Line fluxes, SFR and E(B-V) (14 rows).** Line fluxes of 20180301A and 20201124A; SFR from the SED of 20221027A and 20221029A (both cite Sharma2024); nebular SFR of 20180301A and 20191228A; and E(B-V) of 20220912A, 20240310A and 20221027A, which needs a new IRSA query at the host position, not a paper.
Use Opus. Log your work.

9. I have filled in my decisions for Priority 2 in `website/reconcile_decisions.csv`. Apply the changes that I approved, run `reconcile_website.py` again, and report what is still open and what I need to rebuild on `profx`.
Use Opus. Log your work.

### Missing data

For the hosts that are already in the Repo.

1. **Stellar masses of the DSA hosts (30 values).** Read Sharma2024. Establish what the paper reports (stellar mass, total formed mass, their errors), how that relates to `Literature/sharma2024_orig.csv` and `sharma2024_derived.csv`, and why five sheet values do not match the table (20220207C, 20220319D, 20221012A, 20221027A, 20221029A). Recommend what to add to the derived table.
Use Fable. Log your work.

2. **Plan for the values to ingest from papers (258).** Group them by paper and quantity, say which PDFs are needed, and propose the literature tables to create or extend in `frb/data/Galaxies/Literature/`, and the changes to `FRBs_base.csv` for the RMs. Flag the cases that need care: the RM sign in Verdi2026, upper and lower limits on the nebular SFR, values without an error, and the possible copy between 20230526A and 20231226A.
Use Fable. Log your work.

3. **Ingest, one paper at a time.** I have approved the plan and downloaded the PDFs. Check the sheet values of [paper] against the PDF and write the table.
Use Fable. Log your work.

4. **Values with no usable source (91).** For the sizes (`Reff`, `Reff_kpc`), the line fluxes with no reference, and the three SFRs marked `?`, say what can be traced to a paper and what should be dropped.
Use Fable. Log your work.

### Wrap-up

1. Update `website/link_sheet_and_repo.md` to the current state, and write a short summary of what changed in the Repo, what remains open, and the list of sheet-side errors for Tarraneh and Matteo.
Use Fable. Log your work.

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

### Priority 2

### Missing data

### Wrap-up

## Logs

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
