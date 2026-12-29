# reconcile_lib

Modules used by `website/reconcile_website.py` (sheet-vs-repo comparison for the website).
They only read the sheet export and the repo.

- `common.py`: loaders, sentinels, tolerances, reference-code crosswalk.
- `cmp_host.py`, `cmp_frb.py`, `cmp_derived.py` (+ `derived_manual.py`): one comparison record per FRB and quantity for the three sheet tabs, with a likely cause for each difference.
- `selfcheck.py`: consistency of the repo with itself.
- `papers.py`: catalogue of the reference codes of both sides.
- `onesided.py`: FRBs that only one side has.

Some causes are diagnoses written by hand for individual FRBs of the 2026-12-28 export
(dictionaries inside the modules). On a new export, new differences get the generic causes.
