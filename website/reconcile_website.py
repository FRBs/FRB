"""Compare the FRB Hosts Google Sheet (CSV export) with the FRB repo.

Writes, in website/ (the folder of this script):
    reconcile_report.md        what was compared and found
    reconcile_differences.csv  one row per difference, with a recommendation
    reconcile_ingest.csv       values that only one side has
    reconcile_papers.csv       the papers needed to settle the open rows

Reads, and never writes, website/reconcile_decisions.csv: the file where the
checks against the papers and the decisions are recorded by hand. Its
verdict, decision, decided_by and note are copied into the CSVs above.
Also reads, and never writes, website/reconcile_ingest_decisions.csv: the same
for the sheet-only values to ingest (made in prompt 7.2 of prompts_ingest.md).

Read-only on the sheet export and on the repo data. Standard library only.

    python3 website/reconcile_website.py
    FRB_SHEET_DIR=/path/to/export python3 website/reconcile_website.py
    python3 website/reconcile_website.py --new-decisions

--new-decisions writes a blank reconcile_decisions.csv (one row per Priority 1
and Priority 2 difference) and nothing else. It refuses if the file exists.

The comparison itself is in website/reconcile_lib/ (see its README).
"""
import csv, datetime, os, re, sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'reconcile_lib'))
import common as C                      # noqa: E402
import cmp_host, cmp_frb, cmp_derived   # noqa: E402
import selfcheck as SC                  # noqa: E402
import papers as PP                     # noqa: E402
import onesided as OS                   # noqa: E402

OUT = HERE
DECISIONS = os.path.join(OUT, 'reconcile_decisions.csv')
INGEST_DECISIONS = os.path.join(OUT, 'reconcile_ingest_decisions.csv')
PDF_DIR = os.path.expanduser('~/Astronomy/FRB/website/papers')

# ------------------------------------------------------------------ decisions
# recommendation: keep repo | keep sheet | fix repo | check paper | no action
# fix_where:      repo (the repo should change) | sheet (the sheet is the side
#                 that is off; information for its maintainers) | open | none
# priority:       1 repo should change, 2 open (needs a paper or a check),
#                 3 repo stands, 4 nothing to do

# Per-row decisions that the generic rules cannot reach. Written for the
# 2026-12-28 export: (recommendation, confidence, fix_where, extra reason).
OVERRIDE = {
    '20230718A:P_host': ('fix repo', 'high', 'repo',
                         'The sheet has 0.940 (Glowacki2024).'),
    '20220319D:RM': ('keep sheet', 'high', 'repo',
                     ''),
    '20220717A:z': ('check paper', 'medium', 'open',
                    'Same paper on both sides; the sheet has one more digit, so the repo may hold a wrong last digit.'),
    '20121102A:SFR_nebular': ('fix repo', 'medium', 'repo',
                              'The repo value uses a negative A_V (-0.16) from the Balmer ratio; build_hosts.py calls calc_nebular_AV without min_AV=0.'),
    '20200906A:SFR_nebular': ('fix repo', 'medium', 'repo',
                              'The repo value uses a negative A_V (-1.80) from the Balmer ratio (uncorrected value 1.60); build_hosts.py calls calc_nebular_AV without min_AV=0.'),
    '20221027A:SFR_SED': ('check paper', 'low', 'open',
                          'Both cite Sharma2024 but the numbers differ by a factor 4.6; check the paper against the repo table.'),
    '20221029A:SFR_SED': ('check paper', 'low', 'open',
                          'Both cite Sharma2024 but the numbers differ by a factor 8.6, and the repo errors (0.0001) look like a collapsed fit. Here "repo wins" may be wrong.'),
    '20180301A:SFR_nebular': ('check paper', 'low', 'open',
                              'The repo value rests on a pPXF Halpha flux 4.9 times the published one; the flux calibration of that spectrum is already in doubt.'),
    '20191228A:SFR_nebular': ('check paper', 'low', 'open',
                              'Same Halpha flux, but the SFRs differ by 17.6; the sheet value needs a large dust correction that the repo does not apply.'),
    '20190417A:FRB_position': ('keep repo', 'medium', 'sheet',
                               'The repo has the EVN (milliarcsecond) position; the sheet still has the CHIME baseband position.'),
    '20190417A:FRB_ellipse': ('keep repo', 'medium', 'sheet',
                              'Follows the position: EVN localisation in the repo, CHIME baseband in the sheet.'),
    '20201124A:FRB_position': ('keep repo', 'medium', 'sheet',
                               'The repo has the EVN (milliarcsecond) position.'),
    '20201124A:FRB_ellipse': ('keep repo', 'medium', 'sheet',
                              'The sheet ellipse (55 x 50 arcsec) is suspect for a VLBI position; it may be mas entered as arcsec.'),
    '20210807D:FRB_position': ('check paper', 'low', 'open',
                               'The only shift larger than twice the ellipse (2.25 x).'),
    '20221116A:FRB_ellipse': ('check paper', 'low', 'open',
                              'The repo has a = b = 1 with PA 90, which looks rounded or a placeholder; here the sheet (b = 0.6) may be right.'),
    '20190208A:FRB_ellipse': ('check paper', 'low', 'open',
                              'The repo ellipse was halved from 0.26 to 0.13 on 2026-12-23; the sheet has 0.265 x 0.127 with a PA.'),
    '20220610A:z': ('check paper', 'low', 'open',
                    'The repo changed from 1.016 to 1.017 on 2026-12-23 (commit a7773e2e); the sheet still has 1.016.'),
    '20231230D:z': ('check paper', 'low', 'open',
                    'The repo changed from 0.506 to 0.505 on 2026-12-23 (commit a7773e2e); the sheet still has 0.506.'),
    '20220912A:E(B-V)': ('check paper', 'low', 'open',
                         'A factor 2.6 at the same position. No paper is needed: query IRSA again at the host position.'),
    '20240310A:E(B-V)': ('check paper', 'low', 'open',
                         'A factor 6.7 at the same position. No paper is needed: query IRSA again at the host position.'),
    '20221027A:E(B-V)': ('check paper', 'low', 'open',
                         'A factor 1.5 at the same position. No paper is needed: query IRSA again at the host position.'),
}


def n_decimals(v):
    s = str(v).strip()
    return len(s.split('.')[1]) if re.fullmatch(r'-?\d+\.\d+', s) else 0


def decide(r):
    """(recommendation, confidence, fix_where, extra reason) for a differ row."""
    q, c = r['quantity'], r['cause']
    if r['id'] in OVERRIDE:
        return OVERRIDE[r['id']]
    if c.startswith('follows'):
        return 'no action', 'high', 'none', 'The website shows the repo offset.'
    if q.startswith('line_'):
        if c == 'convention':
            return 'keep repo', 'high', 'none', 'Repo line fluxes are corrected for Galactic extinction by rule.'
        return 'check paper', 'low', 'open', ''
    if q in ('host_position', 'FRB_position'):
        d = float(r['difference'])
        if c == 'precision':
            return 'no action', 'high', 'none', 'The two positions agree within their rounding.'
        if c == 'possible typo':
            return 'keep repo', 'high', 'sheet', 'The sheet contradicts itself and one of its own values matches the repo.'
        if c == 'different measurement':
            if q == 'host_position' and d > 0.5:
                return 'check paper', 'low', 'open', ''
            why = ('Two centroids of the same galaxy; the repo photometry, offsets and PATH results were made at the repo position.'
                   if q == 'host_position' else 'Same paper and the shift is inside the localisation ellipse.')
            return 'keep repo', 'medium', 'none', why
        return 'check paper', 'low', 'open', ''
    if q == 'E(B-V)':
        if c == 'convention':
            return 'keep repo', 'medium', 'sheet', 'The repo uses Schlafly & Finkbeiner (2011) throughout.'
        return 'keep repo', 'medium', 'none', 'A few percent at high reddening; the repo value is the IRSA mean at its own position.'
    if q in ('z', 'DM', 'RM', 'P_host'):
        if c == 'precision':
            if n_decimals(r['sheet_value']) > n_decimals(r['repo_value']):
                return 'keep sheet', 'medium', 'repo', 'The sheet has more digits of the same value.'
            return 'keep repo', 'high', 'none', 'The repo has more digits of the same value.'
        if c == 'possible typo':
            return 'keep repo', 'high', 'sheet', ''
        if c == 'convention':
            return 'keep repo', 'high', 'none', ''
        return 'check paper', 'low', 'open', ''
    if q == 'offset_ang':
        if c == 'possible typo':
            return 'keep repo', 'high', 'sheet', 'The website shows the repo offset.'
        return 'no action', 'high', 'none', 'The website shows the repo offset.'
    if q in ('Reff', 'Reff_kpc'):
        return 'keep repo', 'low', 'none', 'The repo value is its own Galfit fit; the sheet gives no reference for the size.'
    if q == 'FRB_ellipse':
        cl = r.get('ellipse_class', '')
        if c == 'precision':
            return 'no action', 'high', 'none', ''
        if c == 'convention':
            if 'stat' in cl:
                return 'no action', 'medium', 'none', 'The sheet holds the statistical part only; the repo keeps both parts.'
            return 'keep repo', 'medium', 'sheet', 'Same ellipse under another convention.'
        return 'check paper', 'low', 'open', 'The repo is the more likely side (QC6).'
    if r['group'] == 'derived':
        if c == 'precision':
            return 'keep repo', 'high', 'none', ''
        return 'keep repo', 'medium', 'none', 'Rule for M*, SFR and Z_gas: the repo wins where it has a value.'
    return 'check paper', 'low', 'open', ''


PRIORITY = {'repo': 1, 'open': 2, 'sheet': 3, 'none': 4}

DIFF_COLS = ['priority', 'id', 'FRB', 'quantity', 'group', 'sheet_value', 'sheet_ref',
             'repo_value', 'repo_ref', 'repo_source', 'difference', 'tolerance',
             'likely_cause', 'recommendation', 'confidence', 'fix_where', 'reason',
             'verdict', 'decision', 'decided_by', 'note']
# reconcile_decisions.csv. The first ten columns describe the row as it was
# when the file was made; the others are filled in by hand.
DEC_COLS = ['id', 'priority', 'prompt', 'FRB', 'quantity', 'sheet_value', 'sheet_ref',
            'repo_value', 'repo_ref', 'pdfs', 'paper_checked', 'where_in_paper',
            'paper_value', 'verdict', 'proposed_change', 'decision', 'decided_by', 'note']
DEC_HAND = ['paper_checked', 'where_in_paper', 'paper_value', 'verdict',
            'proposed_change', 'decision', 'decided_by', 'note']
# Prompts of website/prompts_differences.md, in order
PROMPTS = [('P1.1', 'Priority 1, prompt 1: values that rest on a paper'),
           ('P1.2', 'Priority 1, prompt 2: nebular SFR and negative A_V'),
           ('P2.1', 'Priority 2, prompt 1: P_host, Marnoch2026'),
           ('P2.2', 'Priority 2, prompt 2: P_host, origin of the repo values'),
           ('P2.3', 'Priority 2, prompt 3: redshifts'),
           ('P2.4', 'Priority 2, prompt 4: host positions'),
           ('P2.5', 'Priority 2, prompt 5: FRB positions and ellipses, ASKAP'),
           ('P2.6', 'Priority 2, prompt 6: FRB positions and ellipses, other telescopes'),
           ('P2.7', 'Priority 2, prompt 7: DM and RM'),
           ('P2.8', 'Priority 2, prompt 8: line fluxes, SFR and E(B-V)'),
           ('M1', 'Missing data, prompt 1: stellar masses of the DSA hosts'),
           ('M2-M3', 'Missing data, prompts 2 and 3: values to ingest from papers'),
           ('M4', 'Missing data, prompt 4: values with no usable source')]
# PDFs that a prompt needs beyond (or, for P2.1, in place of) those of its rows
PROMPT_ONLY = {'P2.1': ['Marnoch2026.pdf']}
PROMPT_EXTRA = {'P2.6': ['Dong2026.pdf'], 'M1': ['Sharma2024.pdf']}
ING_COLS = ['id', 'FRB', 'quantity', 'group', 'only_in', 'value', 'error', 'ref',
            'paper_in_repo', 'suggested_action', 'note', 'decision', 'decided_by']
PAP_COLS = ['sheet_code', 'repo_code', 'kind', 'doi', 'ads_link', 'title',
            'n_check_sheet_side', 'n_check_repo_side', 'n_differences', 'n_ingest',
            'FRBs', 'pdf', 'have_pdf', 'note']

SHEET_ERR = {'Reff': 'err_Reff', 'Reff_kpc': 'err_Reff_kpc', 'line_OII': 'err_OII_flux',
             'line_Hbeta': 'err_Hbeta_flux', 'line_OIII4959': 'err_OIII4959_flux',
             'line_OIII5007': 'err_OIII5007_flux', 'line_NII6549': 'err_NII6549_flux',
             'line_Halpha': 'err_Halpha_flux', 'line_NII6583': 'err_NII6583_flux',
             'line_SII6717': 'err_SII6717_flux', 'line_SII6731': 'err_SII6731_flux'}
ORDER = ['host_position', 'E(B-V)', 'z', 'is_zphot', 'P_host', 'offset_ang', 'Reff',
         'Reff_kpc', 'lines', 'FRB_position', 'FRB_ellipse', 'DM', 'RM', 'repeater',
         'logMstar', 'SFR_SED', 'SFR_nebular', 'logZ_gas']
CODE_RE = re.compile(r"[A-Za-z][A-Za-z\-]*\+?\d{2,4}[a-z]?(?:_[A-Za-z]+)?")


def qname(q):
    return 'lines' if q.startswith('line_') else q


def paper_keys(text, side, cat_keys, hj=False):
    """Catalogue keys of the reference codes found in a ref string."""
    out = []
    for code in CODE_RE.findall(text or ''):
        k = PP.key(code, side, hj)
        if k in cat_keys and k not in out:
            out.append(k)
    return out


def prompt_for(d, base):
    """The prompt(s) of prompts_differences.md that handle a Priority 1 or 2 row."""
    q = d['quantity']
    if d['priority'] == 1:
        return 'P1.2' if q == 'SFR_nebular' else 'P1.1'
    if q == 'P_host':
        return 'P2.1 P2.2' if 'Marnoch2026' in d['sheet_ref'] else 'P2.2'
    if q in ('FRB_position', 'FRB_ellipse'):
        return 'P2.5' if base[d['FRB']]['telescope'] == 'ASKAP' else 'P2.6'
    return {'z': 'P2.3', 'host_position': 'P2.4', 'DM': 'P2.7', 'RM': 'P2.7'}.get(q, 'P2.8')


def read_decisions(path=DECISIONS):
    """{id: row} of a decisions file, or {} when there is no file.
    The file is only ever read here ('utf-8-sig' copes with a spreadsheet export)."""
    if not os.path.exists(path):
        return {}
    with open(path, newline='', encoding='utf-8-sig') as f:
        rows = [{(k or '').strip(): (v or '').strip() for k, v in r.items()} for r in csv.DictReader(f)]
    out = {}
    for r in rows:
        if not r.get('id'):
            continue
        if r['id'] in out:
            sys.exit('%s has the id %s twice' % (os.path.basename(path), r['id']))
        out[r['id']] = r
    return out


def new_decisions(B):
    """Write a blank reconcile_decisions.csv. Never replaces an existing file."""
    if os.path.exists(DECISIONS):
        sys.exit('%s exists; it is never overwritten. Move it away first.' % DECISIONS)
    rows = [dict({c: '' for c in DEC_HAND}, **{c: d[c] for c in DEC_COLS if c not in DEC_HAND})
            for d in B['diffs'] if d['priority'] in (1, 2)]
    with open(DECISIONS, 'x', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=DEC_COLS)
        w.writeheader()
        w.writerows(rows)
    print('wrote %s (%d rows)' % (DECISIONS, len(rows)))


def build():
    H, F, D = C.load_sheet()
    base = C.load_repo()[1]
    dec = read_decisions()
    ing_dec = {**dec, **read_decisions(INGEST_DECISIONS)}   # for the one-sided values
    recs = cmp_host.records() + cmp_frb.records() + cmp_derived.records()
    cat = {p['key']: p for p in PP.catalogue()}
    real = {k for k, p in cat.items() if p['kind'] in ('paper', 'ATel')}

    # ---------------- differences
    diffs = []
    for r in recs:
        if r['status'] != 'differ':
            continue
        rec, conf, where, extra = decide(r)
        reason = (r.get('evidence') or '').strip()
        if extra and extra not in reason:
            reason = (reason.rstrip('.') + '. ' + extra) if reason else extra
        diffs.append(dict(r, priority=PRIORITY[where], likely_cause=r['cause'],
                          recommendation=rec, confidence=conf, fix_where=where,
                          reason=reason,
                          **{c: dec.get(r['id'], {}).get(c, '') for c in ('verdict', 'decision', 'decided_by', 'note')}))
    diffs.sort(key=lambda d: (d['priority'], ORDER.index(qname(d['quantity'])), d['FRB'], d['quantity']))

    # ---------------- one-sided values
    ingest = []
    for r in recs:
        if r['status'] not in ('sheet_only', 'repo_only'):
            continue
        q, n = r['quantity'], r['FRB']
        sheet = r['status'] == 'sheet_only'
        val = r['sheet_value'] if sheet else r['repo_value']
        ref = r['sheet_ref'] if sheet else r['repo_ref']
        err = r.get('err') or r.get('sheet_err') or ''
        if sheet and not err and q in SHEET_ERR:
            err = H[n].get(SHEET_ERR[q], '')
            if q.startswith('line_') and C.num(err) is not None:
                err = '%.4g' % (C.num(err) * 1e-17)   # sheet unit -> erg/s/cm2
        notes = []
        keys = paper_keys(ref, 'sheet' if sheet else 'repo', real, hj=not sheet)
        in_repo = ''
        if sheet:
            in_repo = 'yes' if any(cat[k]['repo_code'] for k in keys) else 'no'
            if q == 'E(B-V)':
                action = 'none: the build fills it (IRSA query)'
                notes.append('The host JSON has no photometry section yet.')
            elif q in ('z', 'is_zphot') and keys:
                action = 'ingest from paper'
            elif r.get('sharma2024_logMstar') not in (None, ''):
                action = 'ingest from repo table'
                notes.append('Literature/sharma2024_derived.csv has Mstar (log = %.3f%s); the host JSON gets it at the next rebuild.'
                             % (r['sharma2024_logMstar'], '' if r.get('sharma2024_match') else ', which does NOT match the sheet'))
            elif not keys:
                action = 'find the source first'
                notes.append('The sheet gives no usable reference (%s).' % (ref or 'blank'))
            else:
                action = 'ingest from paper'
            if q in ('Reff', 'Reff_kpc'):
                action = 'find the source first'
                notes = ['The sheet has no reference column for the size.']
            flag = r.get('sheet_flag', '')
            if flag and flag != 'measurement':
                notes.append('Sheet flag: %s.' % flag)
            if q == 'RM' and 'Verdi2026' in ref:
                notes.append('Sheet notes say Verdi2026 uses the opposite RM sign for DSA FRBs: check the sign.')
            if not str(err).strip() or C.num(err) in (None, 0.0):
                if q not in ('E(B-V)', 'P_host', 'z', 'is_zphot'):
                    notes.append('No error in the sheet.')
            ev = (r.get('evidence') or '').strip()
            if ev and not any(ev[:25] in x for x in notes) and 'sharma2024_' not in ev and 'sheet flag' not in ev:
                notes.append(ev)
        else:
            action = 'none: the repo value goes to the website'
            if r.get('repo_limit'):
                notes.append('Upper limit in the repo.')
            ev = (r.get('evidence') or '').strip()
            if ev:
                notes.append(ev)
        ingest.append(dict(id=r['id'], FRB=n, quantity=q, group=r['group'],
                           only_in='sheet' if sheet else 'repo', value=val, error=err,
                           ref=ref, paper_in_repo=in_repo, suggested_action=action,
                           note=' '.join(notes), decision=ing_dec.get(r['id'], {}).get('decision', ''),
                           decided_by=ing_dec.get(r['id'], {}).get('decided_by', ''),
                           _keys=keys))
    ingest.sort(key=lambda d: (d['only_in'] != 'sheet', ORDER.index(qname(d['quantity'])), d['FRB'], d['quantity']))

    # ---------------- papers
    cnt = defaultdict(lambda: dict(cs=0, cr=0, nd=0, ni=0, frbs=set()))
    for d in diffs:
        if d['recommendation'] == 'no action':
            continue
        ks = paper_keys(d['sheet_ref'], 'sheet', real)
        kr = paper_keys(d['repo_ref'], 'repo', real, hj=d['repo_source'].startswith(('host JSON', 'derived')))
        for k in set(ks + kr):
            cnt[k]['nd'] += 1
        if d['recommendation'] == 'check paper':
            for k in ks:
                cnt[k]['cs'] += 1
                cnt[k]['frbs'].add(d['FRB'])
            for k in kr:
                if k not in ks:
                    cnt[k]['cr'] += 1
                    cnt[k]['frbs'].add(d['FRB'])
    for i in ingest:
        if i['only_in'] == 'sheet' and i['suggested_action'].startswith(('ingest from paper', 'find')):
            for k in i['_keys']:
                cnt[k]['ni'] += 1
                cnt[k]['frbs'].add(i['FRB'])
    paps = []
    for k, c in cnt.items():
        p = cat[k]
        if not (c['cs'] or c['cr'] or c['ni']):
            continue
        pdf = p.get('pdf') or ((p['sheet_code'] or p['repo_code']) + '.pdf')
        paps.append(dict(sheet_code=p['sheet_code'], repo_code=p['repo_code'], kind=p['kind'],
                         doi=p['doi'], ads_link=p['ads_link'], title=p['title'],
                         n_check_sheet_side=c['cs'], n_check_repo_side=c['cr'],
                         n_differences=c['nd'], n_ingest=c['ni'],
                         FRBs=' '.join(sorted(c['frbs'])), pdf=pdf,
                         have_pdf='yes' if os.path.exists(os.path.join(PDF_DIR, pdf)) else 'no',
                         note=p.get('note', '')))
    paps.sort(key=lambda p: (-(p['n_check_sheet_side'] + p['n_check_repo_side']), -p['n_ingest'], p['sheet_code'] or p['repo_code']))

    # ---------------- prompt and PDFs of each Priority 1 and 2 row
    pdf_of = lambda k: cat[k].get('pdf') or ((cat[k]['sheet_code'] or cat[k]['repo_code']) + '.pdf')
    for d in diffs:
        if d['priority'] not in (1, 2):
            continue
        d['prompt'] = prompt_for(d, base)
        ks = [] if d['quantity'] == 'E(B-V)' else (       # E(B-V) needs an IRSA query, not a paper
            paper_keys(d['sheet_ref'], 'sheet', real)
            + paper_keys(d['repo_ref'], 'repo', real, hj=d['repo_source'].startswith(('host JSON', 'derived'))))
        d['pdfs'] = ' '.join(dict.fromkeys(pdf_of(k) for k in ks))
    need = defaultdict(set)                               # prompt -> PDFs
    for d in diffs:
        for p in d.get('prompt', '').split():
            need[p].update(PROMPT_ONLY.get(p) or d['pdfs'].split())
    for i in ingest:
        if i['only_in'] == 'sheet':
            a = i['suggested_action']
            p = 'M2-M3' if a.startswith('ingest from paper') else 'M4' if a.startswith('find') else ''
            if p:
                need[p].update(pdf_of(k) for k in i['_keys'])
    for p, x in PROMPT_EXTRA.items():
        need[p].update(x)
    return dict(recs=recs, diffs=diffs, ingest=ingest, papers=paps, cat=cat,
                dec=dec, need=need,
                H=H, F=F, D=D, self=SC.selfcheck(), one=OS.main(),
                galid=cmp_host.passthrough(), rm_mw=cmp_frb.passthrough())


def write_csv(name, cols, rows):
    with open(os.path.join(OUT, name), 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------------------ report
def table(head, rows):
    out = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    for r in rows:
        out.append('| ' + ' | '.join(str(x).replace('|', '/') for x in r) + ' |')
    return '\n'.join(out)


def short(s, n=150):
    s = str(s)
    return s if len(s) <= n else s[:n - 1].rstrip() + '…'


def report(B):
    recs, diffs, ingest, paps = B['recs'], B['diffs'], B['ingest'], B['papers']
    hosts, base = C.load_repo()
    L = []
    A = L.append
    shared = C.shared_frbs()
    A('# Reconciliation of the FRB Hosts sheet and the FRB repo\n')
    A('Written by `website/reconcile_website.py` on %s. Do not edit by hand: run the script again.\n'
      % datetime.date.today().isoformat())
    A('## Summary\n')
    cst = Counter(r['status'] for r in recs)
    crec = Counter(d['recommendation'] for d in diffs)
    cpri = Counter(d['priority'] for d in diffs)
    A('- **Compared:** %d FRBs that are in both the sheet (%d FRBs) and `public_hosts.csv` (%d hosts), in %d quantities.'
      % (len(shared), len(B['H']), len(hosts), len(ORDER)))
    A('- **Result:** %d values agree, %d differ, %d are only in the sheet and %d only in the repo.'
      % (cst['agree'], cst['differ'], cst['sheet_only'], cst['repo_only']))
    A('- **Of the %d differences:** %d mean the repo should change, %d are open (a paper or a check is needed), '
      '%d are sheet-side errors where the repo stands, and %d need nothing.'
      % (len(diffs), cpri[1], cpri[2], cpri[3], cpri[4]))
    A('- **The causes and recommendations were made without opening a paper.** They come from the two data sets, the sheet notes and the repo history. '
      'The checks against the papers, and the decisions, are recorded in `reconcile_decisions.csv` (see "Checks and decisions").')
    A('- **This script changes nothing** in the repo data or in the sheet.\n')
    A('## Files\n')
    A(table(['File', 'Content', 'Rows'], [
        ['`reconcile_differences.csv`', 'One row per difference, sorted by `priority`. Rewritten by every run', len(diffs)],
        ['`reconcile_ingest.csv`', 'Values that only one side has. Rewritten by every run', len(ingest)],
        ['`reconcile_papers.csv`', 'Papers needed for the open rows and for the sheet-only values. Rewritten by every run', len(paps)],
        ['`reconcile_report.md`', 'This report. Rewritten by every run', ''],
        ['`reconcile_decisions.csv`', 'Checks against the papers and decisions, filled in by hand. The script only reads it', len(B['dec']) if B['dec'] else 'no file'],
    ]))
    A('\nThe script is `website/reconcile_website.py`, with its modules in `website/reconcile_lib/`. '
      'Do not type into the three rewritten CSVs: their `verdict`, `decision`, `decided_by` and `note` columns are copied from `reconcile_decisions.csv`.\n')

    # --- counts
    A('## Counts per quantity\n')
    ct = defaultdict(Counter)
    for r in recs:
        ct[qname(r['quantity'])][r['status']] += 1
    rows = [[q, ct[q]['agree'], ct[q]['differ'], ct[q]['sheet_only'], ct[q]['repo_only']] for q in ORDER]
    rows.append(['**Total**'] + ['**%d**' % cst[s] for s in ('agree', 'differ', 'sheet_only', 'repo_only')])
    A(table(['Quantity', 'Agree', 'Differ', 'Sheet only', 'Repo only'], rows))
    A('\n`lines` is the sum over nine emission lines. A position is one row (the separation), and an ellipse is one row (a, b and PA).\n')
    A('Tolerances: positions %(pos)s arcsec; E(B-V) %(ebv)s; z %(z)s; P_host %(p_host)s; DM %(dm)s pc/cm^3; RM %(rm)s rad/m^2; '
      'log M* and log Z_gas 0.05 dex; `Reff` and SFR from the SED 5%%; line fluxes and nebular SFR 10%%; '
      'ellipse 0.015 arcsec (or 1%% or the rounding of the coarser number, for large ellipses) and 0.5 deg in PA.\n' % C.TOL)

    # --- differences
    A('## The differences\n')
    A('### How to read `reconcile_differences.csv`\n')
    A(table(['`priority`', '`fix_where`', 'Meaning', 'Rows'], [
        [1, 'repo', 'The repo should change (`keep sheet` or `fix repo`)', cpri[1]],
        [2, 'open', 'Undecided: `check paper`', cpri[2]],
        [3, 'sheet', 'The sheet is the side that is off; the repo stands. Information for the sheet maintainers', cpri[3]],
        [4, 'none', 'Nothing to do: rounding, a known convention, a row that follows another, or two valid measurements', cpri[4]],
    ]))
    A('\nBecause the repo will be the source for the website, only priorities 1 and 2 are work. '
      '`confidence` says how firm the recommendation is; `reason` gives the evidence.\n')
    cc = defaultdict(Counter)
    for d in diffs:
        cc[d['likely_cause'].split(' ')[0] if d['likely_cause'].startswith('follows') else d['likely_cause']][d['recommendation']] += 1
    recs_ = ['keep sheet', 'fix repo', 'check paper', 'keep repo', 'no action']
    A(table(['Likely cause'] + recs_ + ['Total'],
            [[c] + [cc[c][x] or '' for x in recs_] + [sum(cc[c].values())] for c in sorted(cc, key=lambda c: -sum(cc[c].values()))]
            + [['**Total**'] + ['**%d**' % crec[x] for x in recs_] + ['**%d**' % len(diffs)]]))
    A('')
    A('### Priority 1: the repo should change (%d)\n' % cpri[1])
    A(table(['Row', 'Sheet', 'Repo', 'Recommendation', 'Why'],
            [[d['id'], short(d['sheet_value'], 30), short(d['repo_value'], 30), d['recommendation'], short(d['reason'], 220)]
             for d in diffs if d['priority'] == 1]))
    A('')
    A('### Priority 2: open rows (%d)\n' % cpri[2])
    oq = Counter(qname(d['quantity']) for d in diffs if d['priority'] == 2)
    A('By quantity: ' + ', '.join('%s %d' % (q, oq[q]) for q in ORDER if oq[q]) + '.\n')
    A(table(['Row', 'Sheet (ref)', 'Repo (ref)', 'Cause', 'Evidence'],
            [[d['id'], '%s (%s)' % (short(d['sheet_value'], 28), short(d['sheet_ref'], 22) or '-'),
              '%s (%s)' % (short(d['repo_value'], 28), short(d['repo_ref'], 34) or '-'),
              d['likely_cause'], short(d['reason'], 170)]
             for d in diffs if d['priority'] == 2]))
    A('')
    A('### Priority 3: sheet-side errors, for the sheet maintainers (%d)\n' % cpri[3])
    A(table(['Row', 'Sheet', 'Repo', 'Cause', 'Evidence'],
            [[d['id'], short(d['sheet_value'], 30), short(d['repo_value'], 30), d['likely_cause'], short(d['reason'], 200)]
             for d in diffs if d['priority'] == 3]))
    A('')
    A('### Priority 4: nothing to do (%d)\n' % cpri[4])
    p4 = Counter((qname(d['quantity']), 'follows' if d['likely_cause'].startswith('follows') else d['likely_cause'])
                 for d in diffs if d['priority'] == 4)
    A(table(['Quantity', 'Cause', 'Rows'], [[q, c, n] for (q, c), n in sorted(p4.items(), key=lambda x: (ORDER.index(x[0][0]), -x[1]))]))
    A('')

    decisions_section(B, A)

    # --- one-sided
    A('## Values that only one side has\n')
    so = [i for i in ingest if i['only_in'] == 'sheet']
    ro = [i for i in ingest if i['only_in'] == 'repo']
    A('`reconcile_ingest.csv` has %d values that only the sheet has and %d that only the repo has.\n' % (len(so), len(ro)))
    ca = defaultdict(Counter)
    for i in so:
        ca[qname(i['quantity'])][i['suggested_action'].split(':')[0]] += 1
    acts = sorted({a for c in ca.values() for a in c})
    A(table(['Quantity (sheet only)'] + acts + ['Total'],
            [[q] + [ca[q][a] or '' for a in acts] + [sum(ca[q].values())] for q in ORDER if q in ca]))
    A('')
    A('- **`ingest from repo table`:** stellar masses of DSA hosts. `Literature/sharma2024_derived.csv` has them in the column `Mstar` (QP51); '
      'a rebuild of the host JSONs fills these without the sheet.')
    A('- **`find the source first`:** the sheet gives no usable reference (`?`, blank, a probable typo such as `Sharma2025`), or it is a size, for which the sheet has no reference column.')
    A('- **`none`:** E(B-V) for hosts whose JSON has no photometry section; the build fills it.\n')
    A('The repo-only values need no action; they go to the website as they are.\n')

    # --- FRBs on one side
    one = B['one']
    A('## FRBs that only one side has\n')
    A('**In the sheet but not in `public_hosts.csv` (%d).** Candidates for the repo. '
      '"Derived" counts M*, SFR (SED), SFR (nebular) and Z_gas; "ph" marks a photometric z.\n' % len(one['sheet_only_frbs']))
    A(table(['FRB', 'Host in the sheet', 'z', 'P_host', 'In `FRBs_base.csv`', 'Derived', 'Lines', 'Main references'],
            [[x['FRB'], short(x['GalID'], 28), (x['z'] if C.num(x['z']) is not None or x['z'] == '0' else '-') + (' ph' if x['is_zphot'].lower().startswith('y') else ''),
              x['P_host'] if C.num(x['P_host']) is not None else '-', 'yes' if x['in_FRBs_base'] else 'no',
              x['n_derived'], x['n_lines'],
              ', '.join(c for c in x['refs'] if PP.kind(PP.key(c, 'sheet')) in ('paper', 'ATel'))[:60]]
             for x in one['sheet_only_frbs']]))
    A('')
    A('**In `public_hosts.csv` but not in the sheet (%d):** %s.\n' % (
        len(one['repo_only_hosts']),
        '; '.join('%s (z %s, P_Ox %s, %s)' % (x['FRB'], x['z'] or 'none', x['P_Ox'], x['References']) for x in one['repo_only_hosts'])))
    A('`FRBs_base.csv` also has %d FRBs that are not in the sheet; %d of them have a redshift (%s).\n' % (
        one['repo_frbs_not_in_sheet_count'], len(one['repo_frbs_not_in_sheet_with_z']), ', '.join(one['repo_frbs_not_in_sheet_with_z'])))

    # --- pass-through
    A('## Values passed from the sheet to the website\n')
    ng = sum(1 for n in shared if (B['galid'].get(n) or {}).get('GalID'))
    nr = sum(1 for n in shared if (B['rm_mw'].get(n) or {}).get('RM_MW') is not None)
    A('- `GalID`: the sheet has one for %d of the %d shared FRBs; the others get the name built from the coordinates.' % (ng, len(shared)))
    A('- `RM_MW` and `RM_MW_err`: the sheet has them for %d of the %d shared FRBs. The repo has no such value.\n' % (nr, len(shared)))

    # --- self check
    S = B['self']
    A('## The repo against itself\n')
    by = defaultdict(list)
    for x in S:
        by[(x['check'], re.sub(r'old code .*', 'old code', x['detail']))].append(x)
    names = lambda xs: ', '.join(x['FRB'] for x in xs)
    A('- **Files:** every host in `public_hosts.csv` has a row in `FRBs_base.csv`, an FRB JSON and a host JSON.%s'
      % (' Extra folder without a host row: `Galaxies/%s`.' % names(by[(1, 'Galaxies folder without public_hosts row')])
         if by.get((1, 'Galaxies folder without public_hosts row')) else ''))
    z2 = [x for x in S if x['check'] == 2]
    A('- **Redshift** (`public_hosts.csv`, `FRBs_base.csv`, the two JSONs): %s'
      % ('no disagreement in value. Missing in some files: %s.' % names(z2) if z2 else 'consistent.'))
    A('- **P(O|x):** blank in `FRBs_base.csv` for %d hosts that have `P_Ox` in `public_hosts.csv`; blank in both for %d (%s). Where both are filled they agree.'
      % (len(by[(3, 'P(O|x) blank in FRBs_base')]), len(by[(3, 'P_Ox blank in public_hosts')]), names(by[(3, 'P_Ox blank in public_hosts')])))
    h4 = sorted(by[(4, 'host position disagreement')], key=lambda x: -x['values']['sep_arcsec'])
    A('- **Host position, `public_hosts.csv` against the host JSON:** %s. These JSONs were built from an older `Coord`; a rebuild fixes them.'
      % ', '.join('%s %.2f"' % (x['FRB'], x['values']['sep_arcsec']) for x in h4))
    p5 = by.get((5, 'FRB position disagreement'), [])
    d6 = [x for x in S if x['check'] == 6]
    s6 = '; '.join('%s: %s' % (d, names([x for x in d6 if x['detail'] == d])) for d in sorted({x['detail'] for x in d6}))
    # The host JSONs have a copy of the FRB position
    p5f = [x for x in p5 if x['values']['sep_arcsec'].get('FRBs_base - FRB_JSON', 0) > 0.01]
    p5h = [x for x in p5 if x['values']['sep_arcsec'].get('FRBs_base - host_JSON', 0) > 0.01]
    A('- **FRB JSONs against `FRBs_base.csv`:** DM, RM and repeater flags: %s. Positions: %s.%s'
      % (s6 or 'all agree', 'the JSON has an older one for ' + names(p5f) if p5f else 'all agree',
         ' A rebuild fixes all of these.' if s6 or p5f else ''))
    A('- **FRB position in the host JSONs, against `FRBs_base.csv`:** %s.'
      % ('older for ' + names(p5h) + '; a rebuild of these hosts fixes them' if p5h else 'all agree'))
    old = by[(7, 'old code')]
    A('- **Old reference codes in the JSONs:** %s. The CSVs have none.'
      % '; '.join('%s (%s)' % (x['detail'].replace('old code ', ''), ', '.join('%d in %s' % (v, k) for k, v in x['values']['counts'].items())) for x in old))
    A('- **Empty sections in host JSONs:** %d hosts have no photometry and %d have no `derived` section.\n'
      % (len(by[(8, 'no photometry')]), len(by[(8, 'no derived')])))

    # --- papers
    A('## Papers\n')
    need = [p for p in paps if p['n_check_sheet_side'] + p['n_check_repo_side']]
    A('`reconcile_papers.csv` lists %d papers: %d are needed for open rows, and the others only for sheet-only values. '
      '%d have a DOI, %d only a link, %d neither.\n' % (
          len(paps), len(need), sum(1 for p in paps if p['doi']),
          sum(1 for p in paps if not p['doi'] and p['ads_link']), sum(1 for p in paps if not p['doi'] and not p['ads_link'])))
    A('- `n_check_sheet_side`: open rows where the sheet cites this paper for the value.')
    A('- `n_check_repo_side`: open rows where the paper is in the repo\'s list for that FRB or host. The repo does not say which paper holds which number, so this count is an upper limit.')
    A('- `n_ingest`: sheet-only values that cite the paper.')
    A('- `pdf`: the file name to use in `~/Astronomy/FRB/website/papers/`; `have_pdf` says whether it is there.\n')
    A('The ten papers that settle the most open rows:\n')
    A(table(['Sheet code', 'Repo code', 'DOI or link', 'Open rows (sheet side)', 'Open rows (repo side)', 'Sheet-only values'],
            [[p['sheet_code'] or '-', p['repo_code'] or '-', p['doi'] or p['ads_link'] or '-',
              p['n_check_sheet_side'], p['n_check_repo_side'], p['n_ingest']] for p in paps[:10]]))
    A('')
    A(NOTES)
    return '\n'.join(L) + '\n'


def decisions_section(B, A):
    """Status of reconcile_decisions.csv, and the PDFs that each prompt needs."""
    dec, diffs, need = B['dec'], B['diffs'], B['need']
    work = {d['id']: d for d in diffs if d['priority'] in (1, 2)}
    A('## Checks and decisions\n')
    if not dec:
        A('There is no `reconcile_decisions.csv`. Make a blank one with `python3 website/reconcile_website.py --new-decisions`.\n')
    else:
        has = lambda c: sum(1 for r in dec.values() if r.get(c))
        A('`reconcile_decisions.csv` has %d rows: %d with a paper checked, %d with a verdict and %d with a decision.\n'
          % (len(dec), has('paper_checked'), has('verdict'), has('decision')))
        cv = Counter(r['verdict'] for r in dec.values() if r.get('verdict'))
        cd = Counter(r['decision'] for r in dec.values() if r.get('decision'))
        if cv:
            A('- **Verdicts:** ' + ', '.join('%s %d' % x for x in cv.most_common()) + '.')
        if cd:
            A('- **Decisions:** ' + ', '.join('%s %d' % x for x in cd.most_common()) + '.')
        miss = [i for i in work if i not in dec]
        if miss:
            A('- **Priority 1 or 2 rows that are not in the file (%d):** %s. Add them by hand.' % (len(miss), ', '.join(miss)))
        stat = {r['id']: r['status'] for r in B['recs']}
        pri = {d['id']: d['priority'] for d in diffs}
        gone = [(i, 'priority %d' % pri[i] if i in pri else {'agree': 'the two sides agree now'}.get(stat.get(i), stat.get(i) or 'not compared'))
                for i in dec if i not in work and stat.get(i) not in ('sheet_only', 'repo_only')]
        if gone:
            A('- **Rows of the file that are no longer a Priority 1 or 2 difference (%d):** %s.'
              % (len(gone), '; '.join('%s (%s)' % x for x in gone)))
        moved = [i for i, r in dec.items() if i in work and any(
            c in r and r[c] != str(work[i][c]).strip() for c in ('sheet_value', 'repo_value'))]
        if moved:
            A('- **Rows whose sheet or repo value changed after the file was made (%d):** %s. Their checks may be out of date.'
              % (len(moved), ', '.join(moved)))
        if cv or cd or miss or gone or moved:
            A('')
    A('### PDFs per prompt\n')
    A('The prompts are those of `website/prompts_differences.md`. A row counts for every prompt that handles it. '
      'The PDFs are those of the papers cited by either side for the rows of the prompt, in `%s`. '
      'The repo lists references per FRB or per host, so not every one of them holds the number.\n'
      % PDF_DIR.replace(os.path.expanduser('~'), '~'))
    have = lambda f: os.path.exists(os.path.join(PDF_DIR, f))
    nrow = Counter(p for d in work.values() for p in d['prompt'].split())
    nver = Counter(p for d in work.values() for p in d['prompt'].split() if d['verdict'])
    ning = Counter('M1' if i['suggested_action'].startswith('ingest from repo') else
                   'M2-M3' if i['suggested_action'].startswith('ingest from paper') else
                   'M4' if i['suggested_action'].startswith('find') else ''
                   for i in B['ingest'] if i['only_in'] == 'sheet')
    rows = []
    for p, title in PROMPTS:
        fs = sorted(need.get(p, ()))
        rows.append([title, nrow[p] or ning[p], nver[p] if p in nrow else '',
                     ', '.join(f[:-4] for f in fs if have(f)) or '-',
                     ', '.join(f[:-4] for f in fs if not have(f)) or '-'])
    A(table(['Prompt', 'Rows', 'With a verdict', 'PDFs there', 'PDFs missing'], rows))
    allf = sorted({f for fs in need.values() for f in fs})
    A('\n%d PDFs are needed in all; %d are there and %d are missing.\n'
      % (len(allf), sum(map(have, allf)), sum(not have(f) for f in allf)))


NOTES = """## Notes from the run of 2026-12-28

These points come from reading the results; the script does not derive them.

### Repo problems found on the way

- **Negative dust correction in the nebular SFR.** `build_hosts.py` calls `calc_nebular_AV('Ha/Hb')` without `min_AV=0`, so a low Balmer ratio lowers the SFR. Two hosts are affected: 20121102A (A_V = -0.16) and 20200906A (A_V = -1.80).
- **20230718A has `P_Ox` = 0** in `public_hosts.csv`, which looks like a placeholder.
- **Line fluxes of 20121102A.** The repo values are the published ones corrected with A_V = 2.42, a number hard-coded in `old_build_hosts.py`. The current E(B-V) of 0.68 would give a correction about 15% smaller in A_V.
- **Dong2026 FRBs** (20250206A, 20250410E, 20250507A, 20250515A, 20250704A): the repo positions are rounded to whole seconds of RA, the statistical ellipses are far smaller than that rounding, and the systematic terms are 3.7 to 5.1 arcsec. The positions and the meaning of the systematic term should be checked in the paper.
- **Two redshifts changed on 2026-12-23** (commit a7773e2e): 20220610A from 1.016 to 1.017 and 20231230D from 0.506 to 0.505. The sheet still has the earlier values.
- **`Niu2021` and `Niu2022`** are probably one paper under two codes in the repo (20190520B). `Ibik2024b` in the repo may be the sheet's `Ibik2024a`.
- **`FRBs_base.csv` `refs` holds two alias notes** that are not references: `burst:FRB20231204A` and `burst:FRB20231128A`.

### Sheet problems, for its maintainers

- **Decimal degrees that contradict the sexagesimal columns** of the same row. Hosts: 20220208A, 20210912A, 20210410D, 20240318A, 20220726A, 20221012A. FRBs: 20240209A, 20240114A, 20220529A. `calc_ang_off` is computed from the sexagesimal columns, so it is wrong in such rows (for example 20181112A, 20220105A, 20230814F).
- **20220204A:** the host position is a copy of the FRB position.
- **20190102C:** the DM has two digits swapped (346.5 for 364.5).
- **`FRB_PA` = 0 with a different from b** (20220726A, 20221027A, 20221029A): 0 seems to mean "not filled" there, not a circle.
- **`Reff` and `Reff_kpc` disagree with each other** in many rows (up to a factor 2.6), so the two columns come from different sources.
- **`err_DM`** is 7 for 20200223B and 4 for 20210603A where the repo has 0.007 and 0.004: the notation 202.268(7) seems to have been copied without scaling.
- **Possible copy between rows:** 20230526A and 20231226A have the same nebular SFR, Z_gas and E(B-V).
- **Negative `SFR_Nebular`** for 20190303B and 20190502A (Sun2026): these look like log values.
- **`20261031A`:** the title of the sheet's own source (Uttarkar2026) says FRB 20261031B, so the name in the FRB tab may be the right one.
- **Reference codes:** `Sharma2025` and `Sharma2026` are probably drag-fill errors for `Sharma2024`; `RAGALADE` and `2MASS-XS` are misspelt; the `References` tab has three duplicate rows (Gordon2023, Bannister2019, Levan2018).

### Limits of this comparison

- **`different paper` rests on the cited codes only.** The repo lists references per FRB or per host, not per number, so "the sheet's paper is in the repo's list" does not prove that the repo number came from it.
- **Ellipses of the CHIME2025 FRBs** (20 rows) count as agreeing: the sheet values are the repo values rounded to 0.001 arcmin, which is 1.08% on the minor axis, just over the 1% rule.
- **The 0.015 arcsec ellipse tolerance is loose for very small ellipses.** Two rows that count as agreeing differ by about 12% in b: 20121102A (0.0022 against 0.0025) and 20190520B (0.08 against 0.09).
- **Hand diagnoses.** Some causes and all entries of `OVERRIDE` in the script were written for individual FRBs of this export. On a new export they apply only while the values are unchanged in kind; new differences get the generic rules.
- **Not compared, as agreed:** magnitudes, `Semiaxis_a/b`, `PosAngle`, `err_RA/Dec`, literature offsets, `DM_MW`, `DM_halo`, `err_z`, the flag columns, and all errors.
"""


def main():
    B = build()
    if '--new-decisions' in sys.argv[1:]:
        return new_decisions(B)
    write_csv('reconcile_differences.csv', DIFF_COLS, B['diffs'])
    write_csv('reconcile_ingest.csv', ING_COLS, B['ingest'])
    write_csv('reconcile_papers.csv', PAP_COLS, B['papers'])
    with open(os.path.join(OUT, 'reconcile_report.md'), 'w', encoding='utf-8') as f:
        f.write(report(B))
    print('differences %d, one-sided %d, papers %d' % (len(B['diffs']), len(B['ingest']), len(B['papers'])))
    print(Counter(d['recommendation'] for d in B['diffs']))


if __name__ == '__main__':
    main()
