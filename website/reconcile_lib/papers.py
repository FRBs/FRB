"""Catalogue of the papers (reference codes) used in the sheet and/or the repo.
Read-only on both; as a script writes papers.json and prints a table."""
import csv, json, os, sys
from collections import Counter, defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (REPO, SHEET_DIR, load_sheet, load_repo, host_json, ref_key,
                    split_refs)

# Fixes on top of common.ref_key, applied to its result, so that the catalogue
# has one entry per paper (they stay harmless if ref_key itself is corrected).
KEY_FIX = {'connor2024': 'connor2025',            # the December sheet has Connor2025
           'leung2025bcigale': 'leung2025b',      # method suffixes, same paper
           'leung2025bnedlvs': 'leung2025b',
           'michilli2023sdss': 'michilli2023'}
SURVEYS = {'panstarrs', '2mass', '2massxsc', '2massxs', 'desdr2', 'sdss',
           'legacysurvey', 'skymapper', 'allwise', 'wise', 'regalade',
           'sga2020', 'news'}
NOT_REF = {'?', 'tbd', 'todo', 'thiswork', 'computed', 'cigale', 'cigalefit',
           'ned', 'tns', 'photoz'}
ATEL = {'ravi2023c', 'mckinven2022', 'wang2025b', 'tian2025', 'gordon2026',
        'zhou2026', 'kahinga2026', 'nicastro2026', 'uttarkar2026'}
NOTES = {
    'niu2021': 'Probably the same paper as Niu2022 (preprint vs Nature year; both only on 20190520B in the repo); not merged, not reviewed',
    'niu2022': 'See Niu2021',
    'ibik2024b': 'arXiv:2409.11533 according to prompts/add_frbs.md; possibly the sheet\'s Ibik2024a (reviewers: no repo match); not merged',
    'ibik2024a': 'Reviewers: no repo match; possibly the repo\'s Ibik2024b; not merged',
    'leung2025b': 'ApJL 991, L25; repo codes are Leung2025b_CIGALE and Leung2025b_NEDLVS (one paper, two methods)',
    'gordon2025': 'Repo also has Gordon2025_Kband (same paper and DOI, masses from the K band)',
    'michilli2023': 'Repo also has Michilli2023_SDSS (same paper and DOI)',
    'sharma2025': 'Probable typo (drag-fill) for Sharma2024',
    'sharma2026': 'Probable typo (drag-fill) for Sharma2024',
    'maarten2020': 'Named after a first name: bibcode 2020A&A...641A.119B',
    '2massxs': 'Probable typo for 2MASS-XSC',
    'regalade': 'Also spelled RAGALADE once in the sheet',
}
CODE = {'leung2025b': 'Leung2025b', 'michilli2023': 'Michilli2023'}


def key(code, side, hj=False):
    if code.strip() == '?':
        return '?'
    k = ref_key(code, side, hj)
    return KEY_FIX.get(k, k)


def kind(k):
    if k in NOT_REF or k.startswith('burst'):
        return 'not a reference'
    return 'survey/catalogue' if k in SURVEYS else 'ATel' if k in ATEL else 'paper'


def references_tab():
    path = os.path.join(SHEET_DIR, 'FRB Hosts - References.csv')
    return [r for r in csv.DictReader(open(path, encoding='utf-8-sig'))
            if (r['Ref_code'] or '').strip()]


def catalogue():
    P = defaultdict(lambda: dict(scodes=Counter(), rcodes=Counter(), doi='',
                                 link='', title='', tab=False, su=defaultdict(set),
                                 ru=defaultdict(int), jv=0, sf=set(), rf=set()))
    # --- sheet
    for T in load_sheet():
        for n, row in T.items():
            for col, v in row.items():
                if col.startswith('ref_'):
                    for c in split_refs(v):
                        p = P[key(c, 'sheet')]
                        p['scodes'][c] += 1
                        p['su'][col].add(n)
                        p['sf'].add(n)
    for r in references_tab():
        c = r['Ref_code'].strip()
        p = P[key(c, 'sheet')]
        p['scodes'][c] += 0
        p['tab'] = True
        p['link'] = p['link'] or r['Ref_link'].strip()
        p['title'] = p['title'] or r['Ref_comments'].strip()
    # --- repo
    hosts, base = load_repo()
    for n, r in base.items():
        for c in split_refs(r['refs']):
            p = P[key(c, 'repo')]
            p['rcodes'][c] += 1000          # preferred spelling
            p['ru']['FRBs_base.refs'] += 1
            p['rf'].add(n)
    lines = [l for l in open(REPO + '/frb/data/Galaxies/Literature/all_refs.csv')
             if not l.startswith('#')]
    for r in csv.DictReader(lines):
        p = P[key(r['Reference'], 'repo')]
        p['rcodes'][r['Reference']] += 1000
        p['ru']['all_refs.csv'] += 1
        p['doi'] = p['doi'] or r['DOI'].strip()
    for n, r in hosts.items():
        for c in split_refs(r['References']):
            p = P[key(c, 'repo')]
            p['rcodes'][c] += 1
            p['ru']['public_hosts.References'] += 1
            p['rf'].add(n)
        for sec, d in (host_json(n) or {}).items():
            if not isinstance(d, dict):
                continue
            seen = set()
            for k, v in d.items():
                if k.endswith('_ref') and v:
                    for c in split_refs(str(v)):
                        kk = key(c, 'repo', True)
                        P[kk]['jv'] += 1
                        P[kk]['rf'].add(n)
                        seen.add(kk)
            for kk in seen:                 # hosts, not values
                P[kk]['ru']['host JSON ' + sec] += 1
    # --- assemble
    out = []
    for k, p in P.items():
        s = p['scodes'].most_common(1)[0][0] if p['scodes'] else ''
        r = p['rcodes'].most_common(1)[0][0] if p['rcodes'] else ''
        r = CODE.get(k, r) if r else ''
        kd = kind(k)
        out.append(dict(
            key=k, sheet_code=s, repo_code=r, doi=p['doi'], ads_link=p['link'],
            title=p['title'], kind=kd, in_references_tab=p['tab'],
            sheet_uses={c: len(x) for c, x in sorted(p['su'].items())},
            repo_uses=dict(sorted(p['ru'].items())),
            sheet_frbs=sorted(p['sf']), repo_frbs=sorted(p['rf']),
            # capitalised: some repo codes exist only in lower case (gordon2024)
            pdf=(s or r)[:1].upper() + (s or r)[1:] + '.pdf' if kd in ('paper', 'ATel') else '',
            # extras
            sheet_codes=sorted(p['scodes']), repo_codes=sorted(p['rcodes']),
            repo_json_values=p['jv'], note=NOTES.get(k, '')))
    out.sort(key=lambda d: (-total(d), d['key']))
    return out


def total(d):
    return sum(d['sheet_uses'].values()) + sum(d['repo_uses'].values())


if __name__ == '__main__':
    C = catalogue()
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(C, open(os.path.join(here, 'papers.json'), 'w'), indent=1)
    print('%-22s %-22s %-17s %5s %5s %3s %-30s %s' % (
        'sheet', 'repo', 'kind', 'sheet', 'repo', 'tab', 'doi', 'link'))
    for d in C:
        print('%-22s %-22s %-17s %5d %5d %3s %-30s %s' % (
            d['sheet_code'], d['repo_code'], d['kind'], sum(d['sheet_uses'].values()),
            sum(d['repo_uses'].values()), 'y' if d['in_references_tab'] else '-',
            d['doi'], d['ads_link']))
