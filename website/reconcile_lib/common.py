"""Shared loaders and helpers for the sheet-vs-repo comparison.

Read-only: nothing here writes to the repo or to the sheet export.
Run from anywhere; paths are absolute.
"""
import csv, glob, json, math, os, re

# Repo root = two levels above this file (website/reconcile_lib/common.py)
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
# Folder with the CSV export of the four sheet tabs; override with $FRB_SHEET_DIR
SHEET_DIR = os.environ.get('FRB_SHEET_DIR') or os.path.expanduser(
    '~/Astronomy/FRB/website/2026Dec28')
SENTINELS = (999.0, 99.0, -99.0, -999.0, -1.0)

# Tolerances agreed with the user (Q&A/Comparison)
TOL = dict(pos=0.1, ebv=0.01, z=1e-4, p_host=0.01, reff=0.05, line=0.10,
           ell_ab=0.015, ell_pa=0.5, dm=0.5, rm=0.5, logm=0.05, sfr_sed=0.05,
           sfr_neb=0.10, logz=0.05, offset=0.1)


# ---------------------------------------------------------------- sheet
def read_tab(tab):
    """Return {FRB: {column: raw string}} for one tab of the sheet export.
    Row 1 = header, row 2 = units, then one row per FRB. Headers are stripped
    (the sheet has 'err_SFR-SED ' with a trailing space)."""
    path = os.path.join(SHEET_DIR, 'FRB Hosts - %s.csv' % tab)
    rows = list(csv.reader(open(path, encoding='utf-8-sig')))
    hdr = [c.strip() for c in rows[0]]
    out = {}
    for r in rows[2:]:
        if r and r[0].strip():
            out[r[0].strip()] = dict(zip(hdr, [v.strip() for v in r]))
    return out


def load_sheet():
    H = read_tab('FRBhosts')
    F = read_tab('FRB_observed_parameters')
    D = read_tab('Hosts_derived_parameters')
    # The FRB tab calls 20261031A "20261031B" (known sheet inconsistency)
    if '20261031B' in F and '20261031A' not in F:
        F['20261031A'] = F.pop('20261031B')
    return H, F, D


def num(v):
    """Sheet string -> float, or None for blank, '?', text and the sentinels
    999, 99, -99, -999, -1 (all mean 'no value')."""
    try:
        x = float(str(v).strip())
    except (TypeError, ValueError):
        return None
    if math.isnan(x) or x in SENTINELS:
        return None
    return x


def ndec(s):
    """Number of decimals in a numeric string."""
    s = str(s).strip()
    return len(s.split('.')[1]) if '.' in s else 0


# ---------------------------------------------------------------- repo
def load_repo():
    """hosts: {FRB: row of public_hosts.csv}; base: {FRB: row of FRBs_base.csv}
    (keys without the 'FRB' prefix, e.g. '20121102A')."""
    hosts = {x['FRB']: x for x in csv.DictReader(
        open(REPO + '/frb/data/Galaxies/public_hosts.csv'))}
    base = {x['Name'][3:]: x for x in csv.DictReader(
        open(REPO + '/frb/data/FRBs/FRBs_base.csv'))}
    return hosts, base


def host_json(n):
    f = glob.glob(REPO + '/frb/data/Galaxies/%s/FRB%s_host.json' % (n, n))
    return json.load(open(f[0])) if f else None


def frb_json(n):
    f = REPO + '/frb/data/FRBs/FRB%s.json' % n
    return json.load(open(f)) if os.path.exists(f) else None


def parse_coord(c):
    """'05h31m58.686s +33d08m52.433s' -> (ra_deg, dec_deg, ra_half_last_digit
    in arcsec of RA, dec_half_last_digit in arcsec)."""
    m = re.match(r'\s*(\d+)h(\d+)m([\d.]+)s\s+([+-]?)(\d+)d(\d+)m([\d.]+)s', c)
    if not m:
        return None
    h, mi, s, sg, d, dm, ds = m.groups()
    ra = 15 * (int(h) + int(mi) / 60 + float(s) / 3600)
    dec = (int(d) + int(dm) / 60 + float(ds) / 3600) * (-1 if sg == '-' else 1)
    return ra, dec, 15 * 0.5 * 10 ** -ndec(s), 0.5 * 10 ** -ndec(ds)


def sep_arcsec(a1, d1, a2, d2):
    """Small-angle separation in arcsec (inputs in degrees)."""
    return 3600 * math.hypot((a1 - a2) * math.cos(math.radians(d1)), d1 - d2)


def host_position(n, H, hosts):
    """Compare the sheet host position (RA_deg, Dec_deg) with the repo's
    public_hosts.csv Coord. Returns dict or None when a side is missing.
    'allow' = separation that the rounding of both coordinates can explain."""
    sr, sd = num(H[n]['RA_deg']), num(H[n]['Dec_deg'])
    pc = parse_coord(hosts[n]['Coord'])
    if sr is None or sd is None or pc is None:
        return None
    rr, rd, pr, pd = pc
    cd = math.cos(math.radians(sd))
    allow = math.hypot((1800 * 10 ** -ndec(H[n]['RA_deg']) + pr) * cd,
                       1800 * 10 ** -ndec(H[n]['Dec_deg']) + pd)
    return dict(sheet=(sr, sd), repo=(rr, rd), sep=sep_arcsec(sr, sd, rr, rd),
                allow=allow, repo_str=hosts[n]['Coord'])


def frb_position(n, F, base):
    """Same for the FRB position: sheet FRB_RA_deg/FRB_Dec_deg against
    FRBs_base.csv ra/dec."""
    sr, sd = num(F[n]['FRB_RA_deg']), num(F[n]['FRB_Dec_deg'])
    try:
        rr, rd = float(base[n]['ra']), float(base[n]['dec'])
    except (KeyError, ValueError):
        return None
    if sr is None or sd is None:
        return None
    cd = math.cos(math.radians(sd))
    allow = math.hypot(
        (1800 * 10 ** -ndec(F[n]['FRB_RA_deg']) + 1800 * 10 ** -ndec(base[n]['ra'])) * cd,
        1800 * 10 ** -ndec(F[n]['FRB_Dec_deg']) + 1800 * 10 ** -ndec(base[n]['dec']))
    return dict(sheet=(sr, sd), repo=(rr, rd), sep=sep_arcsec(sr, sd, rr, rd),
                allow=allow)


# ---------------------------------------------------------------- references
# Old repo codes that still sit in the FRB/host JSONs (the CSVs are renamed).
REPO_OLD = {
    'Shannon2024': 'Shannon2025', 'Sharma24': 'Sharma2024',
    'Sherman23': 'Sherman2024', 'Sherman24': 'Sherman2024',
    'Connor24': 'Connor2025', 'Law2023': 'Law2024',
    'Bhandari2021': 'Bhandari2022', 'Muller2025': 'Muller2026',
    'Muller26': 'Muller2026', 'Muller25': 'Muller2026', 'Eftekhari2024': 'Eftekhari2025',
    'Moroianu2025': 'Moroianu2026', 'Ibik2024a': 'Ibik2024',
    'Kirsten2021': 'Kirsten2022', 'Shah2024': 'Shah2025',
    'PastorMarazuela2025b': 'Tian2025b', 'Ng2024': 'Ng2025',
    'Cassanelli2023': 'Cassanelli2024', 'Niu2021': 'Niu2022',
    'Kumar2021': 'Kumar2022', 'Ravi2023': 'Ravi2025', 'Li2025': 'Li2026',
    'MacQuart2020': 'Macquart2020', 'Springbob2005': 'Springob2005',
}
# Old codes whose meaning depends on where they are found in a host JSON
REPO_OLD_HOSTJSON = {'Ravi2023': 'Ravi2023b', 'Hewitt2024': 'Hewitt2024b'}
# Current repo code -> sheet code, for the pairs that were not renamed (QL18)
REPO_TO_SHEET = {
    'Bhandari2020': 'Bhandari2020a', 'Bhardwaj2021': 'Bhardwaj2021a',
    'Bhardwaj2024': 'Bhardwaj2024a', 'Ravi2025': 'Ravi2023a',
    'LeeWaddell2023': 'Lee-Waddell2023',
    'PastorMarazuela2025': 'Pastor-Marazuela2026', 'Caleb2026': 'Caleb2025',
    'Leung+2025': 'CHIME2025', 'Leung2025': 'CHIME2025',
    'CHIME2023': 'Chime2023', 'Ng2025': 'Ng2024',
    'Abbott2025': 'Cook2025', 'Rao2027': 'Rao2026',
    'Cassanelli2024': 'Cassanelli2023', 'Li2026': 'Li2025',
    'Springob2005': 'Springbob2005',
}
SHEET_FIX = {'RAGALADE': 'REGALADE'}


def _norm(c):
    return re.sub(r'[^a-z0-9+]', '', c.lower())


_R2S = {_norm(k): v for k, v in REPO_TO_SHEET.items()}


def ref_key(code, side, host_json=False):
    """Canonical key so that a sheet code and a repo code for the same paper
    compare equal. side = 'sheet' or 'repo'. host_json=True when the repo code
    was read from a host JSON (old codes 'Ravi2023', 'Hewitt2024' there mean
    Ravi2023b, Hewitt2024b). Case and hyphens are ignored."""
    c = (code or '').strip()
    if not c:
        return ''
    if side == 'sheet':
        return _norm(SHEET_FIX.get(c, c))
    if host_json and c in REPO_OLD_HOSTJSON:
        c = REPO_OLD_HOSTJSON[c]
    c = REPO_OLD.get(c, c)
    k = _norm(c)
    return _norm(_R2S[k]) if k in _R2S else k


def split_refs(s):
    """'A2020, B2021' or 'A2020;B2021' or 'A2020/B2021' -> ['A2020','B2021']"""
    return [x.strip() for x in re.split(r'[,;/]', s or '') if x.strip()]


# ---------------------------------------------------------------- records
def rec(FRB, quantity, group, status, sheet_value='', sheet_ref='',
        repo_value='', repo_ref='', repo_source='', difference='',
        tolerance='', cause='', evidence='', **extra):
    """One comparison record.
    status: 'agree' | 'differ' | 'sheet_only' | 'repo_only'
    group:  'host' | 'FRB' | 'derived'
    cause (only for 'differ'): 'precision' | 'convention' | 'follows <id>' |
        'different paper' | 'different measurement' | 'possible typo' | 'unknown'
    evidence: one short sentence saying what in the data supports the cause.
    Values are in the repo's units; id = '<FRB>:<quantity>'."""
    d = dict(id='%s:%s' % (FRB, quantity), FRB=FRB, quantity=quantity,
             group=group, status=status, sheet_value=sheet_value,
             sheet_ref=sheet_ref, repo_value=repo_value, repo_ref=repo_ref,
             repo_source=repo_source, difference=difference,
             tolerance=tolerance, cause=cause, evidence=evidence)
    d.update(extra)
    return d


def shared_frbs():
    H, F, D = load_sheet()
    hosts, base = load_repo()
    return sorted(set(hosts) & set(H))


if __name__ == '__main__':
    H, F, D = load_sheet()
    hosts, base = load_repo()
    print(len(H), len(F), len(D), len(hosts), len(base), len(shared_frbs()))
