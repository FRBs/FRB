"""Host observed quantities: sheet tab FRBhosts vs repo. See records(), passthrough()."""
import csv, json, math, os, re, sys
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C
from common import num, ndec, rec, ref_key, split_refs, sep_arcsec, TOL

EPS = 1e-9
PH, HJ = 'public_hosts.csv:', 'host JSON '
LINES = [('OII', '[OII] 3726+3729', 3728.), ('Hbeta', 'Hbeta', 4862.7),
         ('OIII4959', '[OIII] 4959', 4960.3), ('OIII5007', '[OIII] 5007', 5008.2),
         ('NII6549', '[NII] 6548', 6549.9), ('Halpha', 'Halpha', 6564.6),
         ('NII6583', '[NII] 6584', 6585.3), ('SII6717', '[SII] 6716', 6718.3),
         ('SII6731', '[SII] 6731', 6732.7)]


def ccm(lam):
    """A(lambda)/A(V), Cardelli, Clayton & Mathis 1989, R_V=3.1; lam in Angstrom."""
    x = 1e4 / lam
    if x < 1.1:
        a, b = 0.574 * x**1.61, -0.527 * x**1.61
    else:
        y = x - 1.82
        a = sum(c * y**i for i, c in enumerate(
            (1, .17699, -.50447, -.02427, .72085, .01979, -.77530, .32999)))
        b = sum(c * y**i for i, c in enumerate(
            (0, 1.41338, 2.28305, 1.07233, -5.38434, -.62251, 5.30260, -2.09002)))
    return a + b / 3.1


def sexa(ra, dec):
    """'hh:mm:ss.s', '+dd:mm:ss.s' -> degrees, or None."""
    try:
        h = [float(t) for t in ra.split(':')]
        s = dec.replace('\u2212', '-')
        d = [abs(float(t)) for t in s.split(':')]
        return (15 * (h[0] + h[1] / 60 + h[2] / 3600),
                (d[0] + d[1] / 60 + d[2] / 3600) * (-1 if s.startswith('-') else 1))
    except (ValueError, IndexError):
        return None


def galid_pos(g):
    """Position encoded in a 'Jhhmmss.ss+ddmmss.s' name, or None."""
    m = re.search(r'J(\d\d)(\d\d)(\d\d\.\d+)([+-])(\d\d)(\d\d)(\d\d\.?\d*)', g.replace(' ', ''))
    if not m:
        return None
    h, mi, s, sg, d, dm, ds = m.groups()
    return (15 * (int(h) + int(mi) / 60 + float(s) / 3600),
            (int(d) + int(dm) / 60 + float(ds) / 3600) * (-1 if sg == '-' else 1))


def same(sref, rrefs, hj=False):
    ks = ref_key(sref, 'sheet')
    kr = {ref_key(x, 'repo', host_json=hj) for x in split_refs(rrefs)} - {''}
    return None if not ks or not kr else ks in kr


def fin(cause, sp):
    return 'different paper' if cause == 'unknown' and sp is False else cause


def allow(ra, dec, rab, decb, sx_ra='', sx_dec=''):
    """Separation that rounding can explain. Unlike common.py's 'allow', RA and Dec
    are assumed to be given to the same number of decimals, because the sheet export
    and FRBs_base.csv drop trailing zeros ('347.27' is 347.27000). When the sheet's
    sexagesimal is coarser than its degrees, that rounding is used. rab/decb: repo
    strings in degrees, or the two half-digits (arcsec) of a sexagesimal Coord."""
    cd = math.cos(math.radians(float(dec)))
    half = 1800 * 10.0**-max(ndec(ra), ndec(dec))
    hr = max(half, 7.5 * 10.0**-ndec(sx_ra)) if sx_ra else half
    hd = max(half, 0.5 * 10.0**-ndec(sx_dec)) if sx_dec else half
    if isinstance(rab, str):
        rab = decb = 1800 * 10.0**-max(ndec(rab), ndec(decb))
    return math.hypot((hr + rab) * cd, hd + decb)


# ---- host positions beyond 0.5": diagnosis made by hand from the files; the
# numbers are computed in records() and appended.
POS = {
 '20171020A': ('unknown', 'both sides cite Mahony2018 but give different centres of ESO 601-G036; repo = mahony2018_derived.csv'),
 '20180301A': ('different measurement', 'sheet matches the Pan-STARRS name in GalID (PSO J093.2268+04.6703), repo = the Bhandari2022 table position'),
 '20181030A': ('different paper', 'extended galaxy NGC 3252; repo = Bhardwaj2021b table; sheet cites Ibik2024a'),
 '20200120E': ('different paper', 'centre of M81 (sheet semi-major axis 811"): SGA2020 against Bhardwaj2021 table'),
 '20210410D': ('possible typo', 'sheet RAJ2000s (21:44:19.4), RA_deg and GalID disagree with each other; GalID J214420.69-791904.8 equals the repo position; sheet RA_deg/Dec_deg is within 0.35" of the FRB position'),
 '20210912A': ('possible typo', 'sheet Dec_deg (-30.403333) disagrees with its DEJ2000s (-30:24:20.1 = -30.405583); the sexagesimal is the FRB position copied and is 0.6" from the repo host'),
 '20211203C': ('different paper', 'sheet = Shannon2025 position (0.06" from shannon2025_photom.csv), repo = gordon2023 position'),
 '20220204A': ('possible typo', 'sheet host position is identical to the FRB position on both sides, so the FRB position was entered as the host; repo = Sharma2024 table'),
 '20220208A': ('possible typo', 'sheet Dec_deg (70.05067) disagrees with its DEJ2000s (+70:02:31.20 = 70.042); the sexagesimal equals the repo'),
 '20220319D': ('different paper', 'sheet cites Law2024, repo = Sharma2024 table'),
 '20220610A': ('different measurement', 'sheet = position of the burst in Ryder2023; repo = component G1 of Gordon2024 (HST)'),
 '20221022A': ('different measurement', 'McKinven2025 prints no host position; repo = centre measured on Pan-STARRS images with the star TYC 4624-565-1 masked'),
 '20230718A': ('different paper', 'sheet = AllWISE source position (its GalID), repo cites Shannon2025'),
 '20231229A': ('unknown', 'extended galaxy UGC 1234 (sheet semi-axes 25" x 13"); both sides cite CHIME2025 = Leung2025; repo position = leung2025b_cigale_derived.csv'),
 '20240312D': ('different paper', 'sheet = Legacy Survey position, repo cites Gordon2025'),
 '20240318A': ('possible typo', 'sheet RA_deg/Dec_deg disagree with its sexagesimal, which equals the repo; both cite Gordon2025'),
 '20250613A': ('different paper', 'sheet = DES catalogue name position, cited as Wang2025b; repo = Dial2026 table'),
}
P_NOTE = {
 '20190110C': ('convention', 'Ibik2024 gives PATH for two priors: P(U)=0 -> 0.918 (sheet), P(U)=0.1 -> 0.779 (repo, chosen in prompts/add_frbs.md Q3)'),
 '20200223B': ('convention', 'Ibik2024 gives PATH for two priors: P(U)=0 -> 0.994 (sheet has 0.990), P(U)=0.1 -> 0.899 (repo, chosen in prompts/add_frbs.md Q3)'),
}


def path_tables():
    out = {}
    for f in ('scale0.5.csv', 'scale0.5PU0.05.csv', 'adopted.csv'):
        for r in csv.DictReader(open(C.REPO + '/frb/data/Galaxies/PATH/' + f)):
            out.setdefault(r['FRB'][3:], []).append((f, float(r['P_Ox'])))
    return out


def records():
    H, F, D = C.load_sheet()
    hosts, base = C.load_repo()
    paths = path_tables()
    R = []
    for n in C.shared_frbs():
        h, ph, b = H[n], hosts[n], base.get(n, {})
        j = C.host_json(n) or {}
        rrefs = ph['References']

        def simple(q, sv, rv, src, sref, rref, diff, ok, tol, why, hj=False, maps=False, **ex):
            """sv/rv: display values or None. diff: number. ok: within tolerance.
            why: () -> (cause, evidence) called for differ only."""
            if sv is None and rv is None:
                return
            sp = same(sref, rref, hj) if sv is not None and rv is not None and not maps else None
            st = ('repo_only' if sv is None else 'sheet_only' if rv is None
                  else 'agree' if ok else 'differ')
            cause, ev = why() if st == 'differ' else ('', '')
            two = sv is not None and rv is not None
            R.append(rec(n, q, 'host', st, '' if sv is None else sv,
                         sref if sv is not None else '', '' if rv is None else rv,
                         rref if rv is not None else '', src if rv is not None else '',
                         diff if two else '', tol, fin(cause, sp), ev, same_paper=sp, **ex))

        # 1. position -------------------------------------------------------
        p = C.host_position(n, H, hosts)
        q = C.frb_position(n, F, base)
        pdiff = False
        if q:
            q['allow'] = allow(F[n]['FRB_RA_deg'], F[n]['FRB_Dec_deg'], b['ra'], b['dec'])
        if p:
            pc = C.parse_coord(ph['Coord'])
            # sexagesimal used only when it describes the same position as the degrees
            sx0 = sexa(h['RAJ2000s'], h['DEJ2000s'])
            ok = sx0 and sep_arcsec(*sx0, *p['sheet']) < 0.1
            p['allow'] = allow(h['RA_deg'], h['Dec_deg'], pc[2], pc[3],
                               *((h['RAJ2000s'], h['DEJ2000s']) if ok else ('', '')))
            s, r = p['sheet'], p['repo']
            c0 = C.host_position(n, H, hosts)['allow']
            if p['sep'] <= c0 and sx0 and sep_arcsec(*sx0, *r) < 0.02:
                p['allow'] = c0     # sexagesimal equals the repo; the degrees are rounded
            js = sep_arcsec(j['ra'], j['dec'], *r) if 'ra' in j else None
            sx = sexa(h['RAJ2000s'], h['DEJ2000s'])
            num_ev = 'sep %.2f"' % p['sep']
            if sx:
                a1, a2 = sep_arcsec(*sx, *s), sep_arcsec(*sx, *r)
                if a1 > 0.3:
                    num_ev += '; sheet sexagesimal is %.2f" from its own degrees and %.2f" from the repo' % (a1, a2)
            g = galid_pos(h['GalID'])
            if g and p['sep'] > 0.5:
                num_ev += '; GalID position is %.2f" from the sheet and %.2f" from the repo' % (
                    sep_arcsec(*g, *s), sep_arcsec(*g, *r))

            def why():
                if p['sep'] <= p['allow']:
                    return 'precision', num_ev + ', rounding of the two coordinates allows %.2f"' % p['allow']
                if p['sep'] > 0.5:
                    c, e = POS.get(n, ('unknown', 'no pattern found'))
                    if q:
                        num2 = '; sheet host is %.2f" and repo host %.2f" from the repo FRB position' % (
                            sep_arcsec(*s, *q['repo']), sep_arcsec(*r, *q['repo']))
                    else:
                        num2 = ''
                    return c, e + '; ' + num_ev + num2
                return 'different measurement', num_ev + ', more than rounding allows (%.2f")' % p['allow']
            pdiff = p['sep'] > TOL['pos'] and p['sep'] > p['allow']
            simple('host_position', '%.6f %.6f' % s, '%.6f %.6f' % r, PH + 'Coord',
                   h['ref_coords'], ph['Coord_ref'] or rrefs, round(p['sep'], 3), p['sep'] <= TOL['pos'],
                   '0.1 arcsec', why, repo_coord=ph['Coord'],
                   json_sep=None if js is None else round(js, 3))
        else:
            sr = num(h['RA_deg']); pc = C.parse_coord(ph['Coord'])
            simple('host_position', None if sr is None else h['RA_deg'] + ' ' + h['Dec_deg'],
                   None if pc is None else '%.6f %.6f' % pc[:2], PH + 'Coord',
                   h['ref_coords'], ph['Coord_ref'] or rrefs, '', False, '0.1 arcsec', lambda: ('unknown', ''))

        # 2. E(B-V) ----------------------------------------------------------
        sv, rv = num(h['E_B-V']), num(j.get('photom', {}).get('EBV'))

        def why():
            t = 'ratio sheet/repo %.3f' % (sv / rv)
            if abs(sv / rv - 1 / 0.86) < 0.01:
                return 'convention', t + ' = 1/0.86, the SFD98 to Schlafly & Finkbeiner 2011 factor: the sheet looks like SFD98'
            if abs(sv / rv - 1) < 0.05:
                return 'unknown', t + ': only %.1f%% at high reddening; the repo uses the IRSA region mean, the sheet may use the value at the pixel (not verified)' % abs(100 * (sv / rv - 1))
            return 'unknown', t + '; positions agree to %.2f", so the position is not the reason' % p['sep']
        simple('E(B-V)', sv, rv, HJ + 'photom/EBV (IRSA, at repo position)', 'Schlafly2011',
               'IRSA (SandF)', '' if None in (sv, rv) else round(sv - rv, 4),
               None not in (sv, rv) and abs(sv - rv) <= TOL['ebv'] + EPS, '0.01', why, maps=True)

        # 3. z ----------------------------------------------------------------
        sz, rz = num(h['z']), num(ph['z'])
        # The reference of this value; without one, the list of the host
        zrefs = ph['z_ref'] or rrefs

        def why():
            d = abs(sz - rz)
            nd = min(ndec(h['z']), ndec(ph['z']))
            err = num(h['err_z'])
            t = '%s vs %s (sheet error %s)' % (h['z'], ph['z'], h['err_z'] or 'none')
            if d <= 0.5 * 10**-nd + EPS:
                return 'precision', t + ': equal when rounded to %d decimals' % nd
            if n == '20220717A':
                return 'possible typo', t + ': same single paper; the sheet value rounds to 0.3630, one digit from the repo 0.3633'
            if n == '20200120E':
                return 'unknown', t + ': M81; repo value corresponds to the 3.6 Mpc distance (the repo kpc scale uses it), sheet is a measured (peculiar-velocity dominated) z'
            if n == '20220610A':
                return 'different measurement', t + ': repo had 1.016 until 2026-12-23, and its reference list also has gordon2024'
            if n == '20231230D':
                return 'unknown', t + ': repo had 0.506 until 2026-12-23; its reference is now muller2026'
            sp = same(h['ref_z'], zrefs)
            if sp and len(split_refs(zrefs)) > 1:
                return 'different measurement', t + ': the repo list has the sheet paper and others; not a rounding'
            return 'unknown', t + ': not a rounding'
        simple('z', sz, rz, PH + 'z', h['ref_z'], zrefs,
               '' if None in (sz, rz) else round(sz - rz, 6),
               None not in (sz, rz) and abs(sz - rz) <= TOL['z'] + EPS, '1e-4', why,
               sheet_err=h['err_z'])

        # 4. is_zphot ----------------------------------------------------------
        zj = j.get('redshift', {})
        rv = 'n' if num(zj.get('z_spec')) is not None else 'y' if num(zj.get('z_phot')) is not None else None
        sv = h['is_zphot'].lower() or None
        simple('is_zphot', sv, rv, HJ + 'redshift', h['ref_z'], zrefs, '', sv == rv, 'exact',
               lambda: ('unknown', ''))

        # 5. P_host -------------------------------------------------------------
        sP, rP, bP = num(h['P_host']), num(ph['P_Ox']), num(b.get('P(O|x)'))
        # The reference of this value; without one, the list of the host
        prefs = ph['P_Ox_ref'] or rrefs

        def why():
            if n in P_NOTE:
                return P_NOTE[n]
            if rP == 0:
                return 'unknown', 'repo P_Ox is exactly 0 (looks like a "not computed" placeholder, the host is used as secure)'
            hit = [f for f, v in paths.get(n, []) if abs(v - rP) < 6e-5]
            if hit:
                t = "repo value is the repo's own PATH run (PATH/%s)" % hit[0]
                if same(h['ref_P_host'], prefs):
                    return 'different measurement', t + ', sheet value is attributed to %s' % h['ref_P_host']
                return 'unknown', t + ', sheet value is from %s' % h['ref_P_host']
            return 'unknown', 'sheet from %s, repo refs %s' % (h['ref_P_host'], prefs)
        simple('P_host', sP, rP, PH + 'P_Ox', h['ref_P_host'], prefs,
               '' if None in (sP, rP) else round(sP - rP, 4),
               None not in (sP, rP) and abs(sP - rP) <= TOL['p_host'] + EPS, '0.01', why,
               base_POx='' if bP is None else bP,
               agrees_with_base=None if None in (sP, bP) else abs(sP - bP) <= TOL['p_host'] + EPS)

        # 6. offset ---------------------------------------------------------------
        so, off = num(h['calc_ang_off']), j.get('offsets', {})
        ro = num(off.get('ang_best'))
        fdiff = bool(q and q['sep'] > TOL['pos'] and q['sep'] > q['allow'])
        ps = sep_arcsec(*p['sheet'], *q['sheet']) if p and q else None
        pr = sep_arcsec(*p['repo'], *q['repo']) if p and q else None
        fs, hs = sexa(F[n]['FRB_RA'], F[n]['FRB_Dec']), sexa(h['RAJ2000s'], h['DEJ2000s'])
        px = sep_arcsec(*hs, *fs) if fs and hs else None

        def why():
            t = 'plain separations: sheet %.2f", repo %.2f"' % (ps, pr) if ps is not None else ''
            if px is not None and abs(px - so) < 0.1 and abs(ps - so) > 0.1:
                t += '; the sheet offset (%.2f") follows its sexagesimal columns (%.2f"), which disagree with its degrees' % (so, px)
            fol = ['follows %s:%s' % (n, x) for x, y in
                   (('host_position', pdiff), ('FRB_position', fdiff)) if y]
            if fol:
                return '; '.join(fol), t
            if abs(pr - ro) > 0.1:
                return 'convention', t + '; ang_best is weighted by the localisation'
            if 'sexagesimal' in t:
                return 'possible typo', t
            if p['sep'] + q['sep'] >= abs(so - ro) - 0.02:
                return 'precision', t + '; host (%.2f") and FRB (%.2f") position differences, each accepted, add up to this' % (p['sep'], q['sep'])
            return 'unknown', t
        simple('offset_ang', so, None if ro is None else round(ro, 4), HJ + 'offsets/ang_best', '_computed_', 'computed',
               '' if None in (so, ro) else round(so - ro, 3),
               None not in (so, ro) and abs(so - ro) <= TOL['offset'] + EPS, '0.1 arcsec', why)
        R[-1]['same_paper'] = None

        # 7. Reff --------------------------------------------------------------------
        m = j.get('morphology', {})
        sa, sk = num(h['Reff']), num(h['Reff_kpc'])
        ra, rk = num(m.get('reff_ang')), num(m.get('reff_kpc'))
        fa = ra / sa if sa and ra else None
        fk = rk / sk if sk and rk else None
        sc = num(off.get('physical')) and off['physical'] / off['ang_best']

        def why():
            t = 'repo/sheet ratio: ' + ', '.join('%s %.3f' % x for x in
                                                (('arcsec', fa), ('kpc', fk)) if x[1])
            if fa and fk:
                exp = sk / (sa * sc)
                if abs(fa / fk - 1) < 0.02:
                    return 'different measurement', t + ': same factor in both units, so a different size measurement (repo %s)' % ph['Galfit_filter']
                if abs(exp - 1) > 0.05:
                    t += '; the sheet pair is inconsistent: Reff x %.2f kpc/arcsec = %.2f kpc, not %.2f' % (sc, sa * sc, sk)
                    if abs(fk - 1) <= TOL['reff']:
                        return 'unknown', t + '; kpc agrees with the repo, so the sheet arcsec value is the odd one'
                    return 'unknown', t + '; the two sheet columns come from different sources'
                return 'different measurement', t + ' (repo %s)' % ph['Galfit_filter']
            return 'unknown', t
        for nm, a, r, f, k in (('Reff', sa, ra, fa, 'reff_ang'), ('Reff_kpc', sk, rk, fk, 'reff_kpc')):
            simple(nm, a, None if r is None else round(r, 4), HJ + 'morphology/' + k, '',
                   (rrefs + (' (Galfit %s)' % ph['Galfit_filter'] if ph['Galfit_filter'] else '')),
                   '' if not f else round(a - r, 4), f is not None and abs(a / r - 1) <= TOL['reff'],
                   '5%', why)

        # 8. lines -------------------------------------------------------------------
        nl = j.get('neb_lines', {})
        ebv = num(j.get('photom', {}).get('EBV'))
        if ebv is None:         # a host without photometry: take that of the sheet
            ebv = num(h['E_B-V'])
        L = []
        for s, k, lam in LINES:
            x, e = num(h[s + '_flux']), num(h['err_' + s + '_flux'])
            if x == 0 and not e:
                x = None
            if s == 'OII':
                r = nl.get('[OII] total') or nl.get('[OII] 3726', 0) + nl.get('[OII] 3729', 0) or None
                rr, re_ = None, None
            else:
                r, rr, re_ = num(nl.get(k)), nl.get(k + '_ref'), nl.get(k + '_err')
            L.append((s, k, lam, x, r, rr, re_))
        rat = [(s, r * 1e17 / x) for s, k, lam, x, r, _, _ in L if x and r]
        for s, k, lam, x, r, rr, re_ in L:
            def why():
                f = r * 1e17 / x
                t = 'repo/sheet %.3f' % f
                if ebv is None:
                    return 'unknown', t + '; no E(B-V) on either side'
                obs = lam * (1 + rz)
                e_rest = 10**(0.4 * 3.1 * ebv * ccm(lam))
                e_obs = 10**(0.4 * 3.1 * ebv * ccm(obs))
                if n == '20121102A':
                    e2 = 10**(0.4 * 2.42 * ccm(obs))
                    if abs(f / e2 - 1) <= 0.05:
                        return 'convention', (t + ': consistent with Galactic extinction (factor %.2f for A_V=2.42 at the observed wavelength %.0f A; %.2f with the current E(B-V)=%.4f); '
                               'the sheet has the published uncorrected flux' % (e2, obs, e_obs, ebv))
                    t += '; A_V=2.42 at the observed wavelength gives %.2f' % e2
                for v, w in ((e_obs, 'observed'), (e_rest, 'rest')):
                    if abs(f / v - 1) <= 0.05:
                        return 'convention', t + ': consistent with Galactic extinction (factor %.2f at E(B-V)=%.4f, %s wavelength)' % (v, ebv, w)
                t += '; Galactic extinction would give %.2f at E(B-V)=%.4f; ratios of all lines: %s, no common factor' % (
                    e_obs, ebv, ', '.join('%s %.2f' % y for y in rat))
                return 'unknown', t
            two = x is not None and r is not None
            simple('line_' + s, None if x is None else float('%.4g' % (x * 1e-17)),
                   None if r is None else float('%.4g' % r), HJ + 'neb_lines/' + k,
                   h['ref_line_flux'], rr or 'pPXF (%s)' % rrefs,
                   float('%.3g' % (x * 1e-17 - r)) if two else '',
                   two and abs(x * 1e-17 / r - 1) <= TOL['line'], '10%', why, hj=bool(rr),
                   repo_limit=bool(re_ is not None and re_ < 0),
                   ratio=round(r * 1e17 / x, 3) if two and x else None)
            if two and not rr:      # pPXF fit: compare with the host's reference list
                R[-1]['same_paper'] = same(h['ref_line_flux'], rrefs)
    return R


def passthrough():
    H, _, _ = C.load_sheet()
    return {n: {'GalID': H[n]['GalID']} for n in C.shared_frbs()}


if __name__ == '__main__':
    R = records()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'host_records.json')
    json.dump(R, open(out, 'w'), indent=1)
    c = Counter((r['quantity'], r['status']) for r in R)
    st = ('agree', 'differ', 'sheet_only', 'repo_only')
    print('%-14s' % 'quantity', *('%10s' % s for s in st), '%8s' % 'neither')
    for q in dict.fromkeys(r['quantity'] for r in R):
        v = [c[q, s] for s in st]
        print('%-14s' % q, *('%10d' % x for x in v), '%8d' % (147 - sum(v)))
