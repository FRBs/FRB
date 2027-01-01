"""Task A: host derived quantities, sheet (Hosts_derived_parameters) vs repo host JSON."""
import csv, json, math, os, collections
import common as C

HERE = os.path.dirname(os.path.abspath(__file__))
LIT = C.REPO + '/frb/data/Galaxies/Literature/'
NOT_PAPER = ('?', 'cigale', 'this_work', 'this work', 'tbd')
# quantity: sheet value, sheet err, sheet ref, repo key, tolerance key, relative?, log10?
Q = collections.OrderedDict([
    ('logMstar', ('logMstar', 'err_logMstar', 'ref_Mstar', 'Mstar', 'logm', False, True)),
    ('SFR_SED', ('SFR-SED', 'err_SFR-SED', 'ref_SFR-SED', 'SFR_SED', 'sfr_sed', True, False)),
    ('SFR_nebular', ('SFR_Nebular', 'err_SFR_Nebular', 'ref_SFR_Nebular', 'SFR_nebular', 'sfr_neb', True, False)),
    ('logZ_gas', ('Z-gas_emiss', 'err_Z-gas', 'ref_Z-gas', 'Z_gas', 'logz', False, True)),
])
# Hand diagnoses of 'differ' rows: id -> (cause, evidence)
MANUAL = {}
try:
    from derived_manual import MANUAL
except ImportError:
    pass


def dl_mpc(z, H0=67.66, Om=0.30966):
    """Planck18 luminosity distance (flat LCDM, neutrinos/radiation ignored)."""
    n = 2000
    f = lambda x: 1 / math.sqrt(Om * (1 + x) ** 3 + 1 - Om)
    s = sum((1 if i in (0, n) else 4 if i % 2 else 2) * f(z * i / n) for i in range(n + 1))
    return (1 + z) * 299792.458 / H0 * s * z / n / 3


def sfr_ha(flux, z):
    """Halpha SFR as in frb/galaxies/nebular.py (K98 x 0.63), no dust correction."""
    return 0.63 * 7.9e-42 * flux * 4 * math.pi * (dl_mpc(z) * 3.0857e24) ** 2


def sharma_orig():
    """Sharma2024 table kept in the repo: {FRB: row}. logMstar is that of
    sharma2024_derived.csv, which has the published value of all 30 hosts; two
    rows of sharma2024_orig.csv are from older fits (QP51)."""
    out = {r['FRB_TNS_name'].replace('FRB', '').strip(): r
           for r in csv.DictReader(open(LIT + 'sharma2024_orig.csv', encoding='utf-8-sig'))}
    for r in csv.DictReader(open(LIT + 'sharma2024_derived.csv', encoding='utf-8-sig')):
        out[r['Name'][2:].strip()]['logMstar'] = '%.4f' % math.log10(float(r['Mstar']))
    return out


def same_paper(sr, rr):
    """True if any sheet ref is the repo ref; None if a side has no paper."""
    s = [C.ref_key(x, 'sheet') for x in C.split_refs(sr) if x.lower() not in NOT_PAPER]
    if not s or not rr or rr.startswith('computed'):
        return None
    base = rr
    for suf in ('_CIGALE', '_NEDLVS', '_SDSS', '_Kband'):   # method suffix on a repo code
        base = base.replace(suf, '')
    return C.ref_key(base, 'repo', host_json=True) in s


def repo_side(d, key, log):
    """value, error string, flag, ref"""
    v = d.get(key)
    if v is None or v in (-999.0, 999.0, -99.0) or (log and v <= 0):
        return None
    flag, parts = '', []
    e, lo, up = (d.get(key + s) for s in ('_err', '_loerr', '_uperr'))
    for x in (e, lo, up):
        if x == -998: flag = 'lower limit'
        elif x == 999: flag = 'upper limit'
    ok = lambda x: x is not None and abs(x) not in (998, 999)
    if ok(lo) and ok(up):
        if log:
            err = '-%s/+%.3f' % ('%.3f' % -math.log10(1 - lo / v) if lo < v else 'inf', math.log10(1 + up / v))
        else:
            err = '-%.4g/+%.4g' % (lo, up)
    elif ok(e):
        err = '%.3f' % (e / v / math.log(10)) if log else '%.4g' % e
    else:
        err = ''
    ref = d.get(key + '_ref') or ('computed (repo CIGALE)' if key == 'Mstar' else 'computed (repo)')
    return (math.log10(v) if log else v), err, flag, ref


def records():
    H, F, D = C.load_sheet()
    sh = sharma_orig()
    out = []
    for n in C.shared_frbs():
        j = C.host_json(n) or {}
        d = j.get('derived', {})
        z = j.get('redshift', {}).get('z')
        x = D.get(n, {})
        for q, (sv, se, sr, rk, tk, rel, log) in Q.items():
            raw = x.get(sv, '')
            s = C.num(raw)
            r = repo_side(d, rk, log)
            if s is None and r is None:
                continue
            sref = x.get(sr, '')
            tol = C.TOL[tk]
            ev = []
            if s is not None:
                bad = [y for y in C.split_refs(sref) if y.lower() in NOT_PAPER]
                if bad: ev.append("sheet ref '%s' is not a paper" % sref)
                if not sref: ev.append('sheet gives no reference')
            if q == 'SFR_nebular' and r:
                if r[3] == 'computed (repo)':
                    nl = j.get('neb_lines', {})
                    line = 'Halpha' if 'Halpha' in nl else 'Hbeta'
                    ev.append('repo computed from %s, %s' % (line, 'dust-corrected (AV_nebular=%.2f)' % d['AV_nebular']
                              if 'AV_nebular' in d else 'not dust-corrected'))
                    if 'Halpha' in nl and nl['Halpha'] > 0:
                        ev.append('uncorrected Halpha SFR %.3g' % sfr_ha(nl['Halpha'], z))
                else:
                    ev.append('repo value from literature table' +
                              (', AV_nebular=%.2f present' % d['AV_nebular'] if 'AV_nebular' in d else ', AV_nebular absent'))
            if r and r[2]: ev.append('repo flags a ' + r[2])
            kw = dict(sheet_value=raw if s is not None else '', sheet_ref=sref if s is not None else '',
                      repo_value='%.4g' % r[0] if r and not log else '%.3f' % r[0] if r else '',
                      repo_ref=r[3] if r else '', repo_source='derived/' + rk if r else '',
                      tolerance='%g%%' % (100 * tol) if rel else '%g dex' % tol)
            serr = x.get(se, '')
            if s is not None and C.num(serr) == 0:
                ev.append('sheet error is 0')
            # sheet flag: 0 = measurement, 1 = upper limit, 2 = dust-corrected (mapping file); 3 is
            # undefined there, but both rows with 3 are lower limits
            if q == 'SFR_nebular' and s is not None:
                fg = x.get('SFR-Neb_UL-Dust', '')
                kw['sheet_flag'] = {'0': 'measurement', '1': 'upper limit', '2': 'dust-corrected',
                                    '3': 'lower limit (inferred)'}.get(fg, '')
                if fg in '123' and fg: ev.append('sheet flag SFR-Neb_UL-Dust=%s: %s' % (fg, kw['sheet_flag']))
            if s is None or r is None:
                st = 'repo_only' if s is None else 'sheet_only'
                kw['err'] = r[1] if s is None else ('' if C.num(serr) is None else serr)
                if s is not None:
                    if not kw['err']: ev.append('sheet gives no error')
                    if n in sh and q == 'logMstar':
                        p = float(sh[n]['logMstar'])
                        kw['sharma2024_logMstar'] = p
                        kw['sharma2024_match'] = abs(p - s) <= 0.0101
                        ev.append('repo has only Mtotal (log %.3f); sharma2024_derived.csv logMstar=%.3f'
                                  % (math.log10(d['Mtotal']), p) if 'Mtotal' in d else 'sharma2024_derived.csv logMstar=%.3f' % p)
                    if q == 'SFR_SED' and 'SFR_photom' in d:
                        ev.append('repo has derived/SFR_photom=%.4g (%s)' % (d['SFR_photom'], d.get('SFR_photom_ref', 'repo CIGALE')))
                    if q == 'SFR_SED' and 'SFR_radio' in d:
                        ev.append('repo has derived/SFR_radio=%.4g (%s)' % (d['SFR_radio'], d.get('SFR_radio_ref', 'no reference')))
                out.append(C.rec(n, q, 'derived', st, evidence='; '.join(ev), same_paper=None, **kw))
                continue
            diff = s - r[0]
            meas = abs(diff) / abs(r[0]) if rel else abs(diff)
            kw['difference'] = '%+.1f%%' % (100 * diff / r[0]) if rel else '%+.3f dex' % diff
            sp = same_paper(sref, r[3])
            kw['err_sheet'], kw['err_repo'] = serr, r[1]
            if meas <= tol + 1e-9:
                out.append(C.rec(n, q, 'derived', 'agree', evidence='; '.join(ev), same_paper=sp, **kw))
                continue
            if log and rk == 'Mstar' and 'Mtotal' in d:
                ev.append('log Mtotal=%.3f' % math.log10(d['Mtotal']))
            if abs(round(r[0], C.ndec(raw)) - s) < 1e-9: cause = 'precision'
            elif sp is False: cause = 'different paper'
            else: cause = 'unknown'
            if '%s:%s' % (n, q) in MANUAL:
                cause, m = MANUAL['%s:%s' % (n, q)]
                ev = [m]
            out.append(C.rec(n, q, 'derived', 'differ', cause=cause, evidence='; '.join(ev), same_paper=sp, **kw))
    return out


if __name__ == '__main__':
    R = records()
    json.dump(R, open(os.path.join(HERE, 'derived_records.json'), 'w'), indent=1)
    c = collections.Counter((r['quantity'], r['status']) for r in R)
    S = ['agree', 'differ', 'sheet_only', 'repo_only']
    print('%-12s' % '' + ''.join('%11s' % s for s in S))
    for q in Q:
        print('%-12s' % q + ''.join('%11d' % c[q, s] for s in S))
