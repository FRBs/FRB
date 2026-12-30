"""FRB observed quantities: sheet FRB_observed_parameters vs FRBs_base.csv.
Read-only on the repo and the sheet. Writes frb_records.json and
frb_json_vs_base.json next to this file."""
import json, math, os
from collections import Counter
from common import (TOL, load_sheet, load_repo, shared_frbs, num, ndec, rec,
                    ref_key, split_refs, frb_position, frb_json, sep_arcsec)

SRC = 'FRBs_base.csv:'
# Same paper under two codes, not covered by common.ref_key in this tab:
# ref_key maps repo Connor2025 -> connor2024, but this tab writes Connor2025;
# sheet Niu2022 / repo Niu2021 are both cited for 20190520B (assumed same paper).
ALIAS = {'connor2024': 'connor2025', 'niu2021': 'niu2022'}


def key(c, side):
    k = ref_key(c, side)
    return ALIAS.get(k, k)


def same_paper(sheet_ref, repo_refs):
    s = {key(c, 'sheet') for c in split_refs(sheet_ref)}
    r = {key(c, 'repo') for c in split_refs(repo_refs)}
    return bool(s & r) if s and r else None


def sexa(s):
    s = s.strip().replace('\u2212', '-')
    p = [float(x) for x in s.lstrip('+-').split(':')]
    return (-1 if s.startswith('-') else 1) * (p[0] + p[1] / 60 + p[2] / 3600)


def eff_dec(s):
    """Decimals of the last sexagesimal field, trailing zeros ignored."""
    f = s.split(':')[-1]
    return len(f.split('.')[1].rstrip('0')) if '.' in f else 0


def combined(r):
    """(a, b, theta, has_sys): stat and sys added in quadrature."""
    a, b, sa, sb, t = (num(r[k]) if r[k].strip() != '' else None for k in
                       ('ee_a', 'ee_b', 'ee_a_sys', 'ee_b_sys', 'ee_theta'))
    if a is None or b is None:
        return None
    return math.hypot(a, sa or 0), math.hypot(b, sb or 0), t, sa is not None


# ------------------------------------------------------------- position
def position(n, s, r, F, base):
    p = frb_position(n, F, base)
    if p is None:
        return None
    sr, sd = p['sheet']; rr, rd = p['repo']; sep = p['sep']; tol = TOL['pos']
    same = same_paper(s['ref_FRB_coord'], r['Coord_ref'] or r['refs'])
    ell = combined(r); sa, sb = num(s['FRB_semi_a']), num(s['FRB_semi_b'])
    size = 'repo ellipse %.3g x %.3g", sheet ellipse %s x %s"' % (
        ell[0], ell[1], s['FRB_semi_a'], s['FRB_semi_b'])
    # sheet sexagesimal against the sheet decimal and against the repo
    xr, xd = 15 * sexa(s['FRB_RA']), sexa(s['FRB_Dec'])
    own = sep_arcsec(sr, sd, xr, xd); xrepo = sep_arcsec(rr, rd, xr, xd)
    status = 'agree' if sep <= tol else 'differ'
    cause = ev = ''
    if status == 'differ':
        cd = math.cos(math.radians(sd))
        # per-axis residual left after removing the rounding of the decimals
        era = max(0, abs(sr - rr) * 3600 - 1800 * (10. ** -ndec(s['FRB_RA_deg']) + 10. ** -ndec(r['ra']))) * cd
        ede = max(0, abs(sd - rd) * 3600 - 1800 * (10. ** -ndec(s['FRB_Dec_deg']) + 10. ** -ndec(r['dec'])))
        kr, kd = eff_dec(s['FRB_RA']), eff_dec(s['FRB_Dec'])
        sexround = (abs(rr / 15 - xr / 15) * 3600 <= 0.5 * 10. ** -kr * 1.001 and
                    abs(rd - xd) * 3600 <= 0.5 * 10. ** -kd * 1.001 and own <= tol)
        big = max(ell[0], sa or 0)
        if math.hypot(era, ede) <= tol:
            cause = 'precision'
            ev = 'Rounding of the decimal degrees explains the %.2f" separation (allowed %.2f").' % (sep, p['allow'])
        elif sexround:
            cause = 'precision'
            ev = ('The repo position rounded to the digits of the sheet %s %s gives the sheet value; sep %.2f", %s.'
                  % (s['FRB_RA'], s['FRB_Dec'], sep, size))
        elif own > tol and xrepo <= tol:
            cause = 'possible typo'
            ev = ('Sheet decimal degrees disagree with the sheet\'s own %s %s by %.2f"; that sexagesimal position matches the repo to %.2f"; %s.'
                  % (s['FRB_RA'], s['FRB_Dec'], own, xrepo, size))
        elif same is False:
            cause = 'different paper'
            ev = 'Sheet cites %s, not the paper of the repo value; sep %.2f" = %.2f x the larger semi-major axis; %s.' % (
                s['ref_FRB_coord'], sep, sep / big, size)
        elif sep <= big:
            cause = 'different measurement'
            ev = 'Sep %.2f" is inside the localisation (%.2f x semi-major axis); %s; both cite the same paper.' % (
                sep, sep / big, size)
        else:
            cause = 'unknown'
            ev = 'Sep %.2f" is %.1f x the semi-major axis; %s; both cite the same paper.' % (sep, sep / big, size)
    return rec(n, 'FRB_position', 'FRB', status,
               '%s %s' % (s['FRB_RA_deg'], s['FRB_Dec_deg']), s['ref_FRB_coord'],
               '%s %s' % (r['ra'], r['dec']), r['Coord_ref'] or r['refs'], SRC + 'ra,dec',
               round(sep, 3), tol, cause, ev, same_paper=same, telescope=r['telescope'],
               sheet_sexagesimal='%s %s' % (s['FRB_RA'], s['FRB_Dec']))


# ------------------------------------------------------------- ellipse
def ab_ok(sv, rv, ss, rs, absolute=True):
    """How sheet value sv and repo value rv agree: '' (no), 'abs', '1%',
    'rounding'. ss, rs = strings that carry the rounding (rs None when the
    repo value is a quadrature sum). Rounding counts only when the half-unit
    is under 10% of the value (else '1' would match 0.6)."""
    d = abs(sv - rv)
    if absolute and d <= TOL['ell_ab'] + 1e-9:
        return 'abs'
    if d <= 0.01 * max(sv, rv):
        return '1%'
    h = max(0.5 * 10. ** -ndec(ss), 0.5 * 10. ** -ndec(rs) if rs else 0)
    if d <= h + 1e-9 and h <= 0.1 * min(sv, rv):
        return 'rounding'
    # sheet value is an exact 0.001 arcmin multiple = the repo value so rounded
    if abs(round(rv / 60, 3) * 60 - sv) < 1e-6 and sv > 1:
        return 'rounding 0.001 arcmin'
    return ''


def dpa(x, y):
    """Smallest angle between two axes, mod 180."""
    d = abs(x - y) % 180
    return min(d, 180 - d)


CL = {'68->90% (1D)': 1.645, '68->95% (1D)': 1.960, '39->90% (2D)': 2.146,
      '39->95% (2D)': 2.448, '39->68% (2D)': 1.515, 'sigma->FWHM': 2.355}


# Dong2026 positions rounded to whole seconds; the repo ellipse includes the
# rounding, in RA and Dec apart (prompts_differences.md, Priority 2, prompt 6b)
ROUNDED = ('20250206A', '20250410E', '20250507A', '20250515A', '20250704A')


def ellipse(n, s, r, F, base):
    sa, sb, sp = num(s['FRB_semi_a']), num(s['FRB_semi_b']), num(s['FRB_PA'])
    c = combined(r)
    hs, hr = sa is not None and sb is not None, c is not None
    if not hs and not hr:
        return None
    same = same_paper(s['ref_FRB_coord'], r['Coord_ref'] or r['refs'])
    ps = s['FRB_PA']
    sval = '%s %s %s' % (s['FRB_semi_a'], s['FRB_semi_b'], ps) if hs else ''
    kw = dict(same_paper=same, telescope=r['telescope'])
    if not (hs and hr):
        return rec(n, 'FRB_ellipse', 'FRB', 'sheet_only' if hs else 'repo_only', sval,
                   s['ref_FRB_coord'], '' if not hr else '%.4g %.4g %s' % (c[0], c[1], r['ee_theta']),
                   r['Coord_ref'] or r['refs'], SRC + 'ee_*', **kw)
    ra, rb, rt, sys = c
    qa, qb = num(r['ee_a']), num(r['ee_b'])
    f = lambda x, y: ab_ok(x[0], y[0], x[1], y[1])
    A, B = (sa, s['FRB_semi_a']), (sb, s['FRB_semi_b'])
    RA, RB = (ra, None if sys else r['ee_a']), (rb, None if sys else r['ee_b'])
    oka, okb = f(A, RA), f(B, RB)
    circle = (sa == sb and sp in (0, None)) or (sa == sb and abs(ra - rb) < 1e-12)
    pa_used = not circle and sp is not None and rt is not None
    d = dpa(sp, rt) if pa_used else None
    pa_ok = (not pa_used) or d <= TOL['ell_pa'] + 1e-9
    agree = bool(oka and okb and pa_ok)
    kw.update(repo_stat='%s %s' % (r['ee_a'], r['ee_b']),
              repo_sys='%s %s' % (r['ee_a_sys'], r['ee_b_sys']) if sys else '',
              agree_by='%s / %s' % (oka or 'no', okb or 'no'), pa_compared=pa_used)
    diff = 'da=%+.4g, db=%+.4g, dPA=%s' % (sa - ra, sb - rb, '%.4g' % d if d is not None else 'not compared')
    cause = ev = klass = ''
    vals = 'sheet %s; repo %.4g %.4g %s' % (sval, ra, rb, r['ee_theta'])
    if not agree:
        cause, ev, klass = ellipse_cause(n, s, r, F, base, sa, sb, sp, ra, rb, rt, qa, qb,
                                         sys, oka, okb, d, pa_ok, same, vals)
    elif 'arcmin' in kw['agree_by']:
        ev = 'Sheet a, b equal the repo values rounded to 0.001 arcmin.'
    return rec(n, 'FRB_ellipse', 'FRB', 'agree' if agree else 'differ', sval, s['ref_FRB_coord'],
               '%.4g %.4g %s' % (ra, rb, r['ee_theta']), r['Coord_ref'] or r['refs'],
               SRC + 'ee_a,ee_b,ee_a_sys,ee_b_sys,ee_theta', diff,
               '0.015" (or 1%/rounding); PA 0.5 deg', cause, ev, ellipse_class=klass, **kw)


def ellipse_cause(n, s, r, F, base, sa, sb, sp, ra, rb, rt, qa, qb, sys, oka, okb, d, pa_ok, same, vals):
    near = lambda x, y, t=0.02: abs(x - y) <= t * y
    if sys and abs(sa - qa) <= .015 and abs(sb - qb) <= .015 and pa_ok:
        return ('convention', 'Sheet = statistical part only (repo a, b = %s, %s"; systematic %s, %s" not included in the sheet).'
                % (r['ee_a'], r['ee_b'], r['ee_a_sys'], r['ee_b_sys']), 'statistical part only')
    # same ellipse with the axes named the other way round
    if (sa != sb and near(sa, rb, .005) and near(sb, ra, .005) and d is not None
            and dpa(sp + 90, rt) <= .5):
        return 'convention', 'Same ellipse: a and b are swapped and PA differs by 90 deg (%s).' % vals, 'a/b swapped'
    if oka and okb:
        for m in F:                                  # PA exchanged with another FRB
            if m == n or m not in base:
                continue
            pm, tm = num(F[m]['FRB_PA']), num(base[m]['ee_theta'] or 'x')
            if (pm and tm and F[m]['ref_FRB_coord'] == s['ref_FRB_coord'] and dpa(pm, tm) > .5
                    and dpa(sp, tm) <= .06 and dpa(pm, rt) <= .06):
                return ('possible typo', 'Sheet PA %s matches the repo PA of FRB%s (%s) and vice versa: the two sheet PAs look exchanged; a, b agree.'
                        % (s['FRB_PA'], m, base[m]['ee_theta']), 'PA exchanged')
        if abs(d - 90) <= .5:
            x = ' Sheet PA = 0 with a != b may mean "not filled".' if sp == 0 else ''
            if n == '20180814A':
                x = ' prompts/add_frbs.md: Michilli2023 Table 1 has sigma_RA 18", sigma_Dec 20", so PA = 0 (the repo) follows.'
            return 'convention', 'a, b agree; PA differs by 90 deg (%s).%s' % (vals, x), 'PA off by 90'
        if dpa(-sp, rt) <= .5:
            x = ' The sheet note says Shannon2025 puts the negative sign on b, not on PA.' if n == '20200906A' else ''
            return 'convention', 'a, b agree; PA has the opposite sign (%s).%s' % (vals, x), 'PA sign'
        return ('different paper' if same is False else 'unknown'), 'a, b agree; PA differs by %.1f deg (%s).' % (d, vals), 'PA other'
    if n == '20210807D':
        # The ratio, 0.67, is near a confidence-level factor by chance
        return 'different paper', 'Sheet cites Woodland2023, repo Shannon2025 Table A2 (%s).' % vals, 'different paper'
    if n in ROUNDED:
        return ('convention', 'The sheet has the ellipse of Dong2026 alone. The repo adds the rounding of the position '
                'to 1 s and 1", which is all that the paper prints (%s).' % vals, 'statistical part only')
    fa, fb = sa / ra, sb / rb
    for lab, k in CL.items():
        for inv in (k, 1 / k):
            if near(fa, inv) and near(fb, inv):
                return 'convention', 'Sheet/repo = %.2f, %.2f, the %s factor %.3f (%s).' % (fa, fb, lab, inv, vals), 'confidence level'
    cd = math.cos(math.radians(num(r['dec'])))
    if near(fa * cd, 1.645) and near(fb, 1.645):
        return ('convention', 'Sheet a x cos(Dec) / 1.645 = %.1f and b / 1.645 = %.1f = repo: the sheet holds the 90%% errors with a in RA coordinate (no cos Dec), the repo 1-sigma on the sky (%s).'
                % (sa * cd / 1.645, sb / 1.645, vals), 'confidence level')
    for k in (60., 3600., 1 / 60., 1 / 3600.):
        if near(fa, k) and near(fb, k):
            return 'convention', 'Sheet/repo = %.4g: units slip (%s).' % (fa, vals), 'units'
    # rounding too coarse for the agreement rule, but the change is small
    def rnd(x, y, st):
        return abs(x - y) <= max(.5 * 10. ** -ndec(st), .015) and abs(x - y) <= .1 * y
    if rnd(sa, ra, s['FRB_semi_a']) and rnd(sb, rb, s['FRB_semi_b']) and pa_ok:
        return 'precision', 'The sheet digits are coarse enough to explain the difference (%s).' % vals, 'rounding'
    if pa_ok and all(abs(x - y) / 3600 <= .5e-5 * 1.001 and abs(x / .036 - round(x / .036)) < 1e-6
                     for x, y in ((sa, ra), (sb, rb))):
        return ('precision', 'Sheet a, b are the repo values rounded to 1e-5 deg (%.0fe-5, %.0fe-5 deg); %s.'
                % (sa / .036, sb / .036, vals), 'rounding')
    ratio = 'sheet/repo = %.3g, %.3g' % (fa, fb)
    notes = {
        '20201124A': ' 55 x 50 arcsec does not fit a position quoted to 0.01s; mas entered as arcsec would fit (not verified).',
        '20200223B': ' The repo is the paper\'s 90% error (28.8 x 25.2") / 1.645 (prompts/add_frbs.md); the sheet may be that 90% error rounded to one digit.',
        '20190208A': ' The repo value was halved from 0.26 to 0.13 on 2026-12-23; the sheet a is about 2 x the repo a while b agrees, so the sheet a may be a full axis.',
    }
    if same is False:
        return ('different paper', 'Sheet cites %s, not the paper of the repo value; %s (%s).%s'
                % (s['ref_FRB_coord'], ratio, vals, notes.get(n, '')), 'different paper')
    return 'unknown', '%s; both cite the same paper (%s).%s' % (ratio[0].upper() + ratio[1:], vals, notes.get(n, '')), 'unknown'


# ------------------------------------------------------------- DM, RM
def scalar(n, q, s, r, tol):
    sv, rv = num(s[q]), num(r[q])
    if sv is None and rv is None:
        return None
    same = same_paper(s['ref_' + q], r['refs'])
    status = ('sheet_only' if rv is None else 'repo_only' if sv is None else
              'agree' if abs(sv - rv) <= tol + 1e-9 else 'differ')
    es, er = s['err_' + q], r[q + '_err']
    show = 'sheet %s +/- %s (%s); repo %s +/- %s' % (s[q], es or '?', s['ref_' + q], r[q], er or '?')
    cause = ev = ''
    if status == 'differ':
        dg = lambda x: sorted(('%.1f' % x).replace('.', ''))
        if abs(sv + rv) <= tol:
            cause, ev = 'possible typo', 'Opposite sign: %s.' % show
        elif same is not False and dg(sv) == dg(rv) and sum(a != b for a, b in zip('%.1f' % sv, '%.1f' % rv)) == 2:
            cause, ev = 'possible typo', 'Two digits look swapped in the sheet (%.1f vs %.1f): %s.' % (sv, rv, show)
        elif same is not False and float(int(sv)) == rv and es == er and es:
            cause, ev = 'possible typo', 'The repo value looks truncated (decimal dropped) with the same error: %s.' % show
        elif same is False:
            cause, ev = 'different paper', 'The sheet paper is not among the repo refs: %s.' % show
            if q == 'RM':
                ev = ev[:-1] + '; repeating source, so two epochs are possible.' if s['Repeater'] == 'y' else ev
        elif es and er and num(es) and num(er) and max(num(es), num(er)) / min(num(es), num(er)) > 3:
            cause, ev = 'different measurement', 'The errors differ by more than x3, so these are two determinations: %s.' % show
        else:
            cause, ev = 'unknown', 'The sheet paper is among the repo refs: %s.' % show
    return rec(n, q, 'FRB', status, s[q] if sv is not None else '', s['ref_' + q],
               r[q] if rv is not None else '', r[q + '_ref'] or r['refs'], SRC + q,
               round(sv - rv, 6) if status in ('agree', 'differ') else '', tol, cause, ev,
               same_paper=same, sheet_err=es, repo_err=er, telescope=r['telescope'])


def repeater(n, s, r):
    sv = {'y': True, 'n': False}.get(s['Repeater'].strip().lower())
    rv = {'TRUE': True, 'FALSE': False}.get(r['repeater'].strip().upper())
    if sv is None and rv is None:
        return None
    st = 'sheet_only' if rv is None else 'repo_only' if sv is None else 'agree' if sv == rv else 'differ'
    return rec(n, 'repeater', 'FRB', st, s['Repeater'], '', r['repeater'], r['refs'], SRC + 'repeater',
               tolerance='exact', cause='unknown' if st == 'differ' else '', same_paper=None,
               telescope=r['telescope'])


# ------------------------------------------------------------- outputs
def records():
    _, F, _ = load_sheet(); _, base = load_repo()
    out = []
    for n in shared_frbs():
        s, r = F[n], base[n]
        out += [position(n, s, r, F, base), ellipse(n, s, r, F, base),
                scalar(n, 'DM', s, r, TOL['dm']), scalar(n, 'RM', s, r, TOL['rm']), repeater(n, s, r)]
    return [x for x in out if x]


def passthrough():
    _, F, _ = load_sheet()
    return {n: {'RM_MW': num(F[n]['RM_MW']), 'RM_MW_err': num(F[n]['RM_MW_err'])} for n in F}


def json_vs_base():
    """Numerical differences (relative 1e-9) between FRB<name>.json and FRBs_base.csv."""
    _, base = load_repo(); out = []
    for n in shared_frbs():
        r, j = base[n], frb_json(n)
        if j is None:
            out.append(dict(FRB=n, quantity='(no JSON)', base_value='', json_value='')); continue
        e = j.get('eellipse', {})
        val = lambda k: (j.get(k) or {}).get('value')
        for q, col, jv in (('ra', 'ra', j.get('ra')), ('dec', 'dec', j.get('dec')),
                           ('ee_a', 'ee_a', e.get('a')), ('ee_b', 'ee_b', e.get('b')),
                           ('ee_a_sys', 'ee_a_sys', e.get('a_sys')), ('ee_b_sys', 'ee_b_sys', e.get('b_sys')),
                           ('ee_theta', 'ee_theta', e.get('theta')), ('DM', 'DM', val('DM')),
                           ('RM', 'RM', val('RM')), ('z', 'z', j.get('z'))):
            bv = float(r[col]) if r[col].strip() else None
            if bv is None and jv is None:
                continue
            if bv is None or jv is None or not math.isclose(bv, jv, rel_tol=1e-9, abs_tol=1e-12):
                out.append(dict(FRB=n, quantity=q, base_value=bv, json_value=jv))
        if (r['repeater'].upper() == 'TRUE') != j.get('repeater'):
            out.append(dict(FRB=n, quantity='repeater', base_value=r['repeater'], json_value=j.get('repeater')))
    return out


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    R, J = records(), json_vs_base()
    json.dump(R, open(os.path.join(here, 'frb_records.json'), 'w'), indent=1)
    json.dump(J, open(os.path.join(here, 'frb_json_vs_base.json'), 'w'), indent=1)
    c = Counter((x['quantity'], x['status']) for x in R)
    sts = ('agree', 'differ', 'sheet_only', 'repo_only')
    print('%-14s' % 'quantity' + ''.join('%11s' % t for t in sts + ('neither',)))
    for q in ('FRB_position', 'FRB_ellipse', 'DM', 'RM', 'repeater'):
        v = [c[q, t] for t in sts]
        print('%-14s' % q + ''.join('%11d' % t for t in v + [147 - sum(v)]))
    print('JSON vs base: %d differences' % len(J), dict(Counter(x['quantity'] for x in J)))
