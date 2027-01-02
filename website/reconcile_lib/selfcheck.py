"""Task B: self-consistency of the repo (public_hosts.csv, FRBs_base.csv, FRB and host JSONs)."""
import collections, csv, glob, json, os, re
import common as C
HERE = os.path.dirname(os.path.abspath(__file__))
G = C.REPO + '/frb/data/Galaxies/'


def fl(v):
    try: return float(v) if float(v) == float(v) else None   # NaN = no value
    except (TypeError, ValueError): return None


def split(s):
    return [x.strip() for x in re.split(r'[,;]', s or '') if x.strip()]


def selfcheck():
    hosts, base = C.load_repo()
    out = []
    add = lambda c, n, det, **v: out.append(dict(check=c, FRB=n, detail=det, values=v))
    HJ = {n: C.host_json(n) for n in hosts}
    FJ = {n: C.frb_json(n) for n in base}
    raw = [r['FRB'] for r in csv.DictReader(open(G + 'public_hosts.csv'))]
    rawb = [r['Name'] for r in csv.DictReader(open(C.REPO + '/frb/data/FRBs/FRBs_base.csv'))]
    for n, k in collections.Counter(raw + rawb).items():
        if k > 1: add(1, n, 'duplicate CSV row', n=k)
    # 1 files
    for n in hosts:
        if n not in base: add(1, n, 'host has no row in FRBs_base.csv')
        if C.frb_json(n) is None: add(1, n, 'host has no FRB JSON')
        if HJ[n] is None: add(1, n, 'host has no host JSON')
    for n in base:
        if FJ[n] is None: add(1, n, 'FRBs_base row has no FRB JSON')
    for f in sorted(glob.glob(C.REPO + '/frb/data/FRBs/FRB2*.json')):
        n = os.path.basename(f)[3:-5]
        if n not in base: add(1, n, 'FRB JSON has no FRBs_base row')
        if json.load(open(f)).get('FRB') != 'FRB' + n:
            add(1, n, 'FRB name inside FRB JSON differs from file name', inside=json.load(open(f)).get('FRB'))
    for p in sorted(glob.glob(G + '*/')):
        d = os.path.basename(p[:-1])
        js = sorted(os.path.basename(x) for x in glob.glob(p + '*_host.json'))
        if re.match(r'(19|20)?\d{6}', d):
            if d not in hosts: add(1, d, 'Galaxies folder without public_hosts row', json=js)
            if d in hosts and js != ['FRB%s_host.json' % d]: add(1, d, 'unexpected host JSON names', json=js)
        elif js: add(1, d, 'host JSON in non-FRB folder', json=js)
    for n, j in HJ.items():
        if j and j.get('FRB') != 'FRB' + n: add(1, n, 'FRB name inside host JSON differs', inside=j.get('FRB'))
    # 2 z
    for n in base:
        v = {'FRBs_base': fl(base[n]['z'])}
        if FJ[n]: v['FRB_JSON'] = fl(FJ[n].get('z'))
        if n in hosts:
            v['public_hosts'] = fl(hosts[n]['z'])
            r = (HJ[n] or {}).get('redshift', {})
            for k in ('z', 'z_spec', 'z_FRB', 'z_phot'):
                if k in r: v['host_JSON_' + k] = fl(r[k])
        x = [q for q in v.values() if q is not None]
        if x and max(x) - min(x) > 1e-5: add(2, n, 'z disagreement', **v)
        miss = [k for k, q in v.items() if q is None]
        if x and miss: add(2, n, 'z missing in some files', **v)
    # 3 P(O|x)
    for n in hosts:
        a, b = fl(hosts[n]['P_Ox']), fl(base.get(n, {}).get('P(O|x)'))
        if a is not None and b is not None and abs(a - b) > 0.001: add(3, n, 'P(O|x) disagreement', public_hosts=a, FRBs_base=b)
        if a is not None and b is None: add(3, n, 'P(O|x) blank in FRBs_base')
        if a is None: add(3, n, 'P_Ox blank in public_hosts', FRBs_base=b)
    # 4 host position
    for n in hosts:
        p, j = C.parse_coord(hosts[n]['Coord']), HJ[n]
        if p is None: add(4, n, 'Coord not parsed', Coord=hosts[n]['Coord']); continue
        if j:
            s = C.sep_arcsec(p[0], p[1], j['ra'], j['dec'])
            if s > 0.01: add(4, n, 'host position disagreement', sep_arcsec=round(s, 3), csv=(p[0], p[1]), json=(j['ra'], j['dec']))
    # 5 FRB position
    for n in base:
        P = {'FRBs_base': (fl(base[n]['ra']), fl(base[n]['dec']))}
        if FJ[n]: P['FRB_JSON'] = (FJ[n]['ra'], FJ[n]['dec'])
        if HJ.get(n): P['host_JSON'] = (HJ[n].get('ra_FRB'), HJ[n].get('dec_FRB'))
        k = list(P); m = {}
        for a in range(len(k)):
            for b in range(a):
                if None in P[k[a]] + P[k[b]]: continue
                m[k[b] + ' - ' + k[a]] = round(C.sep_arcsec(*P[k[b]], *P[k[a]]), 3)
        if any(v > 0.01 for v in m.values()): add(5, n, 'FRB position disagreement', sep_arcsec=m, **P)
        for q in P:
            if None in P[q]: add(5, n, 'no FRB position in ' + q)
    # 6 DM, RM, repeater
    for n in base:
        j, b = FJ[n], base[n]
        if not j: continue
        for k in ('DM', 'RM'):
            x = fl(b[k]); y = j.get(k); y = fl(y.get('value')) if isinstance(y, dict) else fl(y)
            if x is None and y is None: continue
            if x is None or y is None: add(6, n, k + ' missing in ' + ('FRBs_base' if x is None else 'JSON'), csv=x, json=y)
            elif abs(x - y) > 1e-3: add(6, n, k + ' mismatch', csv=x, json=y)
        x, y = b['repeater'].strip().upper(), j.get('repeater')
        if x not in ('TRUE', 'FALSE') or y is None: add(6, n, 'repeater missing', csv=x, json=y)
        elif (x == 'TRUE') != bool(y): add(6, n, 'repeater mismatch', csv=x, json=y)
    # 7 reference codes
    cnt = collections.defaultdict(collections.Counter)
    unk = collections.Counter(); unk_where = collections.defaultdict(set)
    refs = set()
    for r in csv.reader(l for l in open(G + 'Literature/all_refs.csv') if not l.startswith('#')):
        if len(r) > 2 and r[2] != 'Reference': refs.add(r[2].strip())
    def walk(o, n):
        for k, v in o.items():
            if isinstance(v, dict): yield from walk(v, n)
            elif isinstance(v, str) and k.lower().endswith('_ref'):
                for c in split(v): yield k, c
    old = lambda c: None if c in C.REPO_OLD.values() else next((k for k in C.REPO_OLD if k.lower() == c.lower()), None)
    for n in base:
        for c in split(base[n]['refs']):
            if old(c): cnt[c]['FRBs_base refs'] += 1
        for c in (FJ[n] or {}).get('refs') or []:
            if old(c): cnt[c]['FRB JSON refs'] += 1
    for n in hosts:
        for c in split(hosts[n]['References']):
            if old(c): cnt[c]['public_hosts References'] += 1
        for k, c in walk(HJ[n] or {}, n):
            if c in C.REPO_OLD or c in C.REPO_OLD_HOSTJSON: cnt[c]['host JSON *_ref'] += 1
            new = C.REPO_OLD_HOSTJSON.get(c, C.REPO_OLD.get(c, c))
            if new not in refs: unk[c] += 1; unk_where[c].add(n)
    for c, d in sorted(cnt.items()):
        add(7, '', 'old code ' + c, new=C.REPO_OLD.get(c, C.REPO_OLD_HOSTJSON.get(c)), counts=dict(d))
    for c, k in unk.items(): add(7, '', 'host JSON ref not in all_refs.csv: ' + c, count=k, hosts=sorted(unk_where[c]))
    # 8 empty sections
    for n, j in HJ.items():
        if j is None: continue
        ph = [k for k in j.get('photom', {}) if not k.endswith(('_err', '_ref', '_flux')) and k != 'EBV']
        if not ph: add(8, n, 'no photometry')
        for s in ('derived', 'offsets'):
            if not j.get(s): add(8, n, 'no ' + s)
    return out


if __name__ == '__main__':
    R = selfcheck()
    json.dump(R, open(os.path.join(HERE, 'selfcheck.json'), 'w'), indent=1)
    g = collections.OrderedDict()
    for r in R: g.setdefault((r['check'], r['detail']), []).append(r)
    for (c, d), rs in g.items():
        print('\n[%d] %s: %d' % (c, d, len(rs)))
        if any(r['values'] for r in rs):
            for r in rs: print('   ', r['FRB'], r['values'])
        else: print('   ', ' '.join(r['FRB'] for r in rs))
