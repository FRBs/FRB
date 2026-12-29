"""FRBs/hosts on one side only -> onesided.json. Read-only on sheet and repo."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (REPO, load_sheet, load_repo, host_json, frb_json, num, split_refs)

LINES = ['OII', 'Hbeta', 'OIII4959', 'OIII5007', 'NII6549', 'Halpha',
         'NII6583', 'SII6717', 'SII6731']
DERIVED = ['logMstar', 'SFR-SED', 'SFR_Nebular', 'Z-gas_emiss']


def main():
    H, F, D = load_sheet()
    hosts, base = load_repo()
    so = []
    for n in sorted(set(H) - set(hosts)):
        h, f, d, b = H[n], F.get(n, {}), D.get(n, {}), base.get(n)
        der = {k: d[k] for k in DERIVED if num(d.get(k)) is not None}
        # a flux of 0 is a placeholder (blank OII etc.), not a measurement
        lin = {k: h[k + '_flux'] for k in LINES if num(h[k + '_flux']) not in (None, 0.0)}
        refs = {c for row in (h, f, d) for k, v in row.items()
                if k.startswith('ref_') for c in split_refs(v)}
        so.append(dict(
            FRB=n, GalID=h['GalID'], z=h['z'], is_zphot=h['is_zphot'], ref_z=h['ref_z'],
            P_host=h['P_host'], ref_P_host=h['ref_P_host'], RA_deg=h['RA_deg'],
            Dec_deg=h['Dec_deg'], DM=f.get('DM', ''), Repeater=f.get('Repeater', ''),
            in_FRBs_base=b is not None, base_z=b['z'] if b else '',
            base_POx=b['P(O|x)'] if b else '', base_refs=b['refs'] if b else '',
            frb_json=frb_json(n) is not None,
            host_folder=os.path.isdir('%s/frb/data/Galaxies/%s' % (REPO, n)),
            host_json=host_json(n) is not None,
            n_derived=len(der), derived=der, n_lines=len(lin), lines=lin,
            refs=sorted(refs), Notes_host=h['Notes_host'], Notes_FRB=f.get('Notes_FRB', '')))
    ro = [dict(FRB=n, z=hosts[n]['z'], P_Ox=hosts[n]['P_Ox'], References=hosts[n]['References'],
               in_FRBs_base=n in base) for n in sorted(set(hosts) - set(H))]
    nb = sorted(set(base) - set(H))
    out = dict(sheet_only_frbs=so, repo_only_hosts=ro,
               repo_frbs_not_in_sheet_count=len(nb),
               repo_frbs_not_in_sheet_with_z=[n for n in nb if num(base[n]['z']) is not None])
    return out


if __name__ == '__main__':
    o = main()
    for r in o['sheet_only_frbs']:
        print('|'.join(str(r[k]) for k in ('FRB', 'GalID', 'z', 'is_zphot', 'P_host', 'DM', 'Repeater', 'in_FRBs_base', 'base_z', 'base_POx', 'n_derived', 'n_lines', 'refs')))
    print({k: v for k, v in o.items() if k != 'sheet_only_frbs'})
