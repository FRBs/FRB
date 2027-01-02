"""List every change that the rebuild should make to the FRB and host JSONs.

Writes website/build_expected.csv, one row per JSON key that should change.

The new values come from the tables (FRBs_base.csv, FRB_pulses.csv,
public_hosts.csv, the literature tables and the HST astrometry) and from the
committed JSONs, NOT from build_frbs.py or build_hosts.py. So the file is an
independent check of a build. Only the formulas of the package are used
(offsets, extinction, nebular A_V and SFR, DM_ISM).

Values that are in no table (survey photometry, pPXF, CIGALE and Galfit
results) are expected to stay as they are in the committed JSON.

    python3 website/build_expected.py            # from the root of the repo

Run it BEFORE the JSONs are rebuilt: it compares with the JSONs in the Repo.
Nothing in frb/ is changed.

Columns of build_expected.csv
    kind        frb or host
    FRB         name without the FRB prefix
    key         path of the key in the JSON, joined by dots; photom.* means
                any key of the photometry that has no row of its own
    quantity    group, for the summary
    change      add, change, remove or requery
    old, new    JSON values; empty where there is none
    check       exact (the new value must match) or review (it cannot be
                predicted, and must be read by hand)
    needs_code  the prompt that adds the code; empty if the present code does it
    source      decision, question or prompt behind the change
"""
import csv
import json
import math
import os
import re
import sys
import warnings
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
FRB_DIR = os.path.join(ROOT, 'frb', 'data', 'FRBs')
GAL_DIR = os.path.join(ROOT, 'frb', 'data', 'Galaxies')
LIT_DIR = os.path.join(GAL_DIR, 'Literature')
OUT = os.path.join(HERE, 'build_expected.csv')
COLUMNS = ['kind', 'FRB', 'key', 'quantity', 'change', 'old', 'new', 'check',
           'needs_code', 'source']

# Does a host with a photometric redshift have a physical offset? No (QB3).
# FRBGalaxy.set_z does the same.
PHOTZ_PHYSICAL = False

# Moved hosts that get a new survey query (Part 5). The other four moved
# hosts have no photometry and are built without a query (QP54).
# These three are done (20211203C, 20220610A, 20231229A).
REQUERY = ()

# Old codes in the JSONs that are not in REPO_OLD of reconcile_lib/common.py,
# because there they depend on the place
RENAMED_EXTRA = {'Hewitt2024': 'Hewitt2024b',
                 'Hewitt2023': 'Hewitt2024', 'Shannon2023': 'Shannon2025',
                 'Bhandari+2020': 'Bhandari2020b'}

# Literature tables of the ingest (prompts_ingest.md): table -> source
INGEST = {'gordon2025_kband_derived.csv': 'prompt 7.4: Gordon2025, K band',
          'gordon2025_derived.csv': 'prompt 7.4: Gordon2025',
          'bhardwaj2024_derived.csv': 'prompt 7.4: Bhardwaj2024 (QI18, QI19)',
          'rajwade2022_derived.csv': 'prompt 7.4: Rajwade2022 (QI20)',
          'glowacki2024_derived.csv': 'prompt 7.4: Glowacki2024 (QI21)',
          'gordon2024_derived.csv': 'prompt 7.4: Gordon2024 (QI22)',
          'mckinven2025_derived.csv': 'prompt 7.4: McKinven2025 (QI24, QI25)',
          'tendulkar2017_nebular.csv': 'prompt 7.4: Tendulkar2017 (QI26, QI27)',
          'rajwade2024_nebular.csv': 'prompt 7.4: Rajwade2024 (QI28)',
          'rajwade2024_derived.csv': 'prompt 7.4: Rajwade2024 (QI29)',
          'muller2026_nebular.csv': 'prompt 7.4: Muller2026 (QI30, QI31)',
          'muller2026_derived.csv': 'prompt 7.4: Muller2026 (QI34)',
          'muller2026_20230708a_derived.csv': 'prompt 7.4: Muller2026 (QI34, QI35)',
          'ibik2024_nebular.csv': 'prompt 7.4: Ibik2024 (QI36, QI37)',
          'chang2015_derived.csv': 'prompt 7.4: Ibik2024, quoting Chang2015 (QI38)',
          'dong2026_nebular.csv': 'prompt 7.4: Dong2026 (QI41)',
          'dong2026_derived.csv': 'prompt 7.4: Dong2026 (QI42, QI43)',
          'dong2026_limits_derived.csv': 'prompt 7.4: Dong2026 (QI43)',
          'dial2026_derived.csv': 'prompt 7.4: Dial2026 (QI43)',
          'leewaddell2023_derived.csv': 'prompt 7.4: Lee-Waddell2023 (QI48, QI49)',
          'bhardwaj2021b_nebular.csv': 'prompt 7.4: Bhardwaj2021b (QI53, QI54)',
          'bhardwaj2021b_derived.csv': 'prompt 7.4: Bhardwaj2021b',
          'jahnsschindler2026_nebular.csv': 'prompt 7.4: Jahns-Schindler2026 (QI63)',
          'jahnsschindler2026_derived.csv': 'prompt 7.4: Jahns-Schindler2026 (QI62)',
          'panther2023_nebular.csv': 'prompt 7.4: Panther2023 (QI71)',
          'ravi2023b_nebular.csv': 'prompt 7.4: Ravi2023b (QI72)',
          'caleb2023_nebular.csv': 'prompt 7.4: Caleb2023 (QI73)',
          'caleb2026_derived.csv': 'prompt 7.4: Caleb2026 (QI74)',
          'rao2027_derived.csv': 'prompt 7.4: Rao2027 (QI75)',
          'bruni2025_nebular.csv': 'prompt 7.4: Bruni2025 (QI76)',
          'bruni2025_derived.csv': 'prompt 7.4: Bruni2025 (QI76)',
          'eftekhari2025_derived.csv': 'prompt 7.4: Eftekhari2025 (QI77)',
          'gordon2025_morphology.csv': 'prompt 7.6: Gordon2025 (QI84)',
          'bhandari2022_morphology.csv': 'prompt 7.6: Bhandari2022 (QI78)',
          'eftekhari2025_morphology.csv': 'prompt 7.6: Eftekhari2025 (QI78)',
          'dial2026_morphology.csv': 'prompt 7.6: Dial2026 (QI78)',
          'moroianu2026_nebular.csv': 'prompt 7.6: Moroianu2026 (QI82)',
          'moroianu2026_derived.csv': 'prompt 7.6: Moroianu2026 (QI40)',
          'bhandari2023_nebular.csv': 'prompt 7.6: Bhandari2023 (QI82)',
          'bhardwaj2024_nebular.csv': 'prompt 7.6: Bhardwaj2024 (QI81)',
          'cassanelli2024_derived.csv': 'prompt 7.6: Cassanelli2024 (QI82)'}
# Redshifts of the ingest, in public_hosts.csv (and FRBs_base.csv): host -> source
INGEST_Z = {'20230503E': 'prompt 7.4: Pastor-Marazuela2026 (QI14)',
            '20240312D': 'prompt 7.4: Jahns-Schindler2026 (QI64)'}
# RMs of the ingest, in FRBs_base.csv: FRB -> source
INGEST_RM = {'20221022A': 'prompt 7.4: McKinven2025 (QI23)',
             '20220529A': 'prompt 7.4: Dong2026 (QI44)',
             '20250227A': 'prompt 7.4: Dong2026 (QI44)',
             '20190110C': 'prompt 7.4: Ng2025 (QI57)',
             '20190208A': 'prompt 7.4: Ng2025 (QI57)',
             '20190303A': 'prompt 7.4: Ng2025 (QI57)',
             '20200223B': 'prompt 7.4: Ng2025 (QI57)',
             '20191106C': 'prompt 7.4: Ng2025 (QI58)',
             '20180814A': 'prompt 7.4: McKinven2023 (QI61)',
             '20181030A': 'prompt 7.4: McKinven2023 (QI61)',
             '20190417A': 'prompt 7.4: McKinven2023 (QI61)',
             '20181119A': 'prompt 7.4: McKinven2023 (QI59)',
             '20180916B': 'prompt 7.4: Ng2024 renamed Ng2025 (QI60)',
             '20200120E': 'prompt 7.4: Ng2024 renamed Ng2025 (QI60)',
             '20201124A': 'prompt 7.4: Ng2024 renamed Ng2025 (QI60)',
             '20180301A': 'prompt 7.4: Kumar2023 (QI66)',
             '20190520B': 'prompt 7.4: AnnaThomas2023 (QI67)',
             '20240114A': 'prompt 7.4: Tian2024 (QI68)',
             '20240209A': 'prompt 7.4: Zhang2026',
             '20250316A': 'prompt 7.4: Abbott2025 (QI69)'}
# DMs of the ingest (value, error or reference), in FRBs_base.csv: FRB -> source
INGEST_DM = {'20250316A': 'prompt 7.4: Abbott2025 (QI70)'}

RTOL = 1e-6      # relative, for all numbers but the coordinates
DEG_TOL = 1e-8   # degrees, for the coordinates


# ------------------------------------------------- shared with build_audit.py
def flatten(dct, prefix=''):
    """Nested dict -> {'photom.EBV': value}. Lists stay whole."""
    out = {}
    for key, value in dct.items():
        if isinstance(value, dict):
            out.update(flatten(value, prefix + key + '.'))
        else:
            out[prefix + key] = value
    return out


def is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def is_nan(value):
    return isinstance(value, float) and not math.isfinite(value)


def same(key, a, b):
    """Are two JSON values of this key the same, but for rounding?"""
    if is_number(a) and is_number(b):
        if is_nan(a) or is_nan(b):
            return is_nan(a) and is_nan(b)
        if key in ('ra', 'dec', 'ra_FRB', 'dec_FRB'):
            return abs(a - b) <= DEG_TOL
        return math.isclose(a, b, rel_tol=RTOL, abs_tol=0.)
    return type(a) is type(b) and a == b


# ---------------------------------------------------------------------- input
def read_csv(*path):
    with open(os.path.join(*path), newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def num(text):
    """Cell -> float, or None when it is blank"""
    if text is None or not str(text).strip():
        return None
    value = float(text)
    return value if math.isfinite(value) else None


def frb_json(name):
    with open(os.path.join(FRB_DIR, f'FRB{name}.json'), encoding='utf-8') as f:
        return json.load(f)


def host_json(name):
    with open(os.path.join(GAL_DIR, name, f'FRB{name}_host.json'), encoding='utf-8') as f:
        return json.load(f)


def load_renamed():
    sys.path.insert(0, os.path.join(HERE, 'reconcile_lib'))
    from common import REPO_OLD
    return {**REPO_OLD, **RENAMED_EXTRA}


def load_decisions():
    """(FRB, quantity) -> id, for the approved rows that change something"""
    out = {}
    for row in read_csv(HERE, 'reconcile_decisions.csv'):
        change = row['proposed_change']
        if row['decision'] == 'approve' and not change.startswith('none'):
            out[row['FRB'], row['quantity']] = 'decision ' + row['id']
            if 'and ra, dec ->' in change:
                out[row['FRB'], 'FRB_position'] = 'decision ' + row['id']
        elif 'DM_err: blank' in change:
            out[row['FRB'], row['quantity']] = 'decision ' + row['id']
    return out


# ------------------------------------------------------------- expected JSONs
def expected_frb(row, pulses, old):
    """What the FRB JSON should hold (flat), from its row of FRBs_base.csv"""
    from astropy import units

    new = dict(old)          # pulse, cosmo and FRB come from elsewhere
    for key in list(new):
        if key.split('.')[0] in ('DM_err', 'RM', 'RM_err', 'fluence', 'fluence_err',
                                 'z', 'eellipse', 'refs'):
            new.pop(key)
    new['ra'], new['dec'] = float(row['ra']), float(row['dec'])
    unit = {'DM': units.pc/units.cm**3, 'RM': units.rad/units.m**2,
            'fluence': units.Jy*units.ms}
    for key in ('DM', 'DM_err', 'RM', 'RM_err', 'fluence', 'fluence_err'):
        if num(row[key]) is not None:
            new[key+'.value'] = num(row[key])
            new[key+'.unit'] = str(unit[key.split('_')[0]])
    if num(row['z']) is not None:
        new['z'] = num(row['z'])
    new['repeater'] = row['repeater'].strip().upper() == 'TRUE'
    for sys_ in ('', '_sys'):
        if num(row['ee_a'+sys_]) is not None:
            new['eellipse.a'+sys_] = num(row['ee_a'+sys_])
            new['eellipse.b'+sys_] = num(row['ee_b'+sys_])
            new['eellipse.theta'+sys_] = num(row['ee_theta'])
            new['eellipse.cl'+sys_] = 68.
    refs = row['refs'].split(',')
    for ref in pulses.get(row['Name'], '').split(','):
        if ref and ref not in refs:
            refs.append(ref)
    new['refs'] = refs
    # New keys
    new['coord_ref'] = row['Coord_ref']
    for key in ('DM', 'RM'):
        if row[key]:
            new[key+'_ref'] = row[key+'_ref']
    # DM_ISM follows the position
    if not (same('ra', old['ra'], new['ra']) and same('dec', old['dec'], new['dec'])):
        from frb.frb import FRB
        frb = FRB(row['Name'], (new['ra'], new['dec']), new['DM.value']*unit['DM'])
        frb.set_DMISM()
        new['DMISM.value'] = float(frb.DMISM.value)
    return new


@lru_cache(maxsize=None)
def literature():
    """The literature tables, in the order in which the last one wins"""
    import numpy as np
    from astropy.table import Table
    out = []
    with open(os.path.join(LIT_DIR, 'all_refs.csv'), encoding='utf-8') as f:
        entries = list(csv.DictReader(l for l in f if not l.startswith('#')))
    for entry in entries:
        if entry['Table'] == 'no_table':      # a reference only
            continue
        path = os.path.join(LIT_DIR, entry['Table'])
        if entry['Format'] == 'csv':
            rows = read_csv(path)
        else:
            tbl = Table.read(path, format=entry['Format'])
            rows = [{c: '' if np.ma.is_masked(r[c]) else str(r[c]) for c in tbl.colnames}
                    for r in tbl]
        kind = next(k for k in ('photom', 'nebular', 'derived', 'morphology') if k in entry['Table'])
        out.append((kind, entry['Table'], entry['Reference'], rows))
    return out


def literature_rows(kind, coord):
    """(table, reference, row) of each table with this galaxy, within 1 arcsec"""
    from astropy.coordinates import SkyCoord
    for tkind, table, ref, rows in literature():
        if tkind != kind:
            continue
        sep = coord.separation(SkyCoord([float(r['ra']) for r in rows],
                                        [float(r['dec']) for r in rows], unit='deg')).arcsec
        match = [r for r, s in zip(rows, sep) if s < 1.]
        if len(match) > 1:
            raise ValueError(f'{table}: more than one match')
        if match:
            yield table, ref, match[0]


@lru_cache(maxsize=None)
def mag_extinction(filt, ebv):
    """Magnitudes to add to correct this filter for Galactic extinction"""
    from frb.galaxies.photom import extinction_correction
    filt = filt.replace('DELVE_', 'DECam_')
    return -2.5*math.log10(extinction_correction(filt, ebv))


def expected_host(args):
    """What the host JSON should hold (flat), from the tables

    Returns the old JSON, the new one, and for the literature values the table
    that they come from."""
    name, row, new_frb = args
    warnings.filterwarnings('ignore')
    import io
    from contextlib import redirect_stdout
    import numpy as np
    from astropy import units
    from astropy.coordinates import SkyCoord
    from frb.defs import frb_cosmo
    from frb.galaxies import defs, nebular, offsets
    import frb.galaxies.photom   # noqa: F401  (loads the extinction curves)

    old = flatten(host_json(name))
    tables = {}
    # In no table: photometry of the surveys, pPXF, CIGALE, Galfit
    new = {}
    for key, value in old.items():
        section = key.split('.')[0]
        if section in ('FRB', 'cosmo', 'morphology', 'positional_error'):
            new[key] = value
        elif section in ('photom', 'neb_lines', 'derived') and not key.endswith('_ref'):
            base = re.sub(r'(_flux)?(_err|_loerr|_uperr)?$', '', key)
            if base+'_ref' not in old:
                new[key] = value

    # Position; HST astrometry comes first
    hst = [r for r in read_csv(GAL_DIR, 'Additional', 'Mannings2021', 'astrometry_v2.csv')
           if r['FRB'] == name and r['Filter'] in ('F160W', 'F110W')]
    table_coord = SkyCoord(row['Coord'], frame='icrs')
    coord, gal_sig = table_coord, None
    if hst:
        coord = SkyCoord(hst[0]['RA'], hst[0]['Dec'], unit=(units.hourangle, units.deg))
        gal_sig = tuple(math.hypot(float(hst[0][c+'_astrom_sig']), float(hst[0][c+'_source_sig']))
                        for c in ('RA', 'DEC'))
    new['ra'], new['dec'] = float(coord.ra.deg), float(coord.dec.deg)
    new['coord_ref'] = row['Coord_ref']
    new['ra_FRB'], new['dec_FRB'] = new_frb['ra'], new_frb['dec']

    # Offsets
    ellipse = {k.split('.')[1]: v for k, v in new_frb.items() if k.startswith('eellipse.')}
    values = offsets.angular_offset(
        SimpleNamespace(coord=SkyCoord(new_frb['ra'], new_frb['dec'], unit='deg'), eellipse=ellipse),
        SimpleNamespace(coord=coord), gal_sig=gal_sig)
    for key, value in zip(('ang_avg', 'ang_avg_err', 'ang_best', 'ang_best_err'), values):
        new['offsets.'+key] = float(value)

    # Redshift. A host without one gets no redshift section (QB1)
    z, z_err = num(row['z']), num(row['z_err'])
    if z is not None:
        phot = row['z_type'] == 'phot'
        for key in ('z', 'z_FRB', 'z_phot' if phot else 'z_spec'):
            new['redshift.'+key] = z
            if z_err is not None:
                new[f'redshift.{key}_err'] = z_err
        new['redshift.z_ref'], new['redshift.z_type'] = row['z_ref'], row['z_type']
        if not phot or PHOTZ_PHYSICAL:
            scale = frb_cosmo.kpc_proper_per_arcmin(z).to('kpc/arcsec').value
            new['offsets.physical'] = new['offsets.ang_best']*scale
            new['offsets.physical_err'] = new['offsets.ang_best_err']*scale

    # P(O|x)
    if num(row['P_Ox']) is not None:
        new['path.P_Ox'], new['path.P_Ox_ref'] = num(row['P_Ox']), row['P_Ox_ref']

    # E(B-V) of a host that has none yet: the build takes it from IRSA
    if old.get('photom.EBV') is None:
        new['photom.EBV'] = float(nebular.get_ebv(coord)['meanValue'])

    # Literature photometry, corrected for extinction with the E(B-V) of the JSON
    bad = [b for b in (row['Bad_photom'] or '').split(',') if b]
    #   or, for SDSS, with the extinction in the literature table, if it has one
    mags, sdss_ext, ebv = {}, {}, old.get('photom.EBV')
    for table, ref, lit in literature_rows('photom', coord):
        for filt in lit:
            if filt.startswith('extinction_') and num(lit[filt]) is not None:
                sdss_ext['SDSS_'+filt[-1]] = num(lit[filt])
            if filt not in defs.valid_filters or filt in bad or 'NSC' in filt:
                continue
            mag, err = num(lit[filt]), num(lit.get(filt+'_err'))
            if mag is not None and mag > defs.PHOTOM_MISSING_MAX:
                mags[filt] = (mag, err, ref, table)
    for filt, (mag, err, ref, table) in mags.items():
        key = 'photom.'+filt
        mag += -sdss_ext[filt] if filt in sdss_ext else mag_extinction(filt, ebv)
        tables[key] = table
        new[key], new[key+'_ref'] = mag, ref
        if err is not None:
            new[key+'_err'] = err
        # The fluxes scale with the magnitude; -99 is a fill value
        for flux in ('_flux', '_flux_err'):
            value = old.get(key+flux)
            if is_number(value):
                shift = 0. if value == -99 or same(key, mag, old[key]) else mag-old[key]
                new[key+flux] = value*10**(-0.4*shift)

    # Published Galfit fits, for the hosts without a fit of our own
    own = any(k.startswith('morphology.') for k in old) and 'morphology.reff_ref' not in old
    if not own:
        for key in [k for k in new if k.startswith('morphology.')]:
            new.pop(key)
        for table, ref, lit in literature_rows('morphology', coord):
            fit = {c[:-4]: (num(lit[c[:-4]]), num(lit[c])) for c in lit if c.endswith('_err')}
            fit = {k: v for k, v in fit.items() if v[0] is not None}
            if z is not None:
                arcsec = frb_cosmo.kpc_proper_per_arcmin(z).to('kpc/arcsec').value
                if 'reff_kpc' not in fit:
                    fit['reff_kpc'] = [x if x in (None, -999.) else x*arcsec for x in fit['reff_ang']]
                elif 'reff_ang' not in fit:
                    fit['reff_ang'] = [x if x in (None, -999.) else x/arcsec for x in fit['reff_kpc']]
            new['morphology.reff_ref'], tables['morphology.reff'] = ref, table
            for key, (value, err) in fit.items():
                new[f'morphology.{key}'] = value
                new[f'morphology.{key}_err'] = -999. if err is None else err
                tables[f'morphology.{key}'] = table

    # Nebular lines, A_V and SFR
    lit_lines = False
    for table, ref, lit in literature_rows('nebular', coord):
        lit_lines = True
        for col in lit:
            if col.endswith('_err'):
                line = col[:-4]
                flux, err = num(lit[line]), num(lit[col])
                if flux is None or np.isclose(flux, -999.):      # not measured
                    continue
                new[f'neb_lines.{line}'] = flux
                new[f'neb_lines.{col}'] = -999. if err is None else err
                new[f'neb_lines.{line}_ref'] = ref
                tables[f'neb_lines.{line}'] = table
    for line in (row['Bad_EM_lines'] or '').split(','):
        for suffix in ('', '_err'):
            new.pop(f'neb_lines.{line}{suffix}', None)
    lines = {k[len('neb_lines.'):]: v for k, v in new.items() if k.startswith('neb_lines.')}
    for key in ('AV_nebular', 'SFR_nebular', 'SFR_nebular_err'):
        new.pop('derived.'+key, None)
    # An error of 999 is an upper limit: no A_V, and the SFR is a limit too
    limit = {line for line in ('Halpha', 'Hbeta') if lines.get(line+'_err') == 999.}
    main = 'Halpha' if 'Halpha' in lines else 'Hbeta'
    if main in lines:
        AV = None
        with redirect_stdout(io.StringIO()):
            if 'Halpha' in lines and 'Hbeta' in lines and not limit:
                AV = max(float(np.ravel(nebular.calc_dust_extinct(lines, 'Ha/Hb'))[0]), 0.)
                new['derived.AV_nebular'] = AV
            SFR = nebular.calc_SFR(lines, 'Ha' if main == 'Halpha' else 'Hb', z, frb_cosmo, AV=AV)
        if row['Skip_SFR_nebular'].strip().lower() != 'true':
            new['derived.SFR_nebular'] = float(np.ravel(SFR.to('Msun/yr').value)[0])
            if main in limit:
                new['derived.SFR_nebular_err'] = 999.

    # Derived quantities of the literature
    for table, ref, lit in literature_rows('derived', coord):
        for col in lit:
            if not (col.endswith('_err') or col.endswith('_loerr')):
                continue
            name_ = re.sub(r'_(err|loerr)$', '', col)
            value = num(lit[name_])
            if value is None or np.isclose(value, -999.):
                continue
            key = 'derived.'+name_
            for suffix in ('', '_err', '_loerr', '_uperr'):
                new.pop(key+suffix, None)
            new[key], new[key+'_ref'] = value, ref
            tables[key] = table
            errors = [col] if col.endswith('_err') else [col, name_+'_uperr']
            for error in errors:
                if num(lit[error]) is not None:      # an empty error is left out (QB1)
                    new['derived.'+error] = num(lit[error])

    # Lower limit on the nebular SFR, unless it is an upper limit
    if (row['Spec_scaled'].strip().lower() in ('false', '0', 'no') and 'derived.SFR_nebular' in new
            and new.get('derived.SFR_nebular_err') != 999.):
        new.pop('derived.SFR_nebular_loerr', None)
        new.pop('derived.SFR_nebular_uperr', None)
        new['derived.SFR_nebular_err'] = -998.
    return name, old, new, tables


# ---------------------------------------------------------------- the reasons
def quantity_of(key):
    head, _, tail = key.partition('.')
    if key.endswith('_ref') or key == 'refs':
        if key == 'refs' or head in ('photom', 'derived', 'neb_lines'):
            return 'references: codes'
        return 'references: new keys'
    if key == 'redshift.z_type':
        return 'redshift type'
    return {'ra': 'position', 'dec': 'position', 'ra_FRB': 'position of the FRB',
            'dec_FRB': 'position of the FRB', 'eellipse': 'ellipse', 'z': 'redshift',
            'redshift': 'redshift', 'offsets': 'offset', 'path': 'P(O|x)', 'DM_err': 'DM',
            'RM_err': 'RM', 'DMISM': 'DM_ISM', 'photom': 'photometry', 'neb_lines': 'line flux',
            'derived': 'derived quantity'}.get(head, head)


def frb_source(name, key, old, new, decisions, renamed):
    """(source, needs_code)"""
    head = key.split('.')[0]
    if head in ('RM', 'RM_err', 'RM_ref') and name in INGEST_RM:
        return INGEST_RM[name], ''
    if head in ('DM', 'DM_err', 'DM_ref') and name in INGEST_DM:
        return INGEST_DM[name], ''
    if head == 'z' and name in INGEST_Z:
        return INGEST_Z[name], ''
    if key.endswith('_ref') and isinstance(old, str) and renamed.get(old) == new:
        return 'code renamed', ''
    if key in ('coord_ref', 'DM_ref', 'RM_ref'):
        return 'prompt 2.1: new key', '2.1'
    if key == 'refs':
        left = [renamed.get(r, r) for r in old]
        parts = []
        if any(r in renamed and r not in new for r in old):
            parts.append('codes renamed')
        if set(new) - set(left):
            parts.append('added: ' + ' '.join(r for r in new if r not in left))
        if set(left) - set(new):
            return None, ''
        return 'FRBs_base.csv: ' + ('; '.join(parts) or 'order or duplicates'), ''
    if head == 'DMISM':
        return 'follows the FRB position: ' + decisions.get((name, 'FRB_position'), ''), ''
    quantity = {'ra': 'FRB_position', 'dec': 'FRB_position', 'eellipse': 'FRB_ellipse',
                'DM': 'DM', 'DM_err': 'DM', 'RM': 'RM', 'RM_err': 'RM', 'z': 'z'}.get(head)
    if (name, quantity) in decisions:
        return decisions[name, quantity], ''
    if (name, head) == ('20190611B', 'eellipse'):
        return 'QP37', ''
    return None, ''


def host_source(name, key, old, new, changed, tables, decisions, renamed):
    """(source, needs_code)"""
    head, _, tail = key.partition('.')
    base = re.sub(r'(_flux)?(_err|_loerr|_uperr|_ref)?$', '', key)
    if key.endswith('_ref') and key in old and key in new and renamed.get(old[key]) == new[key]:
        return 'code renamed', ''
    if key == 'coord_ref':
        return 'prompt 3.3: new key', '3.3'
    if key == 'path.P_Ox_ref':
        return 'prompt 3.1: new key', '3.1'
    if head == 'redshift' and key in new and name in INGEST_Z:
        return INGEST_Z[name], ''
    if key in ('redshift.z_ref', 'redshift.z_type'):
        return 'prompt 3.2: new key', '3.2'
    if is_nan(old.get(key)) and key not in new:
        return 'QB1: no NaN', '3.2'
    phot = new.get('redshift.z_type') == 'phot'
    if head in ('ra', 'dec'):
        return decisions.get((name, 'host_position')), ''
    if head in ('ra_FRB', 'dec_FRB'):
        return decisions.get((name, 'FRB_position'),
                             'the host JSON has an older FRB position than the FRB JSON'), ''
    if head == 'redshift':
        if phot and (tail.startswith('z_spec') or tail.startswith('z_phot')):
            return 'prompt 3.2: photometric redshift', '3.2'
        return decisions.get((name, 'z')), ''
    if head == 'offsets':
        if phot and key not in new:
            return 'prompt 3.2, QB3: no physical offset for a photometric redshift', '3.2'
        why = [q for q, keys in (('host position', ('ra', 'dec')),
                                 ('FRB position', ('ra_FRB', 'dec_FRB')),
                                 ('FRB ellipse', ('ellipse',)))
               if any(k in changed for k in keys)]
        if tail.startswith('physical') and 'redshift.z' in changed:
            why.append('redshift')
        return ('follows the ' + ', '.join(why)) if why else None, ''
    if head == 'path':
        if (name, 'P_host') in decisions:
            return decisions[name, 'P_host'], ''
        return 'public_hosts.csv: value not yet in the JSONs', ''
    # Values of the literature tables
    if tables.get(base) in INGEST:
        return INGEST[tables[base]], ''
    # A_V and SFR that the build computes from ingested lines
    if (base in ('derived.AV_nebular', 'derived.SFR_nebular') and base not in tables
            and tables.get('neb_lines.Halpha') in INGEST):
        return INGEST[tables['neb_lines.Halpha']], ''
    if key.endswith('_ref') and key in old and key in new and renamed.get(old[key]) == new[key]:
        return 'code renamed: all_refs.csv', ''
    if key == 'photom.EBV' and key not in old:
        return 'prompt 7.7: E(B-V) from IRSA (QI87)', ''
    if head == 'photom':
        if old.get(base, 0) is None and key not in new:
            return 'empty magnitude of the paper', ''
        if tables.get(base) and 'SDSS' in base:
            return 'QP7: extinction of literature SDSS magnitudes', ''
        return None, ''
    if name == '20190523A' and key in ('neb_lines.Hbeta_err', 'derived.SFR_nebular_err'):
        return 'QI9, prompt 7.2b: Hbeta is an upper limit', ''
    if name == '20180301A':
        return 'QP50, prompt 8b', ''
    if name == '20191228A' and base == 'derived.SFR_nebular':
        return 'QP52, prompt 8b', ''
    if name in ('20221027A', '20221029A') or tables.get(base) == 'sharma2024_derived.csv':
        return 'QP51, prompt 8b', ''
    return None, ''


# ----------------------------------------------------------------------- main
def compare(kind, name, old, new, source):
    rows = []
    for key in sorted(set(old) | set(new)):
        if key in old and key in new and same(key, old[key], new[key]):
            continue
        change = 'change' if key in old and key in new else 'add' if key in new else 'remove'
        why, code = source(key)
        rows.append(dict(kind=kind, FRB=name, key=key, quantity=quantity_of(key), change=change,
                         old=json.dumps(old[key]) if key in old else '',
                         new=json.dumps(new[key]) if key in new else '',
                         check='exact', needs_code=code, source=why or 'UNEXPLAINED'))
    return rows


def expected_rows():
    decisions, renamed = load_decisions(), load_renamed()
    base = {r['Name'][3:]: r for r in read_csv(FRB_DIR, 'FRBs_base.csv')}
    pulses = {r['Name']: r['refs'] for r in read_csv(FRB_DIR, 'FRB_pulses.csv')}
    rows, new_frbs, new_ellipse = [], {}, set()
    for name, row in base.items():
        old = flatten(frb_json(name))
        new = new_frbs[name] = expected_frb(row, pulses, old)
        found = compare('frb', name, old, new, lambda key: frb_source(
            name, key, old.get(key), new.get(key), decisions, renamed))
        if any(r['key'].startswith('eellipse.') for r in found):
            new_ellipse.add(name)
        rows += found

    jobs = [(r['FRB'], r, new_frbs[r['FRB']]) for r in read_csv(GAL_DIR, 'public_hosts.csv')]
    with ProcessPoolExecutor(min(4, os.cpu_count() or 1)) as pool:
        results = list(pool.map(expected_host, jobs, chunksize=6))
    for name, old, new, tables in results:
        if name in REQUERY:
            # Photometry at the new position: only the literature codes are known
            for key in [k for k in set(old) | set(new)
                        if k.startswith('photom.') and not k.endswith('_ref')]:
                old.pop(key, None), new.pop(key, None)
        changed = {k for k in set(old) | set(new)
                   if not (k in old and k in new and same(k, old[k], new[k]))}
        if name in new_ellipse:
            changed.add('ellipse')
        rows += compare('host', name, old, new, lambda key: host_source(
            name, key, old, new, changed, tables, decisions, renamed))
        if name in REQUERY:
            rows.append(dict(kind='host', FRB=name, key='photom.*', quantity='photometry',
                             change='requery', old='', new='', check='review', needs_code='',
                             source='prompt 5.1: new survey query at the new position'))
    return rows


def summary(rows):
    print(f'\n{len(rows)} changes in {len({(r["kind"], r["FRB"]) for r in rows})} JSONs')
    for kind in ('frb', 'host'):
        sub = [r for r in rows if r['kind'] == kind]
        print(f'\n{kind}: {len(sub)} changes in {len({r["FRB"] for r in sub})} JSONs')
        table = defaultdict(Counter)
        names = defaultdict(set)
        for r in sub:
            table[r['quantity']][r['change']] += 1
            names[r['quantity']].add(r['FRB'])
        for quantity, count in sorted(table.items(), key=lambda t: -sum(t[1].values())):
            print(f'  {quantity:22s} {sum(count.values()):5d} in {len(names[quantity]):3d} JSONs  '
                  + ', '.join(f'{k} {v}' for k, v in sorted(count.items())))
        top = Counter(r['FRB'] for r in sub).most_common(12)
        print('  most changes:', ', '.join(f'{n} ({c})' for n, c in top))
    bad = [r for r in rows if r['source'] == 'UNEXPLAINED']
    print(f'\nWithout a known reason: {len(bad)}')
    for r in bad:
        print('  ', r['kind'], r['FRB'], r['key'], r['old'], '->', r['new'])


def main():
    warnings.filterwarnings('ignore')
    sys.path.insert(0, ROOT)
    rows = expected_rows()
    with open(OUT, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, COLUMNS, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    summary(rows)
    print(f'\nWrote {OUT}')


if __name__ == '__main__':
    main()
