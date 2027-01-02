# Module to run tests on builds

# TEST_UNICODE_LITERALS

import json
import os
from importlib.resources import files

import numpy as np
import pandas
import pytest

from astropy import units
from astropy.coordinates import SkyCoord
from astropy.table import Table

from frb.scripts import build
from frb.builds import build_frbs
from frb.builds import build_hosts
from frb.defs import frb_cosmo
from frb.galaxies import frbgalaxy
from frb.galaxies import hosts
from frb.frb import FRB, load_frb_data

remote_data = pytest.mark.skipif(os.getenv('FRB_GDB') is None,
                                 reason='test requires dev suite')

def data_path(filename):
    data_dir = os.path.join(os.path.dirname(__file__), 'files')
    return os.path.join(data_dir, filename)

@remote_data
def test_host_build():
    outfile = data_path('FRB20180924B_host.json')
    if os.path.isfile(outfile):
        os.remove(outfile)

    # Requires a file on disk that is too slow to generate in CI
    pargs = build.parser(['Hosts', '--frb', 'FRB20180924B'])
    frbs = pargs.frb.split(',')
    frbs = [ifrb.strip() for ifrb in frbs]

    out_path = data_path('')
    build_hosts.main(frbs, options=pargs.options, 
                             hosts_file=pargs.data_file,
                             lit_refs=pargs.lit_refs,
                             override=pargs.override,
                             out_path=out_path) 

    # Check
    frb20180924 = FRB.by_name('FRB20180924B')
    host = frbgalaxy.FRBHost.from_json(frb20180924, outfile)

    # Clean up
    os.remove(outfile)


def test_frb_refs(tmp_path):
    """ The references of the position, DM and RM go to the FRB JSON """
    frb_tbl = load_frb_data().set_index('Name', drop=False)
    # With and without an RM
    build_frbs.main(['FRB20121102A', 'FRB20171020A'], out_path=str(tmp_path))
    for name in ['FRB20121102A', 'FRB20171020A']:
        row = frb_tbl.loc[name]
        with open(tmp_path / f'{name}.json', encoding='utf-8') as f:
            new = json.load(f)
        assert new['coord_ref'] == row.Coord_ref
        assert new['DM_ref'] == row.DM_ref
        assert ('RM_ref' in new) == ('RM' in new) == (name == 'FRB20121102A')
        # Read it back
        frb = FRB.from_json(str(tmp_path / f'{name}.json'))
        assert (frb.coord_ref, frb.DM_ref) == (row.Coord_ref, row.DM_ref)
        assert frb.RM_ref == new.get('RM_ref')


@pytest.mark.parametrize('column', ['Coord_ref', 'DM_ref', 'RM_ref'])
def test_frb_missing_ref(tmp_path, column):
    """ The build stops before it writes any JSON if a reference is missing """
    frb_tbl = load_frb_data()
    frb_tbl.loc[frb_tbl.Name == 'FRB20121102A', column] = np.nan
    tbl_file = tmp_path / 'frbs.csv'
    frb_tbl.to_csv(tbl_file, index=False)
    with pytest.raises(ValueError, match=f'FRB20121102A has no {column}'):
        build_frbs.main(['FRB20171020A', 'FRB20121102A'], data_file=str(tbl_file),
                        out_path=str(tmp_path))
    assert not list(tmp_path.glob('*.json'))


def test_out_path(monkeypatch, tmp_path):
    """ frb_build --out_path writes there, and not into the Repo """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))  # No CIGALE, pPXF
    monkeypatch.setenv('FRB_GDB', str(tmp_path))  # build_path.py stops without it
    repo_files = [files('frb').joinpath('data', 'FRBs', 'FRB20230718A.json'),
                  files('frb').joinpath('data', 'Galaxies', '20230718A', 'FRB20230718A_host.json')]
    before = [os.stat(str(item)).st_mtime_ns for item in repo_files]
    stage = tmp_path / 'new' / 'stage'  # Does not exist yet
    build.main(build.parser(['FRBs', '--frb', 'FRB20230718A', '--out_path', str(stage)]))
    build.main(build.parser(['Hosts', '--frb', '20230718A', '--options', 'keep_photom',
                             '--out_path', str(stage)]))
    assert sorted(item.name for item in stage.iterdir()) == [
        'FRB20230718A.json', 'FRB20230718A_host.json']
    assert before == [os.stat(str(item)).st_mtime_ns for item in repo_files]
    # The other builds do not have it
    with pytest.raises(IOError):
        build.main(build.parser(['specDB', '--out_path', str(stage)]))


def test_frb_table_refs():
    """ Every FRB of the table has its references """
    for _, row in load_frb_data().iterrows():
        refs = build_frbs.single_refs(row)
        assert ('RM_ref' in refs) == np.isfinite(row.RM)


def host_json(name, path=None):
    """ Load a host JSON file, by default the one in the Repo """
    if path is None:
        path = files('frb').joinpath('data', 'Galaxies', name)
    with open(os.path.join(str(path), f'FRB{name}_host.json'), encoding='utf-8') as f:
        return json.load(f)


def test_keep_photom(monkeypatch, tmp_path):
    """ keep_photom: no queries, and the photometry is that of the Repo """
    def no_query(*args, **kwargs):
        raise AssertionError("keep_photom must not query a service")
    monkeypatch.setattr(build_hosts.survey_utils, 'in_which_survey', no_query)
    monkeypatch.setattr(build_hosts.nebular, 'get_ebv', no_query)
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))  # No CIGALE, pPXF

    # Survey only; survey + Sharma2024; Sharma2024 with masked entries
    names = ['20230718A', '20220204A', '20220222C']
    build_hosts.main(names, options='keep_photom', out_path=str(tmp_path))
    for name in names:
        old, new = host_json(name)['photom'], host_json(name, tmp_path)['photom']
        # Empty (null) magnitudes of the literature are not written; JSONs
        #   built before December 2026 may still have them
        empty = {key for key in old if old[build_hosts.photom_filter(key)] is None}
        assert None not in new.values()
        assert set(new) == set(old) - empty
        for key in new:
            if not key.endswith('_ref'):
                assert np.isclose(old[key], new[key], rtol=1e-6), (name, key)

    # A host without photometry has the EBV only
    ebv = host_json('20240318A').get('photom', {}).get('EBV', 0.0124)
    monkeypatch.setattr(build_hosts.nebular, 'get_ebv', lambda coord: {'meanValue': ebv})
    # P_Ox is written only when there is one, with its reference
    build_hosts.main(['20240318A'], options='keep_photom', out_path=str(tmp_path))
    row = hosts.load_host_tbl().set_index('FRB').loc['20230718A']
    assert host_json('20230718A', tmp_path)['path'] == {
        'P_Ox': row.P_Ox, 'P_Ox_ref': row.P_Ox_ref}
    assert 'P_Ox' not in host_json('20240318A', tmp_path).get('path', {})
    assert host_json('20240318A', tmp_path)['photom'] == {'EBV': ebv}


def test_keep_morphology(monkeypatch, tmp_path):
    """ keep_morphology: no Galfit file, and the morphology is that of the Repo """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))  # No Galfit file

    build_hosts.main(['20180916B'], options='keep_photom,keep_morphology', out_path=str(tmp_path))
    old = host_json('20180916B')['morphology']
    assert len(old) > 0
    assert host_json('20180916B', tmp_path)['morphology'] == old

    # reff_kpc depends on the redshift
    z = host_json('20180916B')['redshift']['z']
    assert build_hosts.load_morphology('FRB20180916B', z) == old
    with pytest.raises(ValueError, match='redshift'):
        build_hosts.load_morphology('FRB20180916B', 2*z)
    # No morphology to keep
    with pytest.raises(ValueError, match='no morphology'):
        build_hosts.load_morphology('FRB20240119A', None)


def test_lit_morphology(monkeypatch, tmp_path):
    """ A published Galfit fit, for a host without a fit of our own """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))
    monkeypatch.setattr(build_hosts.nebular, 'get_ebv', lambda coord: {'meanValue': 0.05})
    build_hosts.main(['20240209A', '20210117A', '20250613A'], options='keep_photom',
                     out_path=str(tmp_path))
    # The paper gives the radius in kpc only
    jdict = host_json('20240209A', tmp_path)
    morph, scale = jdict['morphology'], jdict['offsets']['physical']/jdict['offsets']['ang_best']
    assert morph['reff_ref'] == 'Eftekhari2025'
    assert (morph['reff_kpc'], morph['reff_kpc_err']) == (7.78, 0.03)
    assert np.isclose(morph['reff_ang'], 7.78/scale)
    assert np.isclose(morph['reff_ang_err'], 0.03/scale)
    # In arcsec only, without an error
    jdict = host_json('20250613A', tmp_path)
    morph, scale = jdict['morphology'], jdict['offsets']['physical']/jdict['offsets']['ang_best']
    assert np.isclose(morph['reff_kpc'], 1.40*scale)
    assert morph['reff_kpc_err'] == -999.
    # A Sersic index that was held fixed is left out
    morph = host_json('20210117A', tmp_path)['morphology']
    assert morph['reff_ang'] == 0.30
    assert 'n' not in morph


def test_host_table_refs():
    """ Every position, z and P_Ox of the host table has its reference """
    host_tbl = hosts.load_host_tbl()
    for _, row in host_tbl.iterrows():
        assert build_hosts.load_coord_ref(row) == row.Coord_ref
        assert ('z_ref' in build_hosts.load_redshift(row)) == np.isfinite(row.z)
        path = build_hosts.load_path(row)
        assert set(path) == ({'P_Ox', 'P_Ox_ref'} if np.isfinite(row.P_Ox) else set())
    # The build replaces these positions by those of Mannings2021
    hst = host_tbl.FRB.isin(build_hosts.mannings2021_astrom.FRB.astype(str))
    assert hst.any() and (host_tbl.Coord_ref[hst] == 'Mannings2021').all()


@pytest.mark.parametrize('column, message', [
    ('Coord_ref', 'has no Coord_ref'),
    ('P_Ox_ref', 'has a P_Ox but no P_Ox_ref'),
    ('z_ref', 'has a z but no z_ref'), ('z_type', 'has a bad z_type')])
def test_host_missing_ref(monkeypatch, tmp_path, column, message):
    """ The build stops before it writes any JSON if a reference is missing """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))
    host_tbl = hosts.load_host_tbl()
    host_tbl.loc[host_tbl.FRB == '20220204A', column] = np.nan
    tbl_file = tmp_path / 'hosts.csv'
    host_tbl.to_csv(tbl_file, index=False)
    with pytest.raises(ValueError, match=f'20220204A {message}'):
        build_hosts.main(['20230718A', '20220204A'], options='keep_photom',
                         hosts_file=str(tbl_file), out_path=str(tmp_path))
    assert not list(tmp_path.glob('*.json'))


def test_host_refs(monkeypatch, tmp_path):
    """ The position and redshift go to the JSON with their references """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))  # No CIGALE, pPXF
    monkeypatch.setattr(build_hosts.nebular, 'get_ebv', lambda coord: {'meanValue': 0.05})
    tbl = hosts.load_host_tbl().set_index('FRB', drop=False)
    tbl[['Galfit_filter', 'Bad_EM_lines']] = np.nan  # Need a file
    # Spectroscopic; effective; photometric, with and without an error; none
    for name in ['20230718A', '20200120E', '20190614D', '20240119A', '20210912A']:
        row = tbl.loc[name]
        build_hosts.run(row, keep_photom=True, out_path=str(tmp_path))
        new = host_json(name, tmp_path)
        host = frbgalaxy.FRBHost.from_json(
            FRB.by_name('FRB'+name), str(tmp_path / f'FRB{name}_host.json'))
        assert new['coord_ref'] == host.coord_ref == row.Coord_ref
        if name == '20210912A':
            assert 'redshift' not in new and 'physical' not in host.offsets
            assert host.z is None and host.z_err is None
            assert 'z=' not in repr(host)
            continue
        phot = row.z_type == 'phot'
        expected = {'z', 'z_FRB', 'z_phot' if phot else 'z_spec'}
        if name == '20190614D':
            expected |= {key+'_err' for key in expected}
            assert host.z_err == row.z_err
        else:
            assert host.z_err is None
        assert set(new['redshift']) == expected | {'z_type', 'z_ref'}
        assert host.z == row.z
        assert (new['redshift']['z_type'], new['redshift']['z_ref']) == (row.z_type, row.z_ref)
        # A photometric redshift gives no physical offset
        assert ('physical' in host.offsets) == ('physical_err' in host.offsets) == (not phot)


def test_empty_errors(monkeypatch, tmp_path):
    """ An empty error in a literature table is left out, not written as NaN """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))
    row = hosts.load_host_tbl().set_index('FRB', drop=False).loc['20190714A'].copy()
    row['Galfit_filter'] = np.nan  # Needs a file
    row['Bad_EM_lines'] = np.nan
    build_hosts.run(row, keep_photom=True, out_path=str(tmp_path))
    new = host_json('20190714A', tmp_path)
    assert 'SSFR' in new['derived'] and 'SSFR_err' not in new['derived']
    assert 'NaN' not in (tmp_path / 'FRB20190714A_host.json').read_text()


def test_keep_photom_moved_host():
    old = host_json('20230718A')
    coord = SkyCoord(old['ra'], old['dec'], unit='deg')
    photom, EBV = build_hosts.load_survey_photom('FRB20230718A', coord)
    assert 'DELVE_z' in photom
    assert EBV == old['photom']['EBV']
    # Too far from the position of the photometry
    with pytest.raises(ValueError):
        build_hosts.load_survey_photom(
            'FRB20230718A', coord.directional_offset_by(0*units.deg, 1*units.arcsec))


def test_bad_em_lines(monkeypatch, tmp_path):
    """ A bad line is removed; the build stops if its pPXF file is not found """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))
    host_tbl = hosts.load_host_tbl()
    row = host_tbl[host_tbl.FRB == '20200906A'].iloc[0].copy()
    row['Galfit_filter'] = np.nan  # Needs a file
    assert row.Bad_EM_lines == 'Hbeta'

    # A pPXF file with the line fluxes of the Repo, in a folder with another name
    ppxf_tbl = Table({'name': ['Halpha', 'Hbeta'],
                      'flux': [6.49e-16, 4.25e-16], 'err': [7e-18, 1.4e-17]})
    ppxf_tbl.meta = dict(EBV=0., METALS=-1.2, LOGMSTAR=10.)
    old_folder = tmp_path / 'Realfast' / 'Bhandari2021'
    old_folder.mkdir(parents=True)
    ppxf_tbl.write(old_folder / 'HG20200906A_DEIMOS_ppxf.ecsv', format='ascii.ecsv')
    with pytest.raises(ValueError, match='pPXF file: NOT FOUND.*Bhandari2022'):
        build_hosts.run(row, keep_photom=True, out_path=str(tmp_path))
    assert not (tmp_path / 'FRB20200906A_host.json').exists()

    # Rename the folder to the reference of public_hosts.csv
    old_folder.rename(tmp_path / 'Realfast' / 'Bhandari2022')
    build_hosts.run(row, keep_photom=True, out_path=str(tmp_path))
    new = host_json('20200906A', tmp_path)
    assert 'Halpha' in new['neb_lines']
    assert 'Hbeta' not in new['neb_lines'] and 'Hbeta_err' not in new['neb_lines']
    assert 'AV_nebular' not in new['derived']
    assert np.isclose(new['derived']['SFR_nebular'], 1.60, atol=0.01)


def test_literature_lines(monkeypatch, tmp_path):
    """ Line fluxes of a literature table replace those of pPXF """
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))
    host_tbl = hosts.load_host_tbl()
    row = host_tbl[host_tbl.FRB == '20180301A'].iloc[0].copy()

    # pPXF fluxes, on another flux scale
    ppxf_tbl = Table({'name': ['Halpha', 'Hbeta', 'Hgamma'],
                      'flux': [1.697e-15, 7.77e-16, 2.72e-16], 'err': [2e-17, 6e-17, 7e-17]})
    ppxf_tbl.meta = dict(EBV=0., METALS=0.2, LOGMSTAR=11.)
    folder = tmp_path / 'Realfast' / 'Bhandari2022'
    folder.mkdir(parents=True)
    ppxf_tbl.write(folder / 'HG20180301A_DEIMOS_ppxf.ecsv', format='ascii.ecsv')
    build_hosts.run(row, keep_photom=True, out_path=str(tmp_path))

    new = host_json('20180301A', tmp_path)
    assert np.isclose(new['neb_lines']['Halpha'], 3.49e-16)
    assert new['neb_lines']['Halpha_ref'] == 'Eftekhari2023'
    assert np.isclose(new['neb_lines']['Hbeta'], 9.9e-17)
    # No flux is left on the pPXF scale
    assert 'Hgamma' not in new['neb_lines']
    # The SFR follows the new fluxes, with their dust correction
    assert np.isclose(new['derived']['AV_nebular'], 0.59, atol=0.05)
    assert np.isclose(new['derived']['SFR_nebular'], 1.03, atol=0.05)


def build_with_lines(monkeypatch, tmp_path, lines, **columns):
    """ Build a host without lines in the Repo from a table of line fluxes

    Args:
        lines (dict): Columns of the _nebular.csv table; '' is a blank cell
        **columns: Values of the host table to replace

    Returns:
        dict: The JSON of the host
    """
    name = '20230718A'
    monkeypatch.setattr(build_hosts, 'db_path', str(tmp_path))  # No CIGALE, pPXF
    row = hosts.load_host_tbl().set_index('FRB', drop=False).loc[name].copy()
    for column, value in columns.items():
        row[column] = value
    coord = SkyCoord(row.Coord, frame='icrs')
    # A second host, so that no column is empty
    header = ['ra', 'dec'] + list(lines)
    table = tmp_path / 'paper_nebular.csv'
    table.write_text('\n'.join([','.join(header),
        ','.join(str(item) for item in [coord.ra.deg, coord.dec.deg, *lines.values()]),
        ','.join(['10.', '10.'] + ['1e-16']*len(lines))]) + '\n')
    refs = tmp_path / 'refs.csv'
    refs.write_text(f'Table,Reference,Format\n{table},Paper2026,csv\n')
    build_hosts.run(row, keep_photom=True, lit_refs=str(refs), out_path=str(tmp_path))
    assert 'NaN' not in (tmp_path / f'FRB{name}_host.json').read_text()
    return host_json(name, tmp_path)


LINES = {'Halpha': 5e-16, 'Halpha_err': 1e-17, 'Hbeta': 1e-16, 'Hbeta_err': 5e-18}


def nebular_SFR(new, method, AV=None):
    """ SFR of the lines of a host JSON, with this A_V only """
    return build_hosts.nebular.calc_SFR(new['neb_lines'], method, new['redshift']['z'],
                                        frb_cosmo, AV=AV).value


def test_lines_blank(monkeypatch, tmp_path):
    """ A blank line flux is skipped, a blank error is -999 (no error) """
    new = build_with_lines(monkeypatch, tmp_path, {
        **LINES, 'Hbeta': '', 'Hbeta_err': '', '[NII] 6584': -999., '[NII] 6584_err': -999.,
        '[OIII] 5007': 2e-16, '[OIII] 5007_err': '', '[OII] total': 3e-16, '[OII] total_err': 1e-17})
    assert new['neb_lines'] == {
        'Halpha': 5e-16, 'Halpha_err': 1e-17, 'Halpha_ref': 'Paper2026',
        '[OIII] 5007': 2e-16, '[OIII] 5007_err': -999., '[OIII] 5007_ref': 'Paper2026',
        # The sum of the doublet is a valid key
        '[OII] total': 3e-16, '[OII] total_err': 1e-17, '[OII] total_ref': 'Paper2026'}
    assert 'AV_nebular' not in new['derived'] and 'SFR_nebular_err' not in new['derived']
    assert np.isclose(new['derived']['SFR_nebular'], nebular_SFR(new, 'Ha'))


def test_lines_note(monkeypatch, tmp_path):
    """ A Note column explains the fluxes, and does not reach the JSON """
    new = build_with_lines(monkeypatch, tmp_path, {**LINES, 'Note': 'Computed from Table 9'})
    assert set(new['neb_lines']) == {line+suffix for line in ('Halpha', 'Hbeta')
                                     for suffix in ('', '_err', '_ref')}
    assert 'Table 9' not in str(new)


def test_lines_no_error(monkeypatch, tmp_path):
    """ A flux without an error is a detection """
    new = build_with_lines(monkeypatch, tmp_path, {**LINES, 'Halpha_err': '', 'Hbeta_err': -999.})
    assert new['neb_lines']['Halpha_err'] == new['neb_lines']['Hbeta_err'] == -999.
    AV = new['derived']['AV_nebular']
    assert AV > 1. and 'SFR_nebular_err' not in new['derived']
    assert np.isclose(new['derived']['SFR_nebular'], nebular_SFR(new, 'Ha', AV=AV))


@pytest.mark.parametrize('change, method, is_limit', [
    ({'Halpha_err': 999.}, 'Ha', True),
    # Halpha is detected: the SFR is a value, without a dust correction
    ({'Hbeta_err': 999.}, 'Ha', False),
    ({'Halpha': '', 'Halpha_err': '', 'Hbeta_err': 999.}, 'Hb', True)])
def test_lines_upper_limit(monkeypatch, tmp_path, change, method, is_limit):
    """ An upper limit gives no A_V, and an SFR from it is an upper limit """
    new = build_with_lines(monkeypatch, tmp_path, {**LINES, **change})
    assert 'AV_nebular' not in new['derived']
    assert np.isclose(new['derived']['SFR_nebular'], nebular_SFR(new, method))
    assert new['derived'].get('SFR_nebular_err') == (999. if is_limit else None)
    # A spectrum that is not scaled does not turn it into a lower limit
    new = build_with_lines(monkeypatch, tmp_path, {**LINES, **change}, Spec_scaled='False')
    assert new['derived']['SFR_nebular_err'] == (999. if is_limit else -998.)


def test_skip_SFR_nebular(monkeypatch, tmp_path):
    """ Skip_SFR_nebular: no SFR from the lines; the lines and A_V stay """
    new = build_with_lines(monkeypatch, tmp_path, LINES, Skip_SFR_nebular=True)
    assert 'SFR_nebular' not in new['derived'] and 'SFR_nebular_err' not in new['derived']
    assert 'AV_nebular' in new['derived'] and new['neb_lines']['Halpha'] == 5e-16
    with pytest.raises(ValueError, match='bad Skip_SFR_nebular'):
        build_with_lines(monkeypatch, tmp_path, LINES, Skip_SFR_nebular='maybe')
    host_tbl = hosts.load_host_tbl()
    skip = [build_hosts.load_flag(row, 'Skip_SFR_nebular') for _, row in host_tbl.iterrows()]
    # AGN: 20200223B (Ibik2024), 20220725A and 20221106A (Muller2026)
    assert set(host_tbl.FRB[[item is True for item in skip]]) == {
        '20200223B', '20220725A', '20221106A'}


def test_literature_error_columns():
    """ A derived table has _err or _loerr/_uperr for a quantity, not both

    The build reads the quantity once for each of these columns, and the
    second read removes the errors of the first.
    """
    folder = files('frb') / 'data' / 'Galaxies' / 'Literature'
    tables = sorted(folder.glob('*_derived.csv'))
    assert len(tables) > 0
    for table in tables:
        columns = table.read_text().split('\n')[0].strip().split(',')
        both = [col for col in columns if col.endswith('_loerr') and col[:-6]+'_err' in columns]
        assert both == [], table.name


def test_nebular_error_flags():
    """ Luminosity and metallicity with an upper limit, or without an error """
    nebular = build_hosts.nebular
    lines = {**LINES, '[NII] 6584': 1e-16, '[NII] 6584_err': 5e-18,
             '[OIII] 5007': 2e-16, '[OIII] 5007_err': 5e-18}
    logOH, errp, errm = nebular.calc_logOH(lines, 'O3N2')
    assert 8. < logOH < 9. and 0. < errp < 0.1 and 0. < errm < 0.1
    assert nebular.calc_logOH({**lines, '[NII] 6584_err': -999.}, 'O3N2') == (logOH, -999., -999.)
    assert nebular.calc_logOH({**lines, '[NII] 6584_err': 999.}, 'O3N2') == (None, None, None)

    Lum, Lum_err = nebular.calc_lum(lines, 'Halpha', 0.1, frb_cosmo)
    assert np.isclose((Lum_err/Lum).value, 0.02)
    for flag in (999., -999.):
        Lum2, Lum_err = nebular.calc_lum({**lines, 'Halpha_err': flag}, 'Halpha', 0.1, frb_cosmo)
        assert Lum2 == Lum and Lum_err.value == flag


def test_references_have_doi():
    """ Every reference code in the CSV and JSON files has a DOI in all_refs.csv """
    data = files('frb.data')
    lit_path = data/'Galaxies'/'Literature'
    refs = pandas.read_csv(lit_path/'all_refs.csv', comment='#')
    assert refs.DOI.str.match(r'(10\.\d{4,}/\S+|arXiv:\d{4}\.\d{5})$').all()
    # One DOI per code, and one row per code without a table
    assert (refs.groupby('Reference').DOI.nunique() == 1).all()
    no_table = refs.Table == 'no_table'
    assert not refs.Reference[no_table].duplicated().any()
    assert not set(refs.Reference[no_table]) & set(refs.Reference[~no_table])
    for table in refs.Table[~no_table]:
        assert (lit_path/table).is_file(), table

    # Codes in use.  References in public_hosts.csv has folder names, not codes
    used = {}
    def add(codes, where):
        for code in str(codes).split(','):
            used.setdefault(code.strip(), where)
    for path, columns in [(data/'FRBs'/'FRBs_base.csv', ['Coord_ref', 'DM_ref', 'RM_ref', 'refs']),
                          (data/'FRBs'/'FRB_pulses.csv', ['refs']),
                          (data/'Galaxies'/'public_hosts.csv', ['Coord_ref', 'P_Ox_ref', 'z_ref'])]:
        tbl = pandas.read_csv(path)
        for column in columns:
            for codes in tbl[column].dropna():
                add(codes, path.name)
    def walk(item, where):
        for key, value in item.items():
            if isinstance(value, dict):
                walk(value, where)
            elif key == 'refs':
                for code in value or []:
                    add(code, where)
            elif key.endswith('_ref') and isinstance(value, str):
                add(value, where)
    json_files = list((data/'FRBs').glob('FRB*.json')) + list((data/'Galaxies').glob('*/*_host.json'))
    assert len(json_files) > 200
    for path in json_files:
        walk(json.loads(path.read_text()), path.name)
    not_papers = {'', 'FRB_IMG', 'FRB_PATH', 'Michilli_priv', 'NED', 'TNS'}
    missing = {code: where for code, where in used.items() if code not in not_papers
               and not code.startswith('burst:') and code not in set(refs.Reference)}
    assert not missing
