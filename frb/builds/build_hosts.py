""" Top-level module to build or re-build the JSON files for
FRB host galaxies"""

import importlib_resources
from importlib.resources import files
import json
import os
import sys
import warnings

from IPython import embed

import numpy as np
import requests

import pandas

from astropy.coordinates import SkyCoord
from astropy import units
from astropy.table import Table
from astropy.coordinates import match_coordinates_sky

from frb.frb import FRB
from frb.galaxies import frbgalaxy, offsets
from frb.galaxies import photom as frbphotom
try:
    from frb.galaxies import ppxf
except:
    print('WARNING:  ppxf not installed')
from frb.galaxies import nebular
from frb.galaxies import utils as galaxy_utils
from frb.galaxies import hosts
from frb.galaxies import defs as galaxy_defs
from frb.surveys import survey_utils
from frb import utils
import pandas

try:
    from frb.galaxies import cigale
except ModuleNotFoundError:
    warnings.warn("You haven't installed pcigale and won't be able to do that analysis")

try:
    from frb.galaxies import eazy as frbeazy
except:
    warnings.warn("NOT READY FOR EAZY!")

from linetools.spectra.xspectrum1d import XSpectrum1D

db_path = os.getenv('FRB_GDB')
if db_path is None:
    print("Warning, you need to set $FRB_GDB to build hosts")
    #embed(header='You need to set $FRB_GDB')

ebv_method = 'SandF'
fill_value = -999.

# New astrometry
mannings2021_astrom = pandas.read_csv(importlib_resources.files('frb.data.Galaxies.Additional.Mannings2021')/'astrometry_v2.csv')
# Probably will rename this                                        
mannings2021_astrom = mannings2021_astrom[
    (mannings2021_astrom.Filter == 'F160W') | (
        mannings2021_astrom.Filter == 'F110W')].copy()

def chk_fill(value):
    # Masked?
    if isinstance(value,str):
        # Allow for -999 as a string
        try:
            value = float(value)
        except:
            return False
        else:
            return np.isclose(value, fill_value)
    elif isinstance(value,np.ma.core.MaskedConstant):
        return False
    else:
        return np.isclose(value, fill_value)

def assign_z(ztbl_file:str, host:frbgalaxy.FRBHost):
    """Assign a redshift using one of the Galaxy_DB tables


    Args:
        ztbl_file (str): table file
        host (frbgalaxy.FRBHost): host object


    Raises:
        ValueError: [description]
    """
    # Load redshift table
    ztbl = Table.read(ztbl_file, format='ascii.fixed_width')

    z_coord = SkyCoord(ztbl['JCOORD'], unit=(units.hourangle, units.deg))  
    idx, d2d, _ = match_coordinates_sky(host.coord, z_coord, nthneighbor=1)
    if np.min(d2d) > 0.5*units.arcsec:
        raise ValueError("No matching galaxy!")

    # Set redshift 
    host.set_z(ztbl['ZEM'][idx], 'spec')

def parse_survey_match(value) -> dict:
    """Parse the Survey_match column of public_hosts.csv

    Args:
        value (str or float): e.g. 'DECaL:2,VISTA:skip'. Blank (NaN) means
            the nearest source is used for every survey.

    Returns:
        dict: survey name -> 1-based rank by separation (int), or 'skip'
    """
    if not isinstance(value, str) or not value.strip():
        return {}
    choices = {}
    for item in value.split(','):
        survey, choice = item.strip().split(':')
        choice = choice.strip()
        choices[survey.strip()] = 'skip' if choice == 'skip' else int(choice)
    return choices

def load_coord_ref(host_input) -> str:
    """ Grab the reference of the position from a row of the host table

    Args:
        host_input (pandas.core.series.Series): Row of the host table
            It needs the column Coord_ref

    Raises:
        ValueError: The host has no Coord_ref

    Returns:
        str: Reference
    """
    ref = host_input.get('Coord_ref')
    if not isinstance(ref, str) or not ref.strip():
        raise ValueError(f"{host_input.FRB} has no Coord_ref in the host table")
    return ref.strip()


def load_redshift(host_input) -> dict:
    """ Grab the redshift, its type and its reference from a row of the host table

    Args:
        host_input (pandas.core.series.Series): Row of the host table
            It needs the columns z, z_err, z_type, z_ref

    Raises:
        ValueError: The host has a z without its reference, or its type is not
            spec, phot or eff (an effective redshift, for a very nearby host)

    Returns:
        dict: z, z_err (None if there is none), z_type, z_ref.
            Empty if the host has no redshift
    """
    z, z_err = host_input.get('z'), host_input.get('z_err')
    if z is None or not np.isfinite(z):
        return {}
    ref, z_type = host_input.get('z_ref'), host_input.get('z_type')
    if not isinstance(ref, str) or not ref.strip():
        raise ValueError(f"{host_input.FRB} has a z but no z_ref in the host table")
    if z_type not in ['spec', 'phot', 'eff']:
        raise ValueError(f"{host_input.FRB} has a bad z_type in the host table: {z_type}")
    if z_err is None or not np.isfinite(z_err):
        z_err = None
    return {'z': float(z), 'z_err': None if z_err is None else float(z_err),
            'z_type': z_type, 'z_ref': ref.strip()}


def load_path(host_input) -> dict:
    """ Grab P(O|x) and its reference from a row of the host table

    Args:
        host_input (pandas.core.series.Series): Row of the host table
            It needs the columns P_Ox, P_Ox_ref

    Raises:
        ValueError: The host has a P_Ox without its reference

    Returns:
        dict: P_Ox and P_Ox_ref.  Empty if the host has no P_Ox
    """
    P_Ox = host_input.get('P_Ox')
    if P_Ox is None or not np.isfinite(P_Ox):  # A NaN is not valid JSON
        return {}
    ref = host_input.get('P_Ox_ref')
    if not isinstance(ref, str) or not ref.strip():
        raise ValueError(f"{host_input.FRB} has a P_Ox but no P_Ox_ref in the host table")
    return {'P_Ox': float(P_Ox), 'P_Ox_ref': ref.strip()}


def load_flag(host_input, column:str):
    """ Grab a True/False column from a row of the host table

    Args:
        host_input (pandas.core.series.Series): Row of the host table
        column (str): e.g. Spec_scaled

    Raises:
        ValueError: The cell is neither True, False nor blank

    Returns:
        bool: None if the cell is blank, or there is no such column
    """
    value = host_input.get(column)
    if value is None or pandas.isna(value) or not str(value).strip():
        return None
    text = str(value).strip().lower()
    if text in ['true', '1', '1.0', 'yes']:
        return True
    if text in ['false', '0', '0.0', 'no']:
        return False
    raise ValueError(f"{host_input.FRB} has a bad {column} in the host table: {value}")


def search_for_file(projects, references, root:str,
                    prefix='ref', return_last_file=False):
    """ Search for a given data file

    If multiple files are found, the *last* one is returned


    Args:
        projects ([type]): [description]
        references ([type]): [description]
        root (str): [description]
        prefix (str, optional): [description]. Defaults to 'ref'.
        return_last_file (bool, optional): [description]. Defaults to False.


    Returns:
        tuple: bool, str  [file was found?, name of file with path]
    """
    
    found_file = None
    found = False
    for project, ref in zip(projects, references):
        GDB_path = os.path.join(db_path, project, ref)
        if prefix == 'ref':
            filename = os.path.join(GDB_path, ref.lower()+root)
        else:
            filename = os.path.join(GDB_path, prefix+root)
        # Is it there?
        if os.path.isfile(filename):
            found_file = filename
            found = True
    if not found and return_last_file:
        found_file = filename
    #
    return found, found_file
            
def photom_filter(key):
    """ Name of the filter that a key of Host.photom belongs to

    Args:
        key (str): e.g. DECaL_g, DECaL_g_err, DECaL_g_flux_err

    Returns:
        str: e.g. DECaL_g
    """
    for suffix in ['_flux_err', '_flux', '_err', '_ref']:
        if key.endswith(suffix):
            return key[:-len(suffix)]
    return key


def load_survey_photom(frbname, coord, max_sep=0.5*units.arcsec):
    """ Load the survey photometry from the existing JSON file of a host

    Only literature photometry is given a _ref by the build, so the
    magnitudes without one are taken to come from the surveys.  They are
    already corrected for Galactic extinction, with the EBV of the JSON file.


    Args:
        frbname (str): TNS name with the FRB prefix, e.g. FRB20121102A
        coord (astropy.coordinates.SkyCoord): Current host coordinate
        max_sep (Quantity, optional): Largest allowed shift between coord
            and the coordinate of the JSON file

    Raises:
        IOError: There is no JSON file for this host
        ValueError: The host has moved by more than max_sep

    Returns:
        tuple: dict, float
            Photometry items (magnitudes, errors and fluxes) of the surveys;
            E(B-V) of the JSON file (None if it has none)
    """
    json_file = files('frb').joinpath('data', 'Galaxies', frbname[3:],
                                      f'{frbname}_host.json')
    if not os.path.isfile(str(json_file)):
        raise IOError(f"keep_photom needs an existing JSON file: {json_file}")
    with open(str(json_file), encoding='utf-8') as f:
        old = json.load(f)
    # The photometry and EBV hold for the old position only
    sep = coord.separation(SkyCoord(old['ra'], old['dec'], unit='deg'))
    if sep > max_sep:
        raise ValueError(f"The host of {frbname} moved by {sep.to('arcsec'):.2f}. "
                         "Build it without keep_photom, to query the surveys again.")
    photom = old.get('photom', {})
    survey_photom = {key: value for key, value in photom.items()
                     if key != 'EBV' and photom_filter(key)+'_ref' not in photom}
    return survey_photom, photom.get('EBV')


def load_morphology(frbname, z):
    """ Load the morphology from the existing JSON file of a host

    For hosts whose Galfit file is lost.

    Args:
        frbname (str): TNS name with the FRB prefix, e.g. FRB20121102A
        z (float): Current host redshift (None if there is none)

    Raises:
        IOError: There is no JSON file for this host
        ValueError: The JSON file has no morphology, or the redshift has
            changed (reff_kpc depends on it)

    Returns:
        dict: The morphology, unchanged
    """
    json_file = files('frb').joinpath('data', 'Galaxies', frbname[3:],
                                      f'{frbname}_host.json')
    if not os.path.isfile(str(json_file)):
        raise IOError(f"keep_morphology needs an existing JSON file: {json_file}")
    with open(str(json_file), encoding='utf-8') as f:
        old = json.load(f)
    if not old.get('morphology'):
        raise ValueError(f"keep_morphology: no morphology in {json_file}")
    old_z = old.get('redshift', {}).get('z')
    if (z is None) != (old_z is None) or (z is not None and not np.isclose(z, old_z, rtol=1e-6)):
        raise ValueError(f"The redshift of the host of {frbname} changed from {old_z} to {z}. "
                         "keep_morphology would keep the old reff_kpc.")
    return old['morphology']


def load_lit_morphology(lit_tbls, Host):
    """ Load a published Galfit fit from the literature (*_morphology.csv)

    Only for hosts without a fit of our own. The effective radius in the unit
    that the paper does not give is calculated from the other one.
    A blank value is skipped. Errors: -999 = no error (also for a blank error)

    Args:
        lit_tbls (pandas.DataFrame): Overview of the literature tables
        Host (frb.galaxies.frbgalaxy.FRBGalaxy): Its coordinates and redshift are used

    Returns:
        dict: The morphology; empty if no table has this host
    """
    morph = {}
    for kk in range(len(lit_tbls)):
        lit_entry = lit_tbls.iloc[kk]
        if 'morphology' not in lit_entry.Table:
            continue
        lit_tbl = read_lit_table(lit_entry, coord=Host.coord)
        if lit_tbl is None:
            continue
        if morph:
            raise ValueError(f"{lit_entry.Table}: this host has a second morphology in the literature")
        for errkey in [key for key in lit_tbl.keys() if key.endswith('_err')]:
            key = errkey[:-len('_err')]
            value, err = lit_tbl[key].data[0], lit_tbl[errkey].data[0]
            if np.ma.is_masked(value) or not np.isfinite(value) or chk_fill(value):
                continue
            if np.ma.is_masked(err) or not np.isfinite(err):
                err = fill_value
            morph[key], morph[errkey] = float(value), float(err)
        morph['reff_ref'] = lit_entry.Reference
        # The other unit
        if Host.z is not None:
            scale = Host.cosmo.kpc_proper_per_arcmin(Host.z).to('kpc/arcsec').value
            for have, need, factor in (('reff_ang', 'reff_kpc', scale), ('reff_kpc', 'reff_ang', 1/scale)):
                if have in morph and need not in morph:
                    err = morph[have+'_err']
                    morph[need] = morph[have]*factor
                    morph[need+'_err'] = err if chk_fill(err) else err*factor
    return morph


def read_lit_table(lit_entry, coord=None):
    """ Reade a literature table


    Args:
        lit_entry (pandas row): Row of the overview table
        coord (astropy.coordiantes.SkyCoord, optional): Coordinate
            for the galaxy of interest. Defaults to None.


    Raises:
        ValueError: [description]


    Returns:
        astropy.table.Table: table of literature data
    """
    literature_path = importlib_resources.files('frb.data.Galaxies.Literature')
    lit_file = literature_path/lit_entry.Table
    if lit_entry.Format == 'csv':
        lit_tbl = Table.from_pandas(pandas.read_csv(lit_file))
    else:
        lit_tbl = Table.read(lit_file, format=lit_entry.Format)
    
    # 
    if coord is not None:
        tbl_coord = SkyCoord(ra=lit_tbl['ra'], dec=lit_tbl['dec'], unit='deg')
        sep = coord.separation(tbl_coord)
        match = sep < 1*units.arcsec
        nmatch = np.sum(match)
        if nmatch == 0:
            return None
        elif nmatch == 1:
            idx = int(np.where(match)[0][0])
            return lit_tbl[idx:idx+1]
        else:
            embed(header="Multiple matches in literature table!")
            raise ValueError("More than one match in the table!!!")
    else:
        # Return
        return lit_tbl

def run(host_input:pandas.core.series.Series, 
        build_ppxf:bool=False, 
        lit_refs:str=None,
        skip_surveys:bool=False,
        keep_photom:bool=False,
        keep_morphology:bool=False,
        build_cigale:bool=False, is_host:bool=True,
        override:bool=False, out_path:str=None,
        outfile:str=None):
    """Main method for generating a Host JSON file


    Args:
        host_input (pandas.core.series.Series): Row of the CVS file
            providing the host inputs.  If its Spec_scaled column is False
            (the spectrum was not scaled to the integrated photometry),
            SFR_nebular is written as a lower limit (SFR_nebular_err = -998).
            If its Skip_SFR_nebular column is True (the paper calls the SFR
            unreliable), SFR_nebular is not computed from the lines.
        build_ppxf (bool, optional): Run pPXF?. Defaults to False.
        lit_refs (str, optional): File of literature references. Defaults to None.
        build_cigale (bool, optional): Run CIGALE?. Defaults to False.
            NOT IMPLEMENTED (yet, but maybe never)
        is_host (bool, optional): Object is a Host, as opposed
            to a neighboring/foreground galaxy. Defaults to True.
        override (bool, optional): Attempt to over-ride errors. 
            Mainly for time-outs of public data. Defaults to False.
        outfile (str, optional): Over-ride default outfile [not recommended; mainly for testing]
        out_path (str, optional): Over-ride default outfile [not recommended; mainly for testing]
        skip_surveys (bool, optional): 
            Skip the survey data.  Useful for testing. Defaults to False.
        keep_photom (bool, optional):
            Do not query the surveys, but keep the survey photometry (and the
            EBV) of the existing JSON file.  The literature photometry is read
            again from the tables.  Survey_match has no effect.  Without an
            EBV in the JSON file, IRSA is queried for it.
            Only for hosts. Defaults to False.
        keep_morphology (bool, optional):
            Do not read a Galfit file, but keep the morphology of the existing
            JSON file.  For hosts whose Galfit file is lost.  No effect on a
            host without a Galfit_filter.  Only for hosts. Defaults to False.



    Raises:
        e: [description]
        ValueError: [description]; also if a reference is missing
    """

    frbname = utils.parse_frb_name(host_input.FRB)
    print("--------------------------------------")
    print(f"Building Host galaxy for {frbname}")
    gal_coord = SkyCoord(host_input.Coord, frame='icrs')

    # Instantiate
    Frb = FRB.by_name(frbname)
    Host = frbgalaxy.FRBHost(gal_coord.ra.value, 
                             gal_coord.dec.value, 
                             Frb)
    Host.coord_ref = load_coord_ref(host_input)

    # File root
    file_root = Host.name if is_host else utils.name_from_coord(Host.coord)
    project_list = host_input.Projects.split(',') if isinstance(
        host_input.Projects,str) else []
    ref_list = host_input.References.split(',') if isinstance(
        host_input.References,str) else []
    assert len(project_list) == len(ref_list)

    # UPDATE RA, DEC, OFFSETS
    offsets.incorporate_hst(mannings2021_astrom, Host)

    '''
    # Load redshift table
    assign_z()
    '''

    # Redshift.  A host without one gets no redshift section
    redshift = load_redshift(host_input)
    if redshift:
        # An effective redshift is used like a spectroscopic one
        Host.set_z(redshift['z'], 'phot' if redshift['z_type'] == 'phot' else 'spec',
                   err=redshift['z_err'])
        Host.redshift['z_type'] = redshift['z_type']
        Host.redshift['z_ref'] = redshift['z_ref']

    # ####################
    # Photometry

    search_r = 1 * units.arcsec

    # Survey data from the existing JSON file?
    old_photom, old_EBV = {}, None
    if keep_photom:
        if not is_host:
            raise ValueError("keep_photom only works for hosts")
        old_photom, old_EBV = load_survey_photom(frbname, gal_coord)
        nkeep = len({photom_filter(key) for key in old_photom})
        print(f"Keeping {nkeep} survey magnitudes from the JSON file; no survey is queried")

    # Survey data
    if not skip_surveys and not keep_photom:
        try:
            inside = survey_utils.in_which_survey(Frb.coord)
        except (requests.exceptions.ConnectionError, requests.exceptions.ReadTimeout) as e:  # Catches time-out from survey issues
            if override:
                print("Survey timed out.  You should re-run it sometime...")
                inside = {}
            else:
                raise e
    else:
        inside = {}

    # Which source to take when a survey has several within search_r
    survey_match = parse_survey_match(getattr(host_input, 'Survey_match', None))

    # Loop on em
    merge_tbl = None
    for key in inside.keys():
        # Skip?
        if key in ['NVSS', 'FIRST', 'WENSS'] or not inside[key]:
            continue
        if survey_match.get(key) == 'skip':
            print(f"Skipping survey {key} (Survey_match)")
            continue

        # Slurp
        survey = survey_utils.load_survey_by_name(key,
                                                    gal_coord,
                                                    search_r)
        srvy_tbl = survey.get_catalog()#print_query=True)

        if srvy_tbl is None or len(srvy_tbl) == 0:
            continue
        elif len(srvy_tbl) > 1:
            if override:
                warnings.warn(f"There was more than 1 galaxy for this FRB for survey: {key}")
                print("Proceeding without using this survey")
                continue
            else:
                # Take the nearest source, unless Survey_match says otherwise
                srvy_tbl = srvy_tbl[np.argsort(gal_coord.separation(
                    SkyCoord(srvy_tbl['ra'], srvy_tbl['dec'], unit='deg')))]
                rank = survey_match.get(key, 1)
                if rank > len(srvy_tbl):
                    raise ValueError(f"Survey_match asks for source {rank} of {key}, "
                                     f"but only {len(srvy_tbl)} were found")
                print(f"Found {len(srvy_tbl)} sources in {key}; taking number {rank} by separation")
                srvy_tbl = srvy_tbl[rank-1:rank]
        warnings.warn("We need a way to reference the survey")
        # clean_cat adds a separation column to every survey; it is not
        # photometry, and hstack-ing it from 3+ surveys raises TableMergeError
        if 'separation' in srvy_tbl.colnames:
            srvy_tbl.remove_column('separation')
        # Merge
        if merge_tbl is None:
            merge_tbl = srvy_tbl
            merge_tbl['Name'] = file_root
        else:
            merge_tbl = frbphotom.merge_photom_tables(srvy_tbl, merge_tbl)

    # The frb.surveys catalogs flag an upper limit with an error of -99;
    # the host photometry uses 999 (see galaxies/defs.py)
    if merge_tbl is not None:
        for key in merge_tbl.keys():
            if key in galaxy_defs.valid_filters and key+'_err' in merge_tbl.keys():
                limit = np.isclose(merge_tbl[key+'_err'], -99.) & (
                    merge_tbl[key] > galaxy_defs.PHOTOM_MISSING_MAX)
                merge_tbl[key+'_err'][limit] = 999.

    # Literature time
    if lit_refs is None:
        lit_refs = importlib_resources.files('frb.data.Galaxies.Literature')/'all_refs.csv'
    lit_tbls = pandas.read_csv(lit_refs, comment='#')

    for kk in range(len(lit_tbls)):
        lit_entry = lit_tbls.iloc[kk]
        if 'photom' not in lit_entry.Table:
            continue
        # Load table
        sub_tbl = read_lit_table(lit_entry, coord=Host.coord)
        #embed(header='Check the table 298')
        if sub_tbl is not None:
            # Add References, unless the value is masked
            for key in sub_tbl.keys():
                if 'err' in key and not chk_fill(sub_tbl[key].data[0]):
                    newkey = key.replace('err', 'ref')
                    sub_tbl[newkey] = lit_entry.Reference
            # Merge?
            if merge_tbl is not None:
                for key in sub_tbl.keys():
                    if key == 'Name':
                        continue
                    if key in merge_tbl.keys() and not chk_fill(sub_tbl[key].data[0]):
                        merge_tbl[key] = sub_tbl[key]
                    else:
                        if not chk_fill(sub_tbl[key].data[0]):
                            merge_tbl[key] = sub_tbl[key]
            else:
                merge_tbl = sub_tbl
                merge_tbl.remove_column('Name')
                merge_tbl['Name'] = file_root

    # Masked entries mean no measurement.  Without a survey table to merge
    #   with, they have not been filled
    if keep_photom and merge_tbl is not None:
        for key in list(merge_tbl.keys()):
            if np.ma.is_masked(merge_tbl[key][0]):
                merge_tbl.remove_column(key)

    # Remove NSC for now
    if merge_tbl is not None:
        for key in merge_tbl.keys():
            if 'NSC' in key:
                merge_tbl.remove_column(key)
                print(f"Removing NSC column: {key}")
    # Remove bad photometry (e.g. a shredded survey detection)
    bad_photom = getattr(host_input, 'Bad_photom', None)
    if merge_tbl is not None and isinstance(bad_photom, str):
        for filt in bad_photom.split(','):
            for key in [filt, filt+'_err', filt+'_ref']:
                if key in merge_tbl.keys():
                    merge_tbl.remove_column(key)
            print(f"Removing bad photometry: {filt}")
    # Same for the photometry kept from the JSON file, which also gives way
    #   to the literature
    if keep_photom:
        drop = bad_photom.split(',') if isinstance(bad_photom, str) else []
        if merge_tbl is not None:
            drop += [key for key in merge_tbl.keys() if key in galaxy_defs.valid_filters
                     and merge_tbl[key][0] > galaxy_defs.PHOTOM_MISSING_MAX]
        Host.photom.update({key: value for key, value in old_photom.items()
                            if photom_filter(key) not in drop and 'NSC' not in key})
        if old_EBV is not None:
            Host.photom['EBV'] = old_EBV
    # Finish
    if merge_tbl is not None:
        # Dust correct
        EBV = old_EBV if old_EBV is not None else nebular.get_ebv(gal_coord)['meanValue']
        code = frbphotom.correct_photom_table(merge_tbl, EBV, Host.name)

        if code == -1:
            raise ValueError("Bad extinction correction!")
        # Parse
        Host.parse_photom(merge_tbl, EBV=EBV)
    elif 'EBV' not in Host.photom:
        # No photometry to correct, but the JSON still has the Galactic E(B-V)
        print(f"No photometry for {file_root}")
        Host.photom['EBV'] = nebular.get_ebv(gal_coord)['meanValue']

    # CIGALE
    found_cigale, cigale_file = search_for_file(
        project_list, ref_list, '_CIGALE.fits',
        prefix=file_root,
        return_last_file=build_cigale)


    if cigale_file is not None:
        sfh_file = cigale_file.replace('CIGALE', 'CIGALE_SFH')

    if build_cigale:
        embed(header='251 -- not ready for this!')
        # Prep
        cut_photom = Table()
        # Cut me!
        for key in Host.photom.keys():
            cut_photom[key] = [host191001.photom[key]]
        # Run
        cigale.host_run(host191001, cut_photom=cut_photom, cigale_file=cigale_file)
        found_cigale = True

    # Parse
    if found_cigale:
        print(f"Slupring in CIGALE outputs from {cigale_file}")
        Host.parse_cigale(cigale_file, sfh_file=sfh_file)
    else:
        print(f"No CIGALE file to read for {file_root}")

    # PPXF
    found_ppxf, ppxf_results_file = search_for_file(
        project_list, ref_list, '_ppxf.ecsv',
        prefix=file_root+f'_{host_input.Spectrum}',
        return_last_file=build_ppxf)
    #ppxf_results_file = os.path.join(GDB_path, 
    #                           Host.name+f'_{host_input.Spectrum}_ppxf.ecsv')
    if ppxf_results_file is not None:
        spec_file = ppxf_results_file.replace('ecsv', 'fits')

    if build_ppxf:
        meta, spectrum = Host.get_metaspec(instr=host_input.Spectrum)
        R = meta['R']
        gaps_str = host_input.ppxf_cuts.split(';')
        gaps = []
        for gap in gaps_str:
            gaps.append([float(item) for item in gap.split(',')])

        # Correct for Galactic extinction
        ebv = float(nebular.get_ebv(Host.coord)['meanValue'])
        print(f'Correcting the spectrum for Galactic extinction with reddening E(B-V)={ebv}')
        new_spec = galaxy_utils.deredden_spec(spectrum, ebv)

        # Run it
        ppxf.run(new_spec, R, host_input.z, 
                 results_file=ppxf_results_file, 
                 spec_fit=spec_file,
                 gaps=gaps, chk=True)
        found_ppxf = True
    # Load
    if found_ppxf:
        print(f"Slurping in pPXF outputs from {ppxf_results_file}")
        Host.parse_ppxf(ppxf_results_file)
    else:
        print(f"No pPXF file to read for {file_root}")

    # Slurp in literature Nebular
    #   Unlike the photometry tables, these are NOT corrected for Galactic
    #   extinction here; the tables must already be corrected (as pPXF is).
    #   tendulkar2017 and marcote2020 were corrected when the tables were made.
    #   A blank flux is skipped.  Errors: 999 = upper limit, -999 = no error
    #   (also for a blank error); see galaxies/defs.py
    for kk in range(len(lit_tbls)):
        lit_entry = lit_tbls.iloc[kk]
        if 'nebular' not in lit_entry.Table:
            continue
        # Load table
        lit_tbl = read_lit_table(lit_entry, coord=Host.coord)
        if lit_tbl is None:
            continue
        # Fill me in 
        for key in lit_tbl.keys():
            if key.endswith('_err'):
                line = key[:-len('_err')]
                # Skip lines not measured for this host
                flux = lit_tbl[line].data[0]
                if np.ma.is_masked(flux) or not np.isfinite(flux) or chk_fill(flux):
                    continue
                err = lit_tbl[key].data[0]
                if np.ma.is_masked(err) or not np.isfinite(err):
                    err = fill_value
                Host.neb_lines[key] = float(err)
                Host.neb_lines[line+'_ref'] = lit_entry.Reference
                Host.neb_lines[line] = float(flux)

    # Remove bad lines
    if isinstance(host_input.Bad_EM_lines, str):
        lines = host_input.Bad_EM_lines.split(',')
        # A missing line means that its source (usually the pPXF file) was not
        #   read.  Stop, or the host would be written without its lines
        missing = [line for line in lines if line not in Host.neb_lines.keys()]
        if len(missing) > 0:
            folders = [os.path.join(db_path, project, ref)
                       for project, ref in zip(project_list, ref_list)]
            raise ValueError(
                f"{file_root}: Bad_EM_lines {missing} not among the lines read: "
                f"{[key for key in Host.neb_lines.keys() if not key.endswith(('_err', '_ref'))]}. "
                f"pPXF file: {ppxf_results_file if found_ppxf else 'NOT FOUND'}. "
                f"Folders searched: {folders}; "
                f"not on disk: {[item for item in folders if not os.path.isdir(item)]}")
        for line in lines:
            Host.neb_lines.pop(line)
            Host.neb_lines.pop(line+'_err', None)

    # AV
    balmer = [line for line in ['Halpha', 'Hbeta'] if line in Host.neb_lines.keys()]
    limits = [line for line in balmer if nebular.is_upper_limit(Host.neb_lines, line)]
    if len(balmer) == 2 and len(limits) > 0:
        print(f"Upper limit on {limits} for {file_root}: no AV from its lines")
    elif len(balmer) == 2:
        # A strongly negative AV points to a bad line rather than to noise
        AV_raw = float(np.ravel(nebular.calc_dust_extinct(Host.neb_lines, 'Ha/Hb'))[0])
        if AV_raw < -0.5:
            print(f"WARNING: AV={AV_raw:.2f} from Ha/Hb for {file_root}; check the line fluxes (Bad_EM_lines)")
        # Do not allow a negative dust correction
        Host.calc_nebular_AV('Ha/Hb', min_AV=0.)

    # SFR
    if Host.z is None:
        print(f"No redshift for {file_root}: no SFR from its lines")
    elif load_flag(host_input, 'Skip_SFR_nebular'):
        print(f"Skip_SFR_nebular is True for {file_root}: no SFR from its lines")
    elif len(balmer) > 0:
        # Halpha comes first
        Host.calc_nebular_SFR({'Halpha': 'Ha', 'Hbeta': 'Hb'}[balmer[0]])
        if balmer[0] in limits:
            Host.derived['SFR_nebular_err'] = 999.

    # Galfit
    if keep_morphology and isinstance(host_input.Galfit_filter, str):
        if not is_host:
            raise ValueError("keep_morphology only works for hosts")
        Host.morphology.update(load_morphology(frbname, Host.z))
        print("Keeping the morphology from the JSON file; no Galfit file is read")
    elif isinstance(host_input.Galfit_filter, str):
        found_galfit, galfit_file = search_for_file(
            project_list, ref_list, '_galfit.fits',
            prefix=file_root+'_'+host_input.Galfit_filter)
        if not found_galfit:
            # Look for galight
            found_galfit, galfit_file = search_for_file(
                project_list, ref_list, '_galight.json',
                prefix=file_root+'_'+host_input.Galfit_filter)
            if not found_galfit:
                embed(header='Check 450')
                raise IOError(f"Galfit file with filter {host_input.Galfit_filter} not found!")
        print(f"Galfit analysis slurped in via: {galfit_file}")
        Host.parse_galfit(galfit_file)
    else:
        print("Galfit analysis not enabled")
        # A published fit?
        Host.morphology.update(load_lit_morphology(lit_tbls, Host))

    # Derived from literature
    for kk in range(len(lit_tbls)):
        lit_entry = lit_tbls.iloc[kk]
        if 'derived' not in lit_entry.Table:
            continue
        # Load table
        lit_tbl = read_lit_table(lit_entry, coord=Host.coord)
        if lit_tbl is None:
            continue
        # Fill me in 
        for key in lit_tbl.keys():
            # Handle multiple approaches to errors
            for err_type in galaxy_defs.allowed_errors:
                if err_type in key and '_uperr' not in key: 
                    valkey = key.replace(err_type, '')
                    refkey = valkey+'_ref'
                    # Skip quantities not measured for this host
                    val = float(lit_tbl[valkey].data[0])
                    if not np.isfinite(val) or chk_fill(val):
                        continue
                    # Scrub any existing!
                    if valkey in Host.derived.keys():
                        Host.derived.pop(valkey)
                        for err_type in galaxy_defs.allowed_errors:
                            errkey = valkey+err_type
                            if errkey in Host.derived.keys():
                                Host.derived.pop(errkey)
                    if refkey in Host.derived.keys():
                        Host.derived.pop(refkey)
                    # Fill
                    Host.derived[valkey] = float(lit_tbl[valkey].data[0])
                    Host.derived[refkey] = lit_entry.Reference
                    # Errors.  Leave out the empty ones (a NaN is not valid JSON)
                    errkeys = [key]
                    if '_loerr' in key:
                        errkeys.append(key.replace('lo', 'up'))
                    for errkey in errkeys:
                        err = float(lit_tbl[errkey].data[0])
                        if np.isfinite(err):
                            Host.derived[errkey] = err

    # Nebular SFR lower limit: the spectrum was not scaled to the photometry
    #   An upper limit is not turned into a lower limit
    if load_flag(host_input, 'Spec_scaled') is False and 'SFR_nebular' in Host.derived.keys():
        if np.isclose(Host.derived.get('SFR_nebular_err', fill_value), 999.):
            print(f"WARNING: Spec_scaled is False for {file_root}, but SFR_nebular is an upper limit; it stays one")
        else:
            print("Spec_scaled is False: flagging SFR_nebular as a lower limit (_err = -998)")
            for key in ['SFR_nebular_loerr', 'SFR_nebular_uperr']:
                Host.derived.pop(key, None)
            Host.derived['SFR_nebular_err'] = -998.

    # Add PATH
    if is_host:
        Host.path.update(load_path(host_input))

    # Vet all
    assert Host.vet_all()
    #try:
    #    assert Host.vet_all()
    #except AssertionError as e:
    #    embed(header='Host galaxy failed vetting! 494')

    # Write
    if out_path is None:
        out_path = str(files('frb').joinpath('data', 'Galaxies', frbname[3:]))
    if outfile is None:
        outfile = None if is_host else \
            utils.name_from_coord(Host.coord) + '.json'
        #utils.name_from_coord(Host.coord) + '_{}.json'.format(frbname)
    Host.write_to_json(path=out_path, outfile=outfile)


def main(frbs:list, options:str=None, hosts_file:str=None, lit_refs:str=None,
         override:bool=False, outfile:str=None, out_path:str=None):
    """ Driver of the analysis


    Args:
        frbs (list): [description]
        options (str, optional): Any of cigale, ppxf, skip_surveys,
            keep_photom, keep_morphology (see run()), comma separated. Defaults to None.
        hosts_file (str, optional): [description]. Defaults to None.
        lit_refs (str, optional): [description]. Defaults to None.
        override (bool, optional): [description]. Defaults to False.
        outfile (str, optional): [description]. Defaults to None.
            Here for testing
        out_path (str, optional): [description]. Defaults to None.
            Here for testing
    """
    # Options
    build_cigale, build_ppxf, skip_surveys, keep_photom = False, False, False, False
    keep_morphology = False
    if options is not None:
        if 'cigale' in options:
            build_cigale = True
        if 'ppxf' in options:
            build_ppxf = True
        if 'skip_surveys' in options:
            skip_surveys = True
        if 'keep_photom' in options:
            keep_photom = True
        if 'keep_morphology' in options:
            keep_morphology = True

    # Read public host table
    host_tbl = hosts.load_host_tbl(hosts_file=hosts_file)

    # Loop me
    if frbs == 'all':
        embed(header='Generate code to (i) load up the FRB table; (ii) generate a list')
    elif isinstance(frbs, list):
        pass

    # Check the references of all of them before writing the first JSON
    names = [utils.parse_frb_name(frb, prefix='') for frb in frbs]
    for _, row in host_tbl[host_tbl.FRB.isin(names)].iterrows():
        load_coord_ref(row)
        load_redshift(row)
        load_path(row)
        load_flag(row, 'Spec_scaled')
        load_flag(row, 'Skip_SFR_nebular')

    for frb in frbs:
        frb_name = utils.parse_frb_name(frb, prefix='')
        print(f'Working on {frb_name}')
        mt_idx = host_tbl.FRB == frb_name
        idx = np.where(mt_idx)[0].tolist()
        # Check
        if len(idx) == 0:
            print(f"Skipping {frb_name} as it is not in the public host table")
        # Loop on em
        is_host = True
        # Do it!
        for ii in idx:
            run(host_tbl.iloc[ii], 
                build_cigale=build_cigale, build_ppxf=build_ppxf,
                skip_surveys=skip_surveys, keep_photom=keep_photom,
                keep_morphology=keep_morphology,
                is_host=is_host, lit_refs=lit_refs, override=override,
                outfile=outfile, out_path=out_path)
            # Any additional ones are treated as candidates
            is_host = False

    # 
    print("All done!")

# Run em all
#  frb_build Hosts --frb 20181112A
# Gordon+23 hosts: frb_build Hosts --frb 20121102A,20180301A,20180916B,20180924B,20181112A,20190102C,20190520B,20190608B,20190611B,20190711A,20190714A,20191001A,20200430A,20200906A,20201124A,20210117A,20210320C,20210410D,20210807D,20211127I,20211203C,20211212A,20220105A
