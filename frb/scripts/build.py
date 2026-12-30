#!/usr/bin/env python
"""
Build FRB bits and pieces
"""

def parser(options=None):
    import argparse
    # Parse
    parser = argparse.ArgumentParser(description='Build parts of the CASBAH database; Output_dir = $CASBAH_GALAXIES [v1.1]')
    parser.add_argument("item", type=str, help="Item to build ['FRBs', 'Hosts', 'specDB', 'FG', 'PATH']. Case insensitive")
    parser.add_argument("--flag", type=str, default='all', help="Flag passed to the build")
    parser.add_argument("--options", type=str, help="Options for the build, e.g. fg/host building (cigale,ppxf,skip_surveys,keep_photom,keep_morphology); PATH (write_indiv)")
    parser.add_argument("--frb", type=str, help="Full TNS FRB name, list or CSV file with column TNS, e.g. FRB20191001A,20191001A")
    parser.add_argument("--data_file", type=str, help="Alternate file for data than the default (public)")
    parser.add_argument("--lit_refs", type=str, help="Alternate file for literature sources than all_refs.csv")
    parser.add_argument("--out_path", type=str, help="Folder for the JSON files of FRBs and Hosts, instead of the one in the Repo. It is created if needed")
    parser.add_argument("--override", default=False, action='store_true',
                        help="Over-ride errors (as possible)? Not recommended")

    if options is None:
        pargs = parser.parse_args()
    else:
        pargs = parser.parse_args(options)
    return pargs


def main(pargs):
    """ Run
    """
    import os
    import warnings
    import pandas
    from frb.builds import build_specdb
    from frb.builds import build_frbs
    from frb.builds import build_hosts
    from frb.builds import build_fg
    from frb.builds import build_path

    # Parse
    item = pargs.item.lower()
    if pargs.out_path is not None and item not in ['frbs', 'hosts']:
        raise IOError("--out_path is only for FRBs and Hosts")
    if item in ['frbs', 'hosts']:
        if pargs.frb is None:
            print("You must specify --frb")
            return
        # Text file?
        if pargs.frb.endswith('.txt'):
            frbs = []
            with open(pargs.frb, 'r') as f:
                for line in f:
                    frbs.append(line.strip())
        elif pargs.frb.endswith('.csv'):
            # Read from TNS column
            df = pandas.read_csv(pargs.frb)
            frbs = df.TNS.values.tolist()
        else:
            frbs = pargs.frb.split(',')
            frbs = [ifrb.strip() for ifrb in frbs]
        if pargs.out_path is not None:
            os.makedirs(pargs.out_path, exist_ok=True)
        if item == 'frbs':
            build_frbs.main(frbs, data_file=pargs.data_file, out_path=pargs.out_path)
        else:
            build_hosts.main(frbs, options=pargs.options, 
                             hosts_file=pargs.data_file,
                             lit_refs=pargs.lit_refs,
                             override=pargs.override,
                             out_path=pargs.out_path)
    elif item == 'specdb':
        build_specdb.main(inflg=pargs.flag)
    elif item == 'fg':
        build_fg.main(inflg=pargs.flag, options=pargs.options)
    elif item == 'path':
        build_path.main(options=pargs.options, frb=pargs.frb)
    else:
        raise IOError("Bad build item {:s}".format(item))


def cli():
    main(parser())

