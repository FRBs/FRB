"""Check that $FRB_GDB has the files that a batch of host builds needs.

    python website/check_gdb.py pilot
    python website/check_gdb.py 5

Reads build_batches.csv, and looks for each file in the folders where the
build looks. Prints the files that are missing, and the hosts that can be
built, with one list for `frb_build Hosts --frb` for each set of options. The
exit code is 1 if a file is missing. It reads only; the standard library is
enough.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def candidates(entry):
    """File names of one entry of gdb_files, e.g. 'X_galfit.fits or _galight.json'"""
    first, *others = [part.strip() for part in entry.split(' or ')]
    return [first] + [first.replace('_galfit.fits', other) for other in others]


def main(batch):
    root = os.environ['FRB_GDB']
    with open(os.path.join(HERE, 'build_batches.csv'), newline='', encoding='utf-8') as f:
        rows = [row for row in csv.DictReader(f) if row['batch'] == batch]
    if not rows:
        sys.exit(f'No batch {batch} in build_batches.csv')

    ready, n_missing = {}, 0
    for row in rows:
        folders = [item.strip() for item in row['gdb_folders'].split(';') if item.strip()]
        missing = []
        for entry in filter(None, (item.strip() for item in row['gdb_files'].split(';'))):
            if not any(os.path.isfile(os.path.join(root, folder, name))
                       for folder in folders for name in candidates(entry)):
                missing.append(entry)
        for entry in missing:
            print(f"MISSING  {row['FRB']}: {entry}, in {' or '.join(folders)}")
        n_missing += len(missing)
        if not missing:
            ready.setdefault(row['options'], []).append(row['FRB'])

    print(f'Batch {batch}: {sum(map(len, ready.values()))} of {len(rows)} hosts have all their files')
    for options, names in ready.items():
        print(f"{options or '(no option)'}: {','.join(names)}")
    return 1 if n_missing else 0


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
