"""Compare the JSONs of a staging folder with the committed ones, and copy
into the Repo only those that passed.

    python3 website/build_audit.py $FRB_STAGE                    # audit only
    python3 website/build_audit.py $FRB_STAGE --names all        # and list what was not built
    python3 website/build_audit.py $FRB_STAGE --promote          # audit, then copy

The reference is the JSON in git (HEAD), not the file on disk. Every key that
differs is sorted with build_expected.csv:

    expected     the staged value is the expected one
    unexpected   a change that is not in the list, or another value than expected
    missing      expected, but the staged JSON still has the old value
    review       cannot be predicted (new survey query); read it by hand
    ignored      only with --no-gdb: a pPXF, CIGALE or Galfit value that is lost

A JSON passes if it is valid (no NaN), and has nothing unexpected or missing.
One with review entries also has to be named with --reviewed.

--promote copies the JSONs that passed over those in frb/data/, and lists the
others. It does not commit. It refuses a JSON whose file in the Repo has
changes that are not committed.

The report is written to website/build_reports/<name of the staging folder>.md,
or to --report. The exit code is 0 if every JSON passed, 1 if not.
Only the standard library is needed.
"""
import argparse
import csv
import json
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from build_expected import flatten, quantity_of, same   # noqa: E402

ROOT = os.path.dirname(HERE)
EXPECTED = os.path.join(HERE, 'build_expected.csv')
STAGED_NAME = re.compile(r'^FRB(\d{8}[A-Z]+)(_host)?\.json$')
GDB_SECTIONS = ('neb_lines', 'derived', 'morphology')
ABSENT = object()


# ---------------------------------------------------------------------- input
def repo_path(kind, name):
    """Path of a JSON from the root of the Repo"""
    if kind == 'frb':
        return f'frb/data/FRBs/FRB{name}.json'
    return f'frb/data/Galaxies/{name}/FRB{name}_host.json'


def committed(paths, rev):
    """{path: bytes, or None if it is not in this revision}"""
    out = {}
    proc = subprocess.run(['git', '-C', ROOT, 'cat-file', '--batch'], check=True, capture_output=True,
                          input='\n'.join(f'{rev}:{p}' for p in paths).encode())
    data, pos = proc.stdout, 0
    for path in paths:
        end = data.index(b'\n', pos)
        header = data[pos:end].decode()
        pos = end + 1
        if header.endswith('missing'):
            out[path] = None
            continue
        size = int(header.split()[-1])
        out[path] = data[pos:pos+size]
        pos += size + 1
    return out


def strict_json(raw):
    """Parse a JSON; NaN, Infinity and repeated keys are errors"""
    def constant(text):
        raise ValueError(f'{text} is not valid JSON')

    def pairs(items):
        keys = [k for k, _ in items]
        if len(set(keys)) != len(keys):
            raise ValueError(f'repeated key: {[k for k, c in Counter(keys).items() if c > 1]}')
        return dict(items)

    dct = json.loads(raw.decode('utf-8'), parse_constant=constant, object_pairs_hook=pairs)
    if not isinstance(dct, dict):
        raise ValueError('not a dictionary')
    return dct


def load_expected(path):
    """{(kind, FRB): {key: row}}, with the values decoded"""
    out = defaultdict(dict)
    with open(path, newline='', encoding='utf-8') as f:
        for row in csv.DictReader(f):
            for side in ('old', 'new'):
                row[side] = json.loads(row[side]) if row[side] else ABSENT
            out[row['kind'], row['FRB']][row['key']] = row
    return out


# ---------------------------------------------------------------------- audit
def equal(key, a, b):
    if a is ABSENT or b is ABSENT:
        return a is b
    return same(key, a, b)


def show(value):
    if value is ABSENT:
        return '(none)'
    text = json.dumps(value)
    return text if len(text) <= 90 else text[:87] + '...'


def audit_one(old, new, rows, no_gdb=False):
    """Sort the differences of one JSON. Returns a list of (status, key, old, new, note)"""
    old, new = flatten(old), flatten(new)
    out = []
    for key in sorted(set(old) | set(new) | {k for k in rows if k != 'photom.*'}):
        a, b, row = old.get(key, ABSENT), new.get(key, ABSENT), rows.get(key)
        if row is None:
            if equal(key, a, b):
                continue
            head = key.split('.')[0]
            base = re.sub(r'(_flux)?(_err|_loerr|_uperr)?$', '', key)
            if head == 'photom' and 'photom.*' in rows:
                out.append(('review', key, a, b, rows['photom.*']['source']))
            elif no_gdb and b is ABSENT and head in GDB_SECTIONS and base+'_ref' not in old:
                out.append(('ignored', key, a, b, 'needs $FRB_GDB'))
            else:
                out.append(('unexpected', key, a, b, 'not in build_expected.csv'))
        elif equal(key, b, row['new']):
            if not equal(key, a, b):         # else it was already in the Repo
                out.append(('expected', key, a, b, row['source']))
        elif equal(key, a, b):
            code = f"needs the code of prompt {row['needs_code']}" if row['needs_code'] else row['source']
            out.append(('missing', key, a, row['new'], code))
        else:
            out.append(('unexpected', key, a, b, f"expected {show(row['new'])}: {row['source']}"))
    return out


def audit(stage, expected, rev, no_gdb=False, reviewed=()):
    """Audit every file of the staging folder. Returns a list of dicts"""
    results = []
    names = sorted(n for n in os.listdir(stage) if not n.startswith('.'))
    known = {n: STAGED_NAME.match(n) for n in names}
    ids = {n: ('host' if m[2] else 'frb', m[1]) for n, m in known.items() if m}
    reference = committed([repo_path(*i) for i in ids.values()], rev) if ids else {}
    for filename in names:
        res = dict(file=filename, kind='', name='', entries=[], error='', raw=None, path=None)
        results.append(res)
        if filename not in ids:
            res['error'] = 'not the name of an FRB or host JSON'
            continue
        res['kind'], res['name'] = ids[filename]
        res['path'] = repo_path(*ids[filename])
        with open(os.path.join(stage, filename), 'rb') as f:
            res['raw'] = f.read()
        try:
            new = strict_json(res['raw'])
        except ValueError as e:            # includes JSON and Unicode errors
            res['error'] = f'invalid JSON: {e}'
            try:                           # with a NaN, the rest can still be compared
                new = json.loads(res['raw'])
            except ValueError:
                continue
            if not isinstance(new, dict):
                continue
        if reference[res['path']] is None:
            res['error'] = res['error'] or f'no JSON of this name in {rev}'
            continue
        # The committed JSONs may still have NaN
        old = json.loads(reference[res['path']])
        res['committed'] = reference[res['path']]
        res['entries'] = audit_one(old, new, expected.get(ids[filename], {}), no_gdb)
    for res in results:
        count = Counter(e[0] for e in res['entries'])
        res['count'] = count
        if res['error']:
            res['status'] = 'INVALID'
        elif count['unexpected'] or count['missing']:
            res['status'] = 'FAILED'
        elif count['review'] and res['name'] not in reviewed:
            res['status'] = 'REVIEW'
        else:
            res['status'] = 'passed'
    return results


# -------------------------------------------------------------------- promote
def promote(results):
    """Copy the JSONs that passed. Sets res['promoted'] to yes, or to the reason why not"""
    for res in results:
        if res['status'] != 'passed':
            res['promoted'] = 'no: ' + res['status']
            continue
        target = os.path.join(ROOT, res['path'])
        with open(target, 'rb') as f:
            on_disk = f.read()
        if on_disk == res['raw']:
            res['promoted'] = 'no: already the same'
            continue
        if on_disk != res['committed']:
            res['promoted'] = 'NO: the file in the Repo has changes that are not committed'
            continue
        # Write what was audited, in one step
        temporary = target + '.tmp'
        with open(temporary, 'wb') as f:
            f.write(res['raw'])
        os.replace(temporary, target)
        res['promoted'] = 'yes'


# --------------------------------------------------------------------- report
def write_report(path, args, rev, results, not_built):
    order = ('expected', 'unexpected', 'missing', 'review', 'ignored')
    status = Counter(r['status'] for r in results)
    total = sum((r['count'] for r in results), Counter())
    # repo-relative or bare names only: the report is committed
    lines = [f'# Audit of `{os.path.basename(os.path.normpath(args.stage))}`', '',
             f'Written by `website/build_audit.py`. Compared with commit `{rev}`.'
             + (' Lost pPXF, CIGALE and Galfit values are ignored (`--no-gdb`).' if args.no_gdb else ''), '',
             '## Summary', '', '| | |', '|---|---|',
             f'| JSONs in the staging folder | {len(results)} |']
    lines += [f'| {s} | {status[s]} |' for s in ('passed', 'FAILED', 'REVIEW', 'INVALID')]
    if args.names:
        lines.append(f'| Not built | {len(not_built)} |')
    lines += [f'| Changes: {s} | {total[s]} |' for s in order]
    if not_built:
        lines += ['', 'Not built: ' + ', '.join(not_built)]

    bad = [r for r in results if r['status'] != 'passed']
    lines += ['', '## JSONs that did not pass', '']
    if not bad:
        lines.append('None.')
    for r in bad:
        lines += [f"### {r['file']}: {r['status']}", '']
        if r['error']:
            lines += [r['error'], '']
        rows = [e for e in r['entries'] if e[0] in ('unexpected', 'missing', 'review')]
        if not rows:
            continue
        lines += ['| Status | Key | Committed | Staged (or expected, if missing) | Note |', '|---|---|---|---|---|']
        for s, key, a, b, note in rows:
            cells = [s, f'`{key}`', show(a), show(b), note]
            lines.append('| ' + ' | '.join(c.replace('|', '\\|') for c in cells) + ' |')
        lines.append('')

    lines += ['', '## Expected changes that were found, by quantity', '', '| Quantity | Changes | JSONs |', '|---|---|---|']
    quantity = defaultdict(list)
    for r in results:
        for e in r['entries']:
            if e[0] == 'expected':
                quantity[quantity_of(e[1])].append(r['file'])
    lines += [f'| {q} | {len(f)} | {len(set(f))} |' for q, f in sorted(quantity.items(), key=lambda t: -len(t[1]))]

    promoted = any('promoted' in r for r in results)
    lines += ['', '## All JSONs', '', '| JSON | Status | ' + ' | '.join(order) + ' |' + (' Promoted |' if promoted else ''),
              '|---' * (len(order) + 2 + promoted) + '|']
    for r in results:
        lines.append(f"| {r['file']} | {r['status']} | " + ' | '.join(str(r['count'][s] or '') for s in order) + ' |'
                     + (f" {r['promoted']} |" if promoted else ''))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, 'w', encoding='utf-8') as f:
        f.write('\n'.join(lines) + '\n')


def print_summary(results, not_built, report):
    status = Counter(r['status'] for r in results)
    print(f"{len(results)} JSONs: " + ', '.join(f'{v} {k}' for k, v in status.items()))
    why = Counter((e[0], re.sub(r'^expected .*', 'another value than expected', e[4]))
                  for r in results for e in r['entries'] if e[0] in ('unexpected', 'missing', 'review'))
    for (s, note), n in why.most_common(15):
        print(f'  {n:5d} {s}: {note}')
    for r in results:
        if r['error']:
            print(f"  {r['file']}: {r['error']}")
    if not_built:
        print(f"Not built ({len(not_built)}):", ', '.join(not_built))
    if any('promoted' in r for r in results):
        print('Promoted:', sum(r['promoted'] == 'yes' for r in results))
        for r in results:
            if r['promoted'] != 'yes':
                print(f"  {r['file']}: {r['promoted']}")
    print('Report:', report)


def names_to_check(text, kinds):
    """[(kind, name)] that should be in the staging folder"""
    out = []
    for kind, folder, table, column in (('frb', 'FRBs', 'FRBs_base.csv', 'Name'),
                                        ('host', 'Galaxies', 'public_hosts.csv', 'FRB')):
        if kind not in kinds:
            continue
        if text != 'all':
            out += [(kind, n.strip().removeprefix('FRB')) for n in text.split(',') if n.strip()]
            continue
        with open(os.path.join(ROOT, 'frb', 'data', folder, table), newline='', encoding='utf-8') as f:
            out += [(kind, r[column].removeprefix('FRB')) for r in csv.DictReader(f)]
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('stage', help='Staging folder: the out_path of the build')
    ap.add_argument('--promote', action='store_true', help='Copy the JSONs that passed into the Repo')
    ap.add_argument('--names', help='FRBs that should have been built, comma separated, or all')
    ap.add_argument('--kind', choices=('frb', 'host'), help='For --names. Default: the kinds in the folder')
    ap.add_argument('--reviewed', default='', help='FRBs whose review entries were read and accepted')
    ap.add_argument('--no-gdb', action='store_true',
                    help='The build had no $FRB_GDB: ignore lost pPXF, CIGALE and Galfit values. Not with --promote')
    ap.add_argument('--expected', default=EXPECTED, help='Default: website/build_expected.csv')
    ap.add_argument('--rev', default='HEAD', help='Commit to compare with. Default: HEAD. Not with --promote')
    ap.add_argument('--report', help='Default: website/build_reports/<staging folder>.md')
    args = ap.parse_args(argv)

    if not os.path.isdir(args.stage):
        ap.error(f'{args.stage} is not a folder')
    if os.path.realpath(args.stage).startswith(os.path.realpath(os.path.join(ROOT, 'frb')) + os.sep):
        ap.error('the staging folder is inside frb/; build into a folder outside the Repo')
    if args.promote and (args.no_gdb or args.rev != 'HEAD'):
        ap.error('--promote cannot be used with --no-gdb or --rev')

    rev = subprocess.run(['git', '-C', ROOT, 'rev-parse', '--short', args.rev],
                         check=True, capture_output=True, text=True).stdout.strip()
    reviewed = {n.strip().removeprefix('FRB') for n in args.reviewed.split(',')}
    results = audit(args.stage, load_expected(args.expected), rev, args.no_gdb, reviewed)
    if not results:
        ap.error(f'{args.stage} is empty')
    not_built = []
    if args.names:
        built = {(r['kind'], r['name']) for r in results}
        kinds = {args.kind} if args.kind else {k for k, _ in built if k}
        not_built = [f'{n} ({k})' for k, n in names_to_check(args.names, kinds) if (k, n) not in built]
    if args.promote:
        promote(results)
    report = args.report or os.path.join(HERE, 'build_reports',
                                         os.path.basename(os.path.normpath(args.stage)) + '.md')
    write_report(report, args, rev, results, not_built)
    print_summary(results, not_built, report)
    return 0 if all(r['status'] == 'passed' for r in results) and not not_built else 1


if __name__ == '__main__':
    sys.exit(main())
