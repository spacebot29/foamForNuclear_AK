"""
Checks of gapVolumeParallel (run by Allrun).

    python3 test.py lists <case>   gives the gap patches of <case>/0/D the
                                   condition gapContact with one interfaceP,
                                   slip and frictionTraction value per face,
                                   as a restart of a closed gap has them,
                                   writes <case>/0/Css with hydrogenIngress
                                   and one ingressRate value per face on
                                   cladOuter, and gives cladOuter of
                                   <case>/0/T the condition convectiveHTC with
                                   one h and T0 value per face (decomposition
                                   checks only)
    python3 test.py check          checks the decomposed and reconstructed
                                   lists of mapping/, compares each parallel
                                   run with its serial one and the run with
                                   the AMI updated with the expected volume;
                                   prints the results, exit status 1 if a
                                   check fails
"""

import glob
import os
import re
import sys

GAP_PATCHES = ('fuelOuter', 'cladInner')
H2_PATCH = 'cladOuter'
HTC_PATCH = 'cladOuter'
LIST_FIELDS = ('D', 'Css', 'T')
EXPECTED_VOLUME = 1.37734e-07   # gap + plena at 1 s, as in gapVolumeHeatedFuel
TOL_EXPECTED = 1e-3             # relative, as in gapVolume
# Relative, parallel against serial. The logs print 6 digits (a unit in the
# last digit is up to 3e-6 of the value), and the two runs converge their
# outer iterations differently (a few 1e-6 on the gap volume); the defects
# this case was written for give differences of 1e-2 and more.
TOL_SERIAL = 1e-4
KEYS = ('Gap volume', 'Top plenum volume', 'Bottom plenum volume',
        'Gas pressure')


def patch_sizes(boundary_file):
    text = open(boundary_file).read()
    return {m.group(1): int(m.group(2)) for m in re.finditer(
        r'\n\s*(\w+)\s*\{[^}]*?nFaces\s+(\d+);', text)}


def set_condition(text, patch, body, path):
    """Replace the condition of patch in the text of a field file."""
    text, count = re.subn(
        r'(\n    ' + patch + r'\n    \{\n)(.*?)(\n    \})',
        lambda m: m.group(1) + body + m.group(3), text, count=1, flags=re.S)
    if count != 1:
        sys.exit(f'{path}: no condition on {patch}')
    return text


def scalar_list(name, values):
    return (f'        {name:<24}nonuniform List<scalar> {len(values)}\n'
            '(\n' + '\n'.join(f'{v:.6g}' for v in values) + '\n)\n;\n')


def vector_list(name, values):
    return (f'        {name:<24}nonuniform List<vector> {len(values)}\n'
            '(\n' + '\n'.join(f'({x:.6g} {y:.6g} {z:.6g})'
                              for x, y, z in values) + '\n)\n;\n')


def write_lists(case):
    sizes = patch_sizes(os.path.join(case, 'constant/polyMesh/boundary'))

    path = os.path.join(case, '0/D')
    text = open(path).read()
    for patch in GAP_PATCHES:
        n = sizes[patch]
        body = ('        type                    gapContact;\n'
                + scalar_list('interfaceP',
                              [1e5*(i + 1)/n for i in range(n)])
                + vector_list('slip', [(1e-7*i/n, 0, 0) for i in range(n)])
                + vector_list('frictionTraction',
                              [(0, 0, 1e3*(i + 1)/n) for i in range(n)])
                + '        value                   $internalField;')
        text = set_condition(text, patch, body, path)
    open(path, 'w').write(text)

    # Css: the conditions of T, with hydrogenIngress on the cladding surface
    path = os.path.join(case, '0/Css')
    text = open(os.path.join(case, '0/T')).read()
    text = re.sub(r'(\bobject\s+)T;', r'\1Css;', text, count=1)
    text = re.sub(r'\[0 0 0 1 0 0 0\]', '[0 0 0 0 0 0 0]', text, count=1)
    text = re.sub(r'internalField\s+uniform\s+\S+;',
                  'internalField   uniform 0;', text, count=1)
    n = sizes[H2_PATCH]
    body = ('        type                    hydrogenIngress;\n'
            + scalar_list('ingressRate', [1e-6*(i + 1)/n for i in range(n)])
            + '        value                   uniform 0;')
    text = set_condition(text, H2_PATCH, body, path)
    open(path, 'w').write(text)

    # T: convectiveHTC on the cladding surface
    path = os.path.join(case, '0/T')
    text = open(path).read()
    n = sizes[HTC_PATCH]
    body = ('        type                    convectiveHTC;\n'
            + scalar_list('h', [1e4*(1 + (i + 1)/n) for i in range(n)])
            + scalar_list('T0', [293 + 10*(i + 1)/n for i in range(n)])
            + '        value                   uniform 293;')
    text = set_condition(text, HTC_PATCH, body, path)
    open(path, 'w').write(text)


def field_lists(path):
    """{(patch, entry): list of numbers} of the non-uniform lists of a field
    file, and {(patch, entry): declared length}."""
    text = open(path).read()
    bf = text[text.index('boundaryField'):]
    values, lengths = {}, {}
    for m in re.finditer(r'\n    (\w+)\s*\n    \{(.*?)\n    \}', bf, re.S):
        patch, body = m.group(1), m.group(2)
        for e in re.finditer(
                r'\n\s*(\w+)\s+nonuniform\s+List<\w+>\s*(\d+)\s*\((.*?)\)\s*;',
                body, re.S):
            key = (patch, e.group(1))
            lengths[key] = int(e.group(2))
            values[key] = [float(x) for x in
                           re.findall(r'[-+0-9.eE]+', e.group(3))]
    return values, lengths


def decomposition_errors(case):
    """Lists of the processor fields whose length is not the patch size."""
    errors = []
    procs = sorted(glob.glob(os.path.join(case, 'processor*')))
    if not procs:
        return ['no processor directories']
    for proc in procs:
        sizes = patch_sizes(os.path.join(proc, 'constant/polyMesh/boundary'))
        for field in LIST_FIELDS:
            _, lengths = field_lists(os.path.join(proc, '0', field))
            for (patch, entry), n in lengths.items():
                if patch in sizes and n != sizes[patch]:
                    errors.append(f'{proc} {field} {patch} {entry}: '
                                  f'{n} values, {sizes[patch]} faces')
    return errors


def reconstruction_errors(case):
    """Lists of the reconstructed fields that differ from the original."""
    errors = []
    for field in LIST_FIELDS:
        orig, _ = field_lists(os.path.join(case, '0.orig', field))
        path = os.path.join(case, '0', field)
        if not os.path.isfile(path):
            errors.append(f'{field}: not reconstructed')
            continue
        rec, _ = field_lists(path)
        if not orig:
            errors.append(f'{field}: no lists in the original field')
        for key, values in orig.items():
            if key not in rec:
                errors.append(f'{field} {key[0]} {key[1]}: not reconstructed '
                              'as a list')
            elif len(rec[key]) != len(values):
                errors.append(f'{field} {key[0]} {key[1]}: {len(rec[key])} '
                              f'numbers, {len(values)} originally')
            elif any(abs(a - b) > 1e-9*max(abs(b), 1e-300)
                     for a, b in zip(rec[key], values)):
                errors.append(f'{field} {key[0]} {key[1]}: values differ')
    return errors


def last_values(log):
    text = open(log, errors='replace').read()
    out = {}
    for key in KEYS:
        found = re.findall(re.escape(key) + r':\s*([-+0-9.eE]+)', text)
        if not found:
            return None
        out[key] = float(found[-1])
    return out


def check():
    ok = True

    errors = decomposition_errors('mapping')
    print(f'Decomposed lists with a wrong length: {len(errors)}')
    for e in errors[:10]:
        print('    ' + e)
    ok &= not errors

    errors = reconstruction_errors('mapping')
    print(f'Reconstructed lists that differ from the original: {len(errors)}')
    for e in errors[:10]:
        print('    ' + e)
    ok &= not errors

    results = {}
    for suffix, label in (('', 'AMI updated'), ('NoUpdate', 'AMI not updated')):
        par = last_values(f'parallel{suffix}/log.offbeat')
        ser = last_values(f'serial{suffix}/log.offbeat')
        if par is None or ser is None:
            print(f'{label}: gap quantities missing from the parallel or '
                  'serial log')
            return False
        for key in KEYS:
            rel = abs(par[key] - ser[key])/max(abs(ser[key]), 1e-300)
            passed = rel <= TOL_SERIAL
            ok &= passed
            print(f'{label}, {key}: parallel {par[key]:.6g} serial '
                  f'{ser[key]:.6g} relError {rel:.2e} '
                  f'{"passed" if passed else "FAILED"}')
        results[suffix] = par
    par = results['']
    total = sum(par[k] for k in KEYS[:3])
    rel = abs(total - EXPECTED_VOLUME)/EXPECTED_VOLUME
    passed = rel <= TOL_EXPECTED
    ok &= passed
    print(f'AMI updated, total volume (parallel): {total:.6g}, expected '
          f'{EXPECTED_VOLUME:.6g}, relError {rel:.2e} '
          f'{"passed" if passed else "FAILED"}')
    return ok


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'lists':
        write_lists(sys.argv[2])
    elif sys.argv[1:] == ['check']:
        sys.exit(0 if check() else 1)
    else:
        sys.exit(__doc__)
