"""
Negative tests of the two-phase thermal-hydraulics inputs (run by Allrun,
with OpenFOAM and GeN-Foam in the environment).

Each entry copies the base case, makes one edit and runs GeN-Foam; it passes
when the run stops (non-zero exit) with the expected message in its log, or,
for the entries without a message, when the run ends normally. Base,
prepared once: the tutorial featureCases/1D_PSBT_SC/Phase_Ex1_12223 (a
1-D subchannel of 75 cells along x, 1.655 m, water with subcooled boiling,
twoPhase), run to 0.02 s.
Exit status: the number of failed entries.
"""

import os
import re
import shutil
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
tutorials = os.path.normpath(os.path.join(here, '../../../../tutorials'))
psbt = os.path.join(tutorials, 'featureCases/1D_PSBT_SC/Phase_Ex1_12223')
run = os.path.join(here, 'run')


def sh(cmd, cwd, log=None):
    with open(log or os.devnull, 'w') as out:
        return subprocess.run(cmd, cwd=cwd, shell=True, stdout=out,
                              stderr=subprocess.STDOUT, timeout=600).returncode


def dictionary(case, entries):
    for f, key, value in entries:
        if sh(f"foamDictionary -entry '{key}' -set '{value}' {f}", case):
            sys.exit(f'{case}: foamDictionary {f} {key} failed')


def edit(path, change):
    with open(path) as f:
        text = f.read()
    new = change(text)
    if new == text:
        raise RuntimeError(f'edit of {path} changed nothing')
    with open(path, 'w') as f:
        f.write(new)


def prepare_psbt(case):
    for d in ('0', 'constant', 'system'):
        shutil.copytree(os.path.join(psbt, d), os.path.join(case, d))
    dictionary(case, [('system/controlDict', 'endTime', '0.02'),
                      ('system/controlDict', 'writeInterval', '0.02')])
    sh('foamDictionary -entry functions -remove system/controlDict', case)


# * * * * * * * * * * * * * * * * Edits  * * * * * * * * * * * * * * * * * * #

PP = 'constant/fluidRegion/phaseProperties'
FV = 'system/fluidRegion/fvSolution'


def phase(change):
    return lambda case: edit(os.path.join(case, PP), change)


def pimple(key, value):
    return lambda case: edit(os.path.join(case, FV), lambda t: re.sub(
        r'(\n\s*' + key + r'\s+)[^;]*;', r'\g<1>' + value + ';', t, count=1))


def junction(case):
    """The inlet and the outlet made a discontinuousCyclicAMI pair (the
    channel closed on itself, translation 1.655 m along x), every field
    discontinuousCyclicAMI on them, so that only the solver can refuse the
    case."""
    boundary = os.path.join(case, 'constant/fluidRegion/polyMesh/boundary')
    for patch, nbr, sep in (('inlet', 'outlet', '(1.655 0 0)'),
                            ('outlet', 'inlet', '(-1.655 0 0)')):
        edit(boundary, lambda t: re.sub(
            r'(\n\s*' + patch + r'\s*\{\s*)type\s+wall;\s*inGroups\s+1\(wall\);',
            r'\g<1>type discontinuousCyclicAMI; neighbourPatch ' + nbr
            + '; transform translational; separationVector ' + sep + ';',
            t, count=1))
    folder = os.path.join(case, '0/fluidRegion')
    for field in os.listdir(folder):
        for patch in ('inlet', 'outlet'):
            dictionary(case, [(f'0/fluidRegion/{field}',
                               f'boundaryField/{patch}',
                               '{ type discontinuousCyclicAMI; }')])


entries = [
    # name, edit, expected message (None: the run must end normally)
    ('base PSBT Phase_Ex1 runs', None, None),
    ('partialEliminationMode implicitWithDmdt (removed)',
     pimple('partialEliminationMode', 'implicitWithDmdt'),
     'implicitWithDmdt is not in enumeration'),
    ('discontinuousCyclicAMI pipe junction', junction,
     'pipe junctions are handled by onePhase'),
    ('dryoutModel not known',
     phase(lambda t: re.sub(r'dryoutModel\s+filmBreakdown;',
                            'dryoutModel rivulets;', t, count=1)),
     'dryoutModel rivulets not known: use vapourFloor or filmBreakdown'),
    ('criticalFilmThickness 0 with filmBreakdown',
     phase(lambda t: re.sub(r'(dryoutModel\s+filmBreakdown;)',
                            r'\1\n        criticalFilmThickness 0;', t,
                            count=1)),
     'criticalFilmThickness must be positive'),
    ('dryoutModel vapourFloor runs',
     phase(lambda t: re.sub(r'dryoutModel\s+filmBreakdown;',
                            'dryoutModel vapourFloor;', t, count=1)), None),
    ('no contactPartitionModel for either structure pair',
     phase(lambda t: re.sub(r'"liquid\.structure"\s*\{\s*'
                            r'contactPartitionModel\s*\{[^}]*\}\s*\}', '',
                            t, count=1)),
     'the contact partitions of both structure pairs are complementary'),
]


def main():
    shutil.rmtree(run, ignore_errors=True)
    os.makedirs(run)
    prepare_psbt(os.path.join(run, 'base_psbt'))
    failed = 0
    print(f'{"entry":<52} {"exit":>5}  expected message found  result')
    for i, (name, change, expect) in enumerate(entries):
        case = os.path.join(run, f'{i:02d}')
        shutil.copytree(os.path.join(run, 'base_psbt'), case)
        if change:
            change(case)
        log = os.path.join(case, 'log.GeN-Foam')
        rc = sh('GeN-Foam', case, log)
        with open(log) as f:
            text = ' '.join(f.read().split())
        if expect is None:
            ok, found = rc == 0, '-'
        else:
            found = ' '.join(expect.split()) in text
            ok = rc != 0 and found
        failed += not ok
        print(f'{name:<52} {rc:>5}  {str(found):<22}  '
              + ('passed' if ok else 'FAILED'))
    print(f'\n{len(entries) - failed} passed, {failed} failed')
    return failed


if __name__ == '__main__':
    sys.exit(main())
