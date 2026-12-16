"""
Negative tests of the neutronics inputs (run by Allrun, with OpenFOAM and
GeN-Foam in the environment).

Each entry copies a base case, makes one edit and runs GeN-Foam; it passes
when the run stops (non-zero exit) with the expected message in its log, or,
for the two base entries, when the run ends normally. Bases, prepared once
from the slab tutorial guidedCases/1_reactorSlab_1D_1Gr_neutronicDiffusion:
    diffusion      the tutorial as it is (eigenvalue), two time steps
    pointKinetics  the pointKinetics solver in transient mode with
                   nuclearData.pointKinetics, one time step
Exit status: the number of failed entries.
"""

import os
import re
import shutil
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
tutorial = os.path.normpath(os.path.join(
    here, '../../../../tutorials/guidedCases/'
    '1_reactorSlab_1D_1Gr_neutronicDiffusion'))
run = os.path.join(here, 'run')


def sh(cmd, cwd, log=None):
    with open(log or os.devnull, 'w') as out:
        return subprocess.run(cmd, cwd=cwd, shell=True, stdout=out,
                              stderr=subprocess.STDOUT, timeout=600).returncode


def prepare(name, setup):
    case = os.path.join(run, 'base_' + name)
    for d in ('0.orig', 'constant', 'system'):
        shutil.copytree(os.path.join(tutorial, d), os.path.join(case, d))
    shutil.rmtree(os.path.join(case, 'constant/neutroRegion/polyMesh'))
    setup(case)
    shutil.copytree(os.path.join(case, '0.orig'), os.path.join(case, '0'))
    if sh('blockMesh -region neutroRegion', case, os.path.join(case, 'log.blockMesh')):
        sys.exit(f'{case}: blockMesh failed')


def dictionary(case, entries):
    for f, key, value in entries:
        if sh(f"foamDictionary -entry '{key}' -set '{value}' {f}", case):
            sys.exit(f'{case}: foamDictionary {f} {key} failed')


def setup_diffusion(case):
    dictionary(case, [('system/controlDict', 'adjustTimeStep', 'false'),
                      ('system/controlDict', 'deltaT', '0.5'),
                      ('system/controlDict', 'endTime', '1')])


def setup_pointKinetics(case):
    shutil.copy(os.path.join(here, 'nuclearData.pointKinetics'),
                os.path.join(case, 'constant/neutroRegion/nuclearData'))
    dictionary(case, [
        ('system/regionsDict', 'regionSolvers/Level_0/neutroRegion',
         'pointKinetics'),
        ('constant/neutroRegion/neutronicsProperties', 'eigenvalueNeutronics',
         'false'),
        ('system/controlDict', 'adjustTimeStep', 'false'),
        ('system/controlDict', 'deltaT', '0.01'),
        ('system/controlDict', 'endTime', '0.01')])


# * * * * * * * * * * * * * * * * Edits  * * * * * * * * * * * * * * * * * * #

def edit(path, change):
    with open(path) as f:
        text = f.read()
    new = change(text)
    if new == text:
        raise RuntimeError(f'edit of {path} changed nothing')
    with open(path, 'w') as f:
        f.write(new)


def add_terms(terms):
    """Add terms at the end of the reactivityFeedback block (the last block
    of nuclearData.pointKinetics)."""
    def change(text):
        i = text.rindex('}', 0, text.rindex('// ****'))
        return text[:i] + terms + '\n' + text[i:]
    return lambda case: edit(
        os.path.join(case, 'constant/neutroRegion/nuclearData'), change)


GEM = '''
    {name}
    {{
        type            GEMFeedback;
        reactivityMap   ( ( {h1} 0 ) ( {h2} -1e-3 ) );
        sodiumLevelRef  1;
        flowFaceZone    coreCut;
        fluidRegion     fluidRegion;
    }}'''

ND = 'constant/neutroRegion/nuclearData'
entries = [
    # name, base, edit, expected message (None: the run must end normally)
    ('base diffusion runs', 'diffusion', None, None),
    ('base point kinetics runs', 'pointKinetics', None, None),
    ('reactivityFeedback not a dictionary', 'pointKinetics',
     lambda c: edit(os.path.join(c, ND), lambda t: t[:t.index(
         'reactivityFeedback')] + 'reactivityFeedback 0;\n'),
     'Entry reactivityFeedback is not a dictionary'),
    ('term given by a pattern key', 'pointKinetics',
     add_terms('    "T.*" { type linearFieldFeedback; field TCool; '
               'coefficient 0; }'),
     'each reactivity term is a sub-dictionary named after the term'),
    ('flat term name with another type', 'pointKinetics',
     add_terms('    Doppler { type linearFieldFeedback; field TFuel; '
               'coefficient 0; referenceKey TDopplerRef; }'),
     'The reactivity term Doppler must have type dopplerFeedback'),
    ('shared reference over another field', 'pointKinetics',
     add_terms('    TCladShared { type linearFieldFeedback; field TClad; '
               'coefficient 0; referenceKey TFuelRef; }'),
     'share the reference TFuelRef of reactorState'),
    ('GEM map not in descending levels', 'pointKinetics',
     add_terms(GEM.format(name='GEM', h1=-0.1, h2=0.1)),
     'should be indexed by descending sodium level values'),
    ('two active GEM terms', 'pointKinetics',
     add_terms(GEM.format(name='GEM', h1=0.1, h2=-0.1)
               + GEM.format(name='GEM2', h1=0.1, h2=-0.1)),
     'More than one active GEM reactivity term'),
    ('zero flux in every cell', 'pointKinetics',
     lambda c: edit(os.path.join(c, ND), lambda t: t.replace(
         'reactivityFeedback\n{',
         'initialOneGroupFluxByZone { zone0 0; }\n\nreactivityFeedback\n{', 1)),
     'oneGroupFlux is 0 in every cell of region neutroRegion'),
    ('zones dictionary outside the states', 'diffusion',
     lambda c: edit(os.path.join(c, ND), lambda t: t.replace(
         'states\n(', 'zones\n(\n    zone0 { }\n);\n\nstates\n(', 1)),
     "Found 'zones' dictionary in nuclearData file"),
    ('first state not named reference', 'diffusion',
     lambda c: edit(os.path.join(c, ND), lambda t: re.sub(
         r'\n(\s*)reference(\s*//[^\n]*)?\n', r'\n\1nominal\n', t, count=1)),
     "First XS state must be 'reference'"),
]


def main():
    shutil.rmtree(run, ignore_errors=True)
    os.makedirs(run)
    prepare('diffusion', setup_diffusion)
    prepare('pointKinetics', setup_pointKinetics)
    failed = 0
    print(f'{"entry":<42} {"exit":>5}  expected message found  result')
    for i, (name, base, change, expect) in enumerate(entries):
        case = os.path.join(run, f'{i:02d}')
        shutil.copytree(os.path.join(run, 'base_' + base), case)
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
        print(f'{name:<42} {rc:>5}  {str(found):<22}  '
              + ('passed' if ok else 'FAILED'))
    print(f'\n{len(entries) - failed} passed, {failed} failed')
    return failed


if __name__ == '__main__':
    sys.exit(main())
