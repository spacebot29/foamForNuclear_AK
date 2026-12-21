"""
Check of the exercises of the ESFR workshop against their solved cases (run
by Alltest, with OpenFOAM and GeN-Foam in the environment).

For each exercise <case>_toComplete and its solved case <case>:
- the blanks "key ...;" of its files are filled with the value of the same
  key in the solved file (the n-th occurrence of a key with the n-th);
  a file with other blanks (lists, blocks) is replaced by the solved file;
  the files <file>_toComplete are then saved as <file>;
- the keywords of a solved file that the exercise file filled by key does
  not have are listed (a keyword with a default, or a line that the
  exercise asks to add, can be missing);
- the filled exercise and the solved case each run three time steps; the
  transients of 3D_Small_PLOF start from the steady state with
  thermal-mechanics run to 100 s, as their README says.
Exit status: the number of failures.
"""

import os
import re
import shutil
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))
run = os.path.join(here, 'run')

CASES = ['2D_ESFR_UTOP/steadyState_fuel', '2D_ESFR_UTOP/transient',
         '3D_Small_PLOF/steadyState_neutronics', '3D_Small_PLOF/steadyState_TH',
         '3D_Small_PLOF/steadyState_THAndNeutronics',
         '3D_Small_PLOF/steadyState_THNeutronicsAndTM',
         '3D_Small_PLOF/transient']
# A blank: 'key ...;', 'key (...);' or 'key uniform ();' (an empty vector)
BLANK = re.compile(r'^(\s*)([A-Za-z_][\w.:]*)(\s+)(?:\.\.\.|\(\s*\.\.\.\s*\)|'
                   r'uniform\s*\(\s*\))\s*;(.*)$')
UNFILLED = re.compile(r'\.\.\.|uniform\s*\(\s*\)')
KEY = re.compile(r'^\s*("[^"]*"|[A-Za-z_][\w.:<>]*)(\s|$|\{|;)')
failures = []


def sh(cmd, cwd, log):
    with open(log, 'w') as out:
        return subprocess.run(cmd, cwd=cwd, shell=True, stdout=out,
                              stderr=subprocess.STDOUT).returncode


def uncommented(text):
    text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.S)
    return re.sub(r'//[^\n]*', '', text)


def values(text):
    """{key: [value text of each 'key value;' line]} of a dictionary."""
    out = {}
    for line in uncommented(text).splitlines():
        m = re.match(r'^\s*([A-Za-z_][\w.:]*)\s+([^;{}]*?)\s*;\s*$', line)
        if m:
            out.setdefault(m.group(1), []).append(m.group(2))
    return out


def keys(text):
    found = set()
    for line in uncommented(text).splitlines():
        m = KEY.match(line)
        if m:
            found.add(m.group(1))
    return found


def fill(exercise, solved):
    """Fill the blanks of exercise from solved; returns (text, how)."""
    text = open(exercise).read()
    if not UNFILLED.search(uncommented(text)):
        return text, 'unchanged'
    if not os.path.exists(solved):
        return text, 'no solved file'
    ref = values(open(solved).read())
    seen = {}
    lines = []
    for line in text.splitlines(keepends=True):
        m = BLANK.match(line.rstrip('\n'))
        if m and '...' not in m.group(4).split('//')[0]:
            key = m.group(2)
            n = seen.get(key, 0)
            seen[key] = n + 1
            if key in ref and n < len(ref[key]):
                line = (f'{m.group(1)}{key}{m.group(3)}{ref[key][n]};'
                        f'{m.group(4)}\n')
        lines.append(line)
    text = ''.join(lines)
    if UNFILLED.search(uncommented(text)):
        return open(solved).read(), 'solved file'
    return text, 'filled by key'


def prepare_exercise(case):
    src = os.path.join(here, case + '_toComplete')
    sol = os.path.join(here, case)
    dst = os.path.join(run, 'exercise', case)
    shutil.copytree(src, dst)
    report = []
    for root, _, files in os.walk(dst):
        for f in files:
            path = os.path.join(root, f)
            rel = os.path.relpath(path, dst)
            if rel.endswith('.md') or rel.endswith('.py') or 'polyMesh' in rel:
                continue
            target = rel[:-len('_toComplete')] if rel.endswith('_toComplete') \
                else rel
            try:
                text, how = fill(path, os.path.join(sol, target))
            except UnicodeDecodeError:
                continue
            if how == 'unchanged' and not rel.endswith('_toComplete'):
                continue
            if rel.endswith('_toComplete'):
                os.remove(path)
            with open(os.path.join(dst, target), 'w') as out:
                out.write(text)
            if how == 'filled by key':
                # Reported, not counted: a keyword with a default, or a line
                # the exercise asks to add, is not an error
                missing = keys(open(os.path.join(sol, target)).read()) \
                    - keys(text)
                if missing:
                    print(f'  {case}_toComplete/{target}: keywords of the '
                          f'solved case not in the exercise: '
                          f'{" ".join(sorted(missing))}')
            report.append(f'{target}: {how}')
    print(f'{case}_toComplete: ' + '; '.join(sorted(report)))
    return dst


def run_steps(case_dir, label, start_dir=None):
    if start_dir:
        shutil.copytree(os.path.join(start_dir, '100'),
                        os.path.join(case_dir, '100'))
        shutil.rmtree(os.path.join(case_dir, '100/neutroRegion/polyMesh'),
                      ignore_errors=True)
    sh('foamDictionary system/controlDict -entry writeInterval -set 1000',
       case_dir, os.path.join(case_dir, 'log.setup'))
    out = subprocess.run('foamListTimes -latestTime -withZero', cwd=case_dir,
                         shell=True, capture_output=True, text=True).stdout
    start = (out.split() or ['0'])[-1]
    dt = subprocess.run('foamDictionary system/controlDict -entry deltaT '
                        '-value', cwd=case_dir, shell=True,
                        capture_output=True, text=True).stdout.split()[0]
    end = float(start) + 3*float(dt)
    sh(f'foamDictionary system/controlDict -entry endTime -set {end:.12g}',
       case_dir, os.path.join(case_dir, 'log.setup'))
    sh(f'foamDictionary system/controlDict -entry startFrom -set latestTime',
       case_dir, os.path.join(case_dir, 'log.setup'))
    log = os.path.join(case_dir, 'log.GeN-Foam')
    rc = sh('GeN-Foam', case_dir, log)
    text = open(log, errors='replace').read()
    steps = len(re.findall(r'^Time = ', text, flags=re.M))
    ok = rc == 0 and steps >= 3
    msg = ''
    if not ok:
        m = re.search(r'FOAM FATAL.*?\n\n?(.*?)\n\n', text, re.S)
        msg = ' '.join(m.group(1).split())[:200] if m else f'exit {rc}'
        failures.append(f'{label}: {msg}')
    print(f'{label:<52} exit {rc} steps {steps} '
          + ('passed' if ok else f'FAILED {msg}'))


def main():
    shutil.rmtree(run, ignore_errors=True)
    os.makedirs(run)
    # Steady state with thermal-mechanics of 3D_Small_PLOF to 100 s, the
    # start of the two transients
    ss = os.path.join(run, 'start')
    shutil.copytree(os.path.join(here,
                                 '3D_Small_PLOF/steadyState_THNeutronicsAndTM'),
                    ss)
    rc = sh('GeN-Foam', ss, os.path.join(ss, 'log.GeN-Foam'))
    if rc or not os.path.isdir(os.path.join(ss, '100')):
        failures.append('3D_Small_PLOF steady state to 100 s: failed')
    for case in CASES:
        start = ss if case == '3D_Small_PLOF/transient' else None
        solved = os.path.join(run, 'solved', case)
        shutil.copytree(os.path.join(here, case), solved)
        run_steps(solved, f'{case} (solved)', start)
        run_steps(prepare_exercise(case), f'{case}_toComplete (filled)',
                  start)
    print(f'\n{len(failures)} failure(s)')
    for f in failures:
        print('  ' + f)
    return len(failures)


if __name__ == '__main__':
    sys.exit(main())
