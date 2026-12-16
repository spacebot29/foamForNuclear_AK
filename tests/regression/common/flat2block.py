#!/usr/bin/env python3
"""Convert the flat point-kinetics feedback keywords of a nuclearData file into
the reactivityFeedback block.

Usage: flat2block.py <nuclearData> [<neutronicsProperties>] [--out <file>]

The terms are written in the order in which the code sums them (external
reactivity, Doppler, TFuel, TClad, TCool, rhoCool, TStruct, TStructMech,
driveline, GEM, boron), with the value text of each keyword copied verbatim,
so that the block gives the same doubles as the flat keywords. Only the terms
that have a flat keyword are written (the code builds the others with value 0).
Doppler gets referenceKey TFuelRef and the driveline TDrivelineRef, the keys
of the flat terms, so that reactorState keeps its entries and their order.
The law of the Doppler term comes from fastNeutrons of neutronicsProperties
(required when feedbackCoeffDoppler is present, as for the flat keyword); the
fluid region of the GEM term from its fluidRegionName (default fluidRegion).
The flat entries are removed and the block takes the place of the first one.
Comments are kept where they are; the result needs a look by eye.
"""
import re
import sys


def scan_entry(text, start):
    """End offset (exclusive) of the value of the entry whose keyword ends at
    start: after the ';' at depth 0, or after the '}' of a dictionary."""
    i, depth, n = start, 0, len(text)
    dict_value = None
    while i < n:
        c = text[i]
        if text.startswith('//', i):
            i = text.find('\n', i)
            i = n if i < 0 else i
            continue
        if text.startswith('/*', i):
            i = text.find('*/', i) + 2
            continue
        if c == '"':
            i = text.find('"', i + 1) + 1
            continue
        if c in '({':
            if dict_value is None:
                dict_value = (c == '{')
            depth += 1
        elif c in ')}':
            depth -= 1
            if depth == 0 and dict_value and c == '}':
                return i + 1
        elif c == ';' and depth == 0:
            return i + 1
        elif not c.isspace() and dict_value is None:
            dict_value = False
        i += 1
    raise ValueError('unterminated entry')


def top_level_entries(text):
    """{keyword: (start of the line, end of the entry, value text)} of the
    top-level entries (depth 0) of a dictionary file."""
    entries = {}
    i, depth, n = 0, 0, len(text)
    word = re.compile(r'[A-Za-z_][A-Za-z0-9_:.]*')
    line_start = True
    while i < n:
        if text.startswith('//', i):
            i = text.find('\n', i)
            i = n if i < 0 else i
            continue
        if text.startswith('/*', i):
            i = text.find('*/', i) + 2
            continue
        c = text[i]
        if c == '#' and depth == 0:
            i = text.find('\n', i)
            i = n if i < 0 else i
            continue
        if c in '({':
            depth += 1
        elif c in ')}':
            depth -= 1
        elif depth == 0:
            m = word.match(text, i)
            if m and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] == '_')):
                key = m.group(0)
                end = scan_entry(text, m.end())
                value = text[m.end():end].strip()
                if value.endswith(';'):
                    value = value[:-1].rstrip()
                ls = text.rfind('\n', 0, i) + 1
                entries[key] = (ls, end, value)
                i = end
                continue
        i += 1
    return entries


def indent(value, prefix):
    lines = value.split('\n')
    # re-indent continuation lines of a multi-line value by their common indent
    rest = [l for l in lines[1:] if l.strip()]
    common = min((len(l) - len(l.lstrip()) for l in rest), default=0)
    out = [lines[0]] + [(prefix + l[common:]) if l.strip() else '' for l in lines[1:]]
    return '\n'.join(out)


def main(argv):
    out = None
    if '--out' in argv:
        k = argv.index('--out')
        out = argv[k + 1]
        argv = argv[:k] + argv[k + 2:]
    path = argv[0]
    props = argv[1] if len(argv) > 1 else None
    text = open(path).read()
    e = top_level_entries(text)
    if 'reactivityFeedback' in e:
        sys.exit(f'{path}: has a reactivityFeedback block already')

    fast = None
    fluidRegion = None
    if props:
        pe = top_level_entries(open(props).read())
        if 'fastNeutrons' in pe:
            fast = pe['fastNeutrons'][2] in ('true', 'on', 'yes', '1')
        if 'fluidRegionName' in pe:
            fluidRegion = pe['fluidRegionName'][2]

    def v(key):
        return e[key][2] if key in e else None

    used = []
    terms = []

    def term(name, lines):
        terms.append((name, lines))

    def zones(key, lines):
        if v(key) is not None:
            lines.append(('zones', v(key)))
            used.append(key)

    if v('externalReactivityTimeProfile') is not None:
        used.append('externalReactivityTimeProfile')
        term('externalReactivity', [('type', 'timeProfileReactivity'),
                                    ('timeProfile', v('externalReactivityTimeProfile'))])
    if v('feedbackCoeffDoppler') is not None:
        used.append('feedbackCoeffDoppler')
        if fast is None:
            sys.exit(f'{path}: feedbackCoeffDoppler needs fastNeutrons (neutronicsProperties)')
        lines = [('type', 'dopplerFeedback'), ('field', 'TFuel')]
        zones('fuelFeedbackZones', lines)
        lines += [('coefficient', v('feedbackCoeffDoppler')), ('law', 'log' if fast else 'sqrt'),
                  ('referenceKey', 'TFuelRef')]
        term('Doppler', lines)
    for name, coeff, zkey in (('TFuel', 'feedbackCoeffTFuel', 'fuelFeedbackZones'),
                              ('TClad', 'feedbackCoeffTClad', 'fuelFeedbackZones'),
                              ('TCool', 'feedbackCoeffTCool', 'coolFeedbackZones'),
                              ('rhoCool', 'feedbackCoeffRhoCool', 'coolFeedbackZones'),
                              ('TStruct', 'feedbackCoeffTStruct', 'structFeedbackZones'),
                              ('TStructMech', 'feedbackCoeffTStructMech', 'structMechFeedbackZones')):
        if v(coeff) is not None:
            used.append(coeff)
            lines = [('type', 'linearFieldFeedback'), ('field', name)]
            zones(zkey, lines)
            lines.append(('coefficient', v(coeff)))
            term(name, lines)
    if any(v(k) is not None for k in ('absoluteDrivelineExpansionCoeff', 'controlRodReactivityMap',
                                      'drivelineFeedbackZones')):
        lines = [('type', 'drivelineFeedback'), ('field', 'TStruct')]
        zones('drivelineFeedbackZones', lines)
        if v('absoluteDrivelineExpansionCoeff') is not None:
            used.append('absoluteDrivelineExpansionCoeff')
            lines.append(('expansionCoefficient', v('absoluteDrivelineExpansionCoeff')))
        if v('controlRodReactivityMap') is not None:
            used.append('controlRodReactivityMap')
            lines.append(('reactivityMap', v('controlRodReactivityMap')))
        lines.append(('referenceKey', 'TDrivelineRef'))
        term('driveline', lines)
    if v('GEMReactivityMap') is not None:
        lines = [('type', 'GEMFeedback'), ('reactivityMap', v('GEMReactivityMap'))]
        used.append('GEMReactivityMap')
        if v('GEMSodiumLevelRef') is not None:
            used.append('GEMSodiumLevelRef')
            lines.append(('sodiumLevelRef', v('GEMSodiumLevelRef')))
        if v('GEMFlowFaceZone') is not None:
            used.append('GEMFlowFaceZone')
            lines.append(('flowFaceZone', v('GEMFlowFaceZone')))
        if fluidRegion is not None:
            lines.append(('fluidRegion', fluidRegion))
        term('GEM', lines)
    if v('boronReactivityTimeProfile') is not None:
        used.append('boronReactivityTimeProfile')
        term('boronReactivity', [('type', 'timeProfileReactivity'),
                                 ('timeProfile', v('boronReactivityTimeProfile'))])
    # zone lists that no written term reads (all their terms absent) stay out
    for key in ('fuelFeedbackZones', 'coolFeedbackZones', 'structFeedbackZones',
                'structMechFeedbackZones', 'drivelineFeedbackZones'):
        if key in e and key not in used:
            sys.exit(f'{path}: {key} given but none of its terms')

    pad = 4 + max(len(k) for _, lines in terms for k, _ in lines) if terms else 16
    block = 'reactivityFeedback\n{\n'
    for name, lines in terms:
        block += f'    {name}\n    {{\n'
        for k, val in lines:
            if val.startswith('{'):
                block += f'        {k}\n        {indent(val, "        ")}\n'
            elif '\n' in val:
                block += f'        {k}\n        {indent(val, "        ")};\n'
            else:
                block += f'        {k:<{pad}}{val};\n'
        block += '    }\n'
    block += '}\n'

    # remove the flat entries (from the start of their line to their end,
    # with the rest of that line when it is blank or a comment)
    spans = sorted((e[k][0], e[k][1]) for k in set(used))
    first = spans[0][0]
    pieces, pos = [], 0
    for s, t in spans:
        pieces.append(text[pos:s])
        nl = text.find('\n', t)
        tail = text[t:nl if nl >= 0 else len(text)]
        if not tail.strip() or tail.strip().startswith('//'):
            t = (nl + 1) if nl >= 0 else len(text)
        if s == first:
            pieces.append(block)
        pos = t
    pieces.append(text[pos:])
    result = ''.join(pieces)
    if out:
        open(out, 'w').write(result)
    else:
        open(path, 'w').write(result)


if __name__ == '__main__':
    main(sys.argv[1:])
