#!/usr/bin/env python3
"""Set the value of a keyword of one term of the reactivityFeedback block of a
nuclearData file, keeping the rest of the file as written (foamDictionary would
rewrite every number with 6 digits). Used by the setup of regression cases
whose feedback is a block.

Usage: blockset.py <nuclearData> <term> <keyword> <value text>
Exit 1 if the block, the term or the keyword is missing.
"""
import re
import sys

path, term, key, value = sys.argv[1:5]
s = open(path).read()
m = re.search(r'^reactivityFeedback\s*\n\{\n', s, re.M)
if not m:
    sys.exit(f'{path}: no reactivityFeedback block')
t = re.compile(r'^    %s\s*\n    \{\n(.*?)^    \}\n' % re.escape(term), re.M | re.S).search(s, m.end())
if not t:
    sys.exit(f'{path}: no term {term}')
body = t.group(1)
body2, n = re.subn(r'^(        %s\s+)[^;\n]+;' % re.escape(key), lambda k: k.group(1) + value + ';',
                   body, count=1, flags=re.M)
if n != 1:
    sys.exit(f'{path}: no keyword {key} in term {term}')
s = s[:t.start(1)] + body2 + s[t.end(1):]
open(path, 'w').write(s)
