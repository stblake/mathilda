import json, sys
S = '/private/tmp/claude-501/-Users-user-Mathilda-dev-Mathilda/1f104314-f8a9-4a68-8fdb-bd4f5d351056/scratchpad/'
w = sys.argv[1]
m = json.load(open(S + 'tri_' + w + '.json'))
for l in open(S + 'tri_' + w + '.out'):
    p = l.rstrip('\n').split('\t')
    if len(p) < 2:
        continue
    toks = p[1].strip('{}').split(', ')
    flags = ''.join('.' if t.startswith('0') else ('?' if ('Abs' in t or 'Indet' in t or 'Infinity' in t) else 'X') for t in toks)
    fam, src, F = m.get(p[0], ('?', '?', ''))
    print(p[0], fam, src, flags, '|', F[:110])
