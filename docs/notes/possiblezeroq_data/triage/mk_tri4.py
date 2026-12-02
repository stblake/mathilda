import json
S = '/private/tmp/claude-501/-Users-user-Mathilda-dev-Mathilda/1f104314-f8a9-4a68-8fdb-bd4f5d351056/scratchpad/'
keys = ['f9f4e2b5eb57172f', '6c0430fc710d5fd7', 'd7fea49f16c87eae', '11c98660aaece04f', '11da93f2ed31b4c5',
        '73a40813208fe89b', '0aeaa6ba3035ee98', '4aa0d9f6662d934a']
body = ['tri[id_, f_, s_] := Module[{F = ToExpression[s], r, re, cx, mr, mc},'
        ' r = D[F, x] - f;'
        ' re = Table[Quiet[Abs[N[r /. x -> p, 40]]], {p, -6, 6, 37/100}];'
        ' cx = Table[Quiet[Abs[N[r /. x -> p, 40]]], {p, Flatten[Table[a + b I, {a, -5, 5, 9/7}, {b, -5, 5, 9/7}]]}];'
        ' mr = Max[Select[re, NumericQ]]; mc = Max[Select[cx, NumericQ]];'
        ' Print[id, "\\tmaxreal=", N[mr, 3], "\\tmaxcplx=", N[mc, 3], "\\tPZQ k=1..8: ", Table[PossibleZeroQ[k r], {k, 8}], "\\tR k=1..8: ", Table[PossibleZeroQ[k r, Element[x, Reals]], {k, 8}]]];']
cases = {}
for l in open('/Users/user/Mathilda_dev/Mathilda/benchmarks/267-simplify-residuals/cases.jsonl'):
    c = json.loads(l)
    if c['key'] in keys:
        cases[c['key']] = c
for k in keys:
    c = cases[k]
    body.append(f'tri["{k}", {c["f"]}, "{c["F"]}"];')
    print(k, 'f=', c['f'][:100], '\n   F=', c['F'][:300])
open(S + 'tri4.m', 'w').write('\n'.join(body) + '\n')
