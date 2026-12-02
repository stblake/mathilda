import json, random, sys
D = '/Users/user/Mathilda_dev/Mathilda/.claude/worktrees/agent-af5a2ea25124fadd7/docs/notes/possiblezeroq_data/'
S = '/private/tmp/claude-501/-Users-user-Mathilda-dev-Mathilda/1f104314-f8a9-4a68-8fdb-bd4f5d351056/scratchpad/'
C = {}
for l in open(D + 'results_C.jsonl'):
    r = json.loads(l); C[r['key']] = r
R = {}
for l in open(D + 'results_R.jsonl'):
    r = json.loads(l); R[r['key']] = r
which = sys.argv[1]
if which == 'UZFF':
    ks = sorted(k for k in R if R[k]['set'] == 'UZ' and R[k]['verdict'] == 'F' and C[k]['verdict'] == 'F')
    samp = random.Random(7).sample(ks, 40) + ['4aa0d9f6662d934a']
else:
    ks = sorted(k for k in R if R[k]['set'] == 'UZ' and R[k]['verdict'] == 'T' and C[k]['verdict'] == 'F')
    samp = random.Random(7).sample(ks, 20)
pts = '{73/100, -173/100, 29/10, -41/100, 53/10, -37/10, 13/100, -9/100, 3/10 + 2 I, -1 + 3 I}'
body = ['tri[id_, f_, s_] := Module[{F = ToExpression[s], r, v}, r = D[F, x] - f; v = Table[Quiet[Abs[N[r /. x -> p, 40]]], {p, ' + pts + '}]; Print[id, "\\t", InputForm[N[v, 3]]]];']
cases = {}
for l in open('/Users/user/Mathilda_dev/Mathilda/benchmarks/267-simplify-residuals/cases.jsonl'):
    c = json.loads(l)
    if c['key'] in samp:
        cases[c['key']] = c
for k in samp:
    c = cases[k]
    body.append(f'tri["{k}", {c["f"]}, "{c["F"]}"];')
open(S + 'tri_' + which + '.m', 'w').write('\n'.join(body) + '\n')
json.dump({k: (cases[k]['family'], [s[2] for s in cases[k]['srcs']][:1], cases[k]['F'][:160]) for k in samp},
          open(S + 'tri_' + which + '.json', 'w'))
