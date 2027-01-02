import sys,collections
cur=None; solo=collections.Counter(); combos=collections.Counter(); n=0
ex={}; itg=None
for l in sys.stdin:
    l=l.rstrip()
    if l=='CASE': cur=set(); itg=None; continue
    if l.startswith('INTEGRAND '): itg=l[10:]; continue
    if l.startswith('VERDICT '):
        if l[8:]=='undec' and cur is not None:
            n+=1; k=tuple(sorted(cur)); combos[k]+=1
            if itg: ex.setdefault(k,[]).append(itg)
        cur=None; continue
    if cur is not None and l.startswith('[rde-cert] '): cur.add(l[11:].replace(' (no scope)',''))
print('undecided',n)
for k,v in combos.most_common(12):
    print(v, ' + '.join(k) if k else '(NO MARK: silent decline)')
    for e in ex.get(k,[])[:3]: print('    e.g.', e[:220])
