"""Second audit: allow arbitrary nonmonotone background genes. Only changing members must be monotone."""
import itertools as it
from pathlib import Path
import json
def check(m):
    coords=range(1,m+2)
    # Independently compute BH by lowering the rank until the number passing is fixed.
    cache={}
    for v in it.product(coords,repeat=m):
        k=m
        while True:
            z=sum(x<=k for x in v)
            if z==k:break
            k=z
        cache[v]=sum((1<<j) for j,x in enumerate(v) if x<=k)
    triples=list(it.product(coords,repeat=3))
    n=eligible=covered=0;excluded=0
    for a in it.combinations_with_replacement(triples,m):
        n+=1
        x,y,z=zip(*a)
        s=cache[x]
        if cache[z]!=s:continue
        t=cache[y]
        if t==s or (s&t) not in (s,t):continue
        change=s^t
        ids=[i for i in range(m) if change>>i&1]
        if any((x[j]-y[j])*(y[j]-z[j])<0 for j in ids):
            excluded+=1;continue
        eligible+=1
        assert s&t==s and len(ids)>1
        k=t.bit_count()
        assert all(y[j]<=k for j in ids)
        first={j for j in ids if x[j]>k}
        final={j for j in ids if z[j]>k}
        assert first and final and not first&final
        covered+=int(all((b-c)*(c-d)>=0 for b,c,d in a))
    return dict(triples=n,returns=eligible,old_subset=covered,nonmonotone_background=eligible-covered,
                failing_monotonicity=excluded)
if __name__=='__main__':
    assert __debug__
    f=Path(__file__).resolve().parent/'reports'
    previous=json.loads((f/'claims.json').read_text())
    obj={}
    for i in range(1,5):
        obj[i]=r=check(i)
        assert r['old_subset']==previous['returns'][str(i)]['complete_returns']
        print(i,r,flush=True)
    (f/'scope.json').write_text(json.dumps(obj,indent=2))

