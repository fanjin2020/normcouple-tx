"""Exhaustive small-rank adversarial checks; no import of either solver."""
from itertools import product, combinations, combinations_with_replacement as bags
from functools import lru_cache
from pathlib import Path
import json
@lru_cache(None)
def select(x):
    # x_i is the first integer BH rank that admits i (m+1 = never).
    # Brute force the largest self-consistent subset, not a step-up sort.
    m=len(x)
    for size in range(m,0,-1):
        for group in combinations(range(m),size):
            if all(x[j]<=size for j in group):return frozenset(group)
    return frozenset()
def local(m):
    result=dict(boxes=0,qualifying=0,coalitions=0,empty_low=0,passengers=0)
    for batch in bags(list(product(range(1,m+2),repeat=2)),m):
        result['boxes']+=1
        a,b=zip(*batch)
        if len(select(a))>len(select(b)):a,b=b,a
        low=select(a);high=select(b)
        L=len(low);H=len(high)
        if L==H:continue
        optimistic=tuple(map(min,a,b));pessimistic=tuple(map(max,a,b))
        if len(select(pessimistic))!=L:continue
        feasible=[k for k in range(L+1,m+1) if sum(x<=k for x in optimistic)>=k]
        if feasible!=[H]:continue
        uncertain=[i for i in range(m) if optimistic[i]<=H<pessimistic[i]]
        if len(uncertain)!=1 or sum(x<=H for x in pessimistic)!=H-1:continue
        j=uncertain[0]
        assert low<high and j in high-low
        result['qualifying']+=1
        result['empty_low']+=int(not L);result['passengers']+=int(H>L+1)
        for choices in product([0,1],repeat=m):
            x=tuple(batch0[i] for i,batch0 in enumerate((a,b)[q] for q in choices))
            assert select(x)==(high if choices[j] else low)
            result['coalitions']+=1
    return result
def returns(m):
    # A monotone real curve may occupy the same rank bin at consecutive observations.
    seq=[x for x in product(range(1,m+2),repeat=3) if x[0]<=x[1]<=x[2] or x[0]>=x[1]>=x[2]]
    out=dict(triples=0,complete_returns=0,reverse=0,one_member=0)
    for batch in bags(seq,m):
        out['triples']+=1
        a,b,c=zip(*batch)
        lo=select(a);hi=select(b)
        if lo!=select(c) or not (hi<lo or lo<hi):continue
        out['complete_returns']+=1
        out['reverse']+=int(hi<lo);out['one_member']+=int(len(hi-lo)==1)
        assert lo<hi and len(hi-lo)>1
        h=len(hi)
        falling={j for j in hi-lo if a[j]>h>=b[j]}
        rising={j for j in hi-lo if b[j]<=h<c[j]}
        assert falling and rising and not (falling&rising)
    return out
def bad_examples():
    # Same low/high rank but absence of a common floor even for a genuine switch.
    # With no monotonicity a singleton can leave then return. Simultaneous changes need not identify a single trigger.
    assert [len(select(x)) for x in [(1,),(2,),(1,)]]==[1,0,1]
    assert [len(select(x)) for x in [(3,3),(2,3),(3,2),(2,2)]]==[0,0,0,2]
    assert select((1,3))!=select((3,1)) and len(select((1,3)))==len(select((3,1)))
    # Endpoints alone, even with a unique change at c_H, do not imply a fixed low list for mixed vectors.
    a=(1,3);b=(2,2)
    assert select(a)=={0} and select(b)=={0,1} and not select((2,3))
    # An isolated equality at the exact threshold counts; an event cannot be assumed transversal.
    assert [len(select(x)) for x in [(2,),(1,),(2,)]]==[0,1,0]
    return ['nonmonotone singleton','two tied triggers','same size distinct sets','missing shared floor','isolated equality']
if __name__=='__main__':
    assert __debug__
    obj=dict(local={m:local(m) for m in (1,2,3,4,5)},returns={m:returns(m) for m in (1,2,3,4)},
             controls=bad_examples())
    obj['violations']=0
    out=Path(__file__).resolve().parent/'reports';out.mkdir(exist_ok=True)
    (out/'claims.json').write_text(json.dumps(obj,indent=2))
    print(obj)

