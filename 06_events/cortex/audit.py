"""Final, table-driven reconciliation and independent checks of the two old unresolved genes."""
from base import *
def audit_tables(kind):
    s=get(kind+'_summary');src=get(kind+'_search');al=get(kind+'_alternate')
    events=read(OUT/(kind+'_events.csv'));moves=read(OUT/(kind+'_moves.csv'));svd=read(OUT/(kind+'_svd.csv'))
    cls=read(OUT/(kind+'_classes.csv'));peer=read(OUT/(kind+'_endpoint.csv'))
    sets={u['gene'] for u in cls if int(u['TMM'])}
    final={u['gene'] for u in cls if int(u['MRN'])}
    assert len(sets)==2752 and len(final)==2031 and len(cls)==M
    assert len(sets^final)==817==len(peer)
    assert not src['gaps'] and not al['gaps'] and al['matched']==len(events)==len(svd)==s['events']
    by=defaultdict(list);at=defaultdict(list);margins=[]
    for v in moves:
        by[v['gene']].append(v);at[int(v['event'])].append(v)
        assert int(v['passenger'])==int(v['gene']!=v['trigger'])
    assert len(by)==s['genes']==sum(r['current']=='witnessed' for r in cls) and len(moves)==s['changes']
    assert len(moves)-len(events)==s['followers']
    assert all(r['previous']==r['current'] or r['previous']=='unresolved' for r in cls)
    order=[u['gene'] for u in cls]
    seen={0:sets.copy()}
    pulses=read(OUT/(kind+'_roundtrips.csv'))
    keep={int(w['first'])+i for w in pulses for i in [-1,0,1]}
    original=[];two_back=None
    for j,(u,v) in enumerate(zip(events,svd),1):
        assert u['event']==v['event']==str(j) and u['old']==v['old'] and u['new']==v['new'] and u['trigger']==v['trigger']
        crew=set(u['members'].split(';'))
        assert len(crew)==int(u['n'])==int(v['members'])==len(at[j])
        assert crew==set(x['gene'] for x in at[j]) and u['trigger'] in crew
        assert int(u['old'])==len(sets)
        previous=sets
        sets=sets^crew
        assert int(u['new'])==len(sets)
        if sets==two_back:original.append(j-1)
        two_back=previous
        assert (float(v['left_score_minus_critical'])<0)==(int(u['new'])>int(u['old']))
        assert float(v['left_score_minus_critical'])*float(v['right_score_minus_critical'])<0
        margins.extend([abs(float(v[z+'_score_minus_critical'])) for z in ['left','right']])
        if j in keep:seen[j]=sets
    assert sets==final
    for v in peer:
        block=by[v['gene']]
        assert v['last_trigger']==block[-1]['trigger'] and v['first_trigger']==block[0]['trigger']
        assert len(block)%2==1 and len(block)==int(v['moves'])
    assert sum(int(v['endpoint_peer']) for v in peer)==182
    assert sum(v['endpoint_peer']!=v['last_passenger'] for v in peer)==s['endpoint']['endpoint_last']
    changed=seen[0]^final
    assert [r['gene'] for r in peer]==[v for v in order if v in changed]
    assert original==[int(r['first']) for r in pulses]
    assert len(pulses)==s['pulses']['n']
    directions=read(OUT/(kind+'_member_directions.csv'))
    native=read(OUT/(kind+'_native_R.csv'))
    fits=read(OUT/(kind+'_trip_fits.csv'))
    assert len(fits)==len(native)==3*len(directions)
    maxp=maxq=0.
    for e,f in zip(fits,native):
        assert all(e[k]==f[k] for k in ['first','position','gene','rank','selected'])
        maxp=max(maxp,abs(float(e['p'])-float(f['p'])))
        maxq=max(maxq,abs(float(e['q'])-float(f['q'])))
    assert maxq<1e-9 and maxp<1e-9
    masks=np.fromfile(OUT/(kind+'_R_masks.bin'),dtype=np.uint8).reshape(3*len(pulses),-1)
    k=0
    for v in pulses:
        i=int(v['first'])
        assert set(v['members'].split(';'))==seen[i-1]^seen[i]
        for sample in [seen[i-1],seen[i],seen[i+1]]:
            mask=np.array([g in sample for g in order])
            assert np.array_equal(np.packbits(mask,bitorder='little'),masks[k])
            k+=1
    for r in directions:
        vec=[float(e['p']) for e in native if e['first']==r['first'] and e['gene']==r['gene']]
        if r['p_direction']=='increasing':assert vec[0]<vec[1]<vec[2]
        if r['p_direction']=='decreasing':assert vec[0]>vec[1]>vec[2]
    unusual=[r for r in directions if r['cell_direction'] not in ('increasing','decreasing')]
    return dict(native_R_sets=k,decisions=k*M,member_rows=len(directions),p_error=maxp,q_error=maxq,
        svd_min_squared_t_margin=min(margins),substitutions=2*len(moves),cell_exceptions=unusual)
def special():
    from roundtrip import dscore
    d=Data('linear');g=d.index['25803']
    def slope(t):return float(-dscore(d,t,[g])[1][0])
    left,right=.05,.075
    assert slope(left)<0<slope(right)
    for _ in range(32):
        mid=(left+right)/2
        if slope(mid)<0:left=mid
        else:right=mid
    pts=[.05,.05420692265033722,.059,.060,(left+right)/2,.075]
    curve=[]
    for t in sorted(pts):
        b,s=d.fit(t,[g]);p=prob(abs(b)/s)
        curve.append(dict(t=t,p=float(p[0]),opposite_t2_derivative=slope(t)))
    assert min(r['p'] for r in curve)<min(curve[0]['p'],curve[-1]['p'])
    write(OUT/'25803_direction_check.csv',curve)
    return dict(numerical_minimum=(left+right)/2)
def full():
    dirs()
    out={kind:audit_tables(kind) for kind in KINDS}
    x,y=[[v for v in read(OUT/(k+'_classes.csv'))] for k in KINDS]
    assert [v['gene'] for v in x]==[v['gene'] for v in y]
    old=get('original_bound')
    assert not old['unresolved_after'] and set(old['depth10_nonseparated'])=={'10274','5121'}
    assert all(u['current']=='never_selected' and v['current']=='witnessed' for u,v in zip(x,y) if u['gene'] in old['depth10_nonseparated'])
    assert sum('witnessed' in (u['current'],v['current']) for u,v in zip(x,y))==991
    assert sum(u['current']==v['current']!='witnessed' for u,v in zip(x,y))==15170
    out['exception']=special()
    print(out);save('audit',out)
if __name__=='__main__':full()
