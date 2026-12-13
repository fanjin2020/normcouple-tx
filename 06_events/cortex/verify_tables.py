"""Standard-library audit of the exported cortical tables, also usable without real inputs."""
import hashlib,csv,json
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'outputs'
def rows(f):
    with (OUT/(f+'.csv')).open(encoding='utf8',newline='') as h:return list(csv.DictReader(h))
def meta(f):return json.loads((OUT/(f+'.json')).read_text('utf8'))
def review(k):
    ev=rows(k+'_events');ref=rows(k+'_svd')
    s=meta(k+'_summary');tr=rows(k+'_roundtrips');M=rows(k+'_member_directions')
    old=rows(k+'_classes');glist=[v['gene'] for v in old]
    assert len(set(glist))==len(glist)==16161
    idx={v:i for i,v in enumerate(glist)}
    mask=sum(1<<idx[w['gene']] for w in old if w['TMM']=='1')
    states=[mask];seen=Counter();crews=[]
    assert len(ev)==len(ref)==s['events']==meta(k+'_alternate')['matched']
    for r,z in zip(ev,ref):
        assert r['trigger']==z['trigger'] and float(z['left_score_minus_critical'])*float(z['right_score_minus_critical'])<0
        assert int(r['old'])==mask.bit_count()
        group=r['members'].split(';');assert len(group)==int(r['n'])==int(z['members'])
        assert r['trigger'] in group
        crew=sum(1<<idx[g] for g in group);crews.append(crew)
        mask^=crew;states.append(mask);seen.update(group)
        assert mask.bit_count()==int(r['new']) and float(r['right'])-float(r['left'])<=4e-9
    assert mask==sum(1<<idx[w['gene']] for w in old if w['MRN']=='1')
    assert all(seen[v['gene']]==int(v['moves']) for v in old)
    assert len(seen)==s['genes'] and sum(seen.values())==s['changes']
    pulses=[i for i in range(1,len(ev)) if states[i-1]==states[i+1]]
    assert pulses==[int(x['first']) for x in tr]
    assert all(r['trigger1']!=r['trigger2'] and r['direction']=='entry' for r in tr)
    bits=(OUT/(k+'_R_masks.bin')).read_bytes();size=(len(old)+7)//8
    assert len(bits)==size*3*len(tr)
    for j,i in enumerate(pulses):
        for m in range(3):
            u=size*(3*j+m)
            assert states[i+m-1]==int.from_bytes(bits[u:u+size],'little')
    for g in s['grids']:
        bins=[0]*(g['n']-1)
        for e,c in zip(ev,crews):
            b=int(float(e['left'])*len(bins))
            assert b==int(float(e['right'])*len(bins));bins[b]^=c
        assert sum(v.bit_count() for v in bins)==g['changes']
    assert len(M)==s['pulses']['member_occurrences']
    assert not [w for w in M if w['p_direction'] not in ['increasing','decreasing']]
    print(k,len(ev),'times;',sum(seen.values()),'gene transitions;',len(pulses),'round trips;',3*len(pulses),'R sets')
    return set(seen)
def main():
    if not __debug__:raise RuntimeError('Assertions required')
    if (ROOT/'SHA256.json').exists():
        for f,v in json.loads((ROOT/'SHA256.json').read_text()).items():
            assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==v,f
    a,b=review('linear'),review('logratio')
    assert len(a|b)==991 and len(a&b)==930
    assert not meta('original_bound')['unresolved_after']
    assert meta('source_reaudit')['final']==16161
    print('Verified.')
if __name__=='__main__':main()
