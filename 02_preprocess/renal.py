"""GSE65391: collapse uniquely annotated probes; retain eligible independent visits."""
import csv,gzip,json,sys
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
def inputs(raw):
    with gzip.open(raw/'GPL10558.annot.gz','rt',encoding='utf8',errors='strict') as f:
        for line in f:
            if line.startswith('!platform_table_begin'):break
        probe={}
        for r in csv.DictReader(f,delimiter='\t'):
            if r['ID'].startswith('!'):break
            g=r['Gene ID'].strip()
            if g.isdigit():assert r['ID'] not in probe;probe[r['ID']]=g
    meta={};a={};group=defaultdict(list)
    with gzip.open(raw/'GSE65391_series_matrix.txt.gz','rt',encoding='utf8') as f:
        for line in f:
            if 'series_matrix_table_begin' in line:break
            if not line.startswith('!Sample_'):continue
            row=next(csv.reader([line],delimiter='\t'))
            if row[0]=='!Sample_geo_accession':gsm=row[1:]
            if row[0]=='!Sample_characteristics_ch1':
                kv=[v.split(': ',1) for v in row[1:]]; key=kv[0][0];assert all(v[0]==key for v in kv)
                if key not in ('subject','batch','visit','set','disease state','batch_replicate','renal','neutrophil_percent','lymphocyte_percent','monocyte_percent','oral_steroids_category','steroid_iv_category'):continue
                if key in meta:assert meta[key]==[v[1] for v in kv]
                meta[key]=[v[1] for v in kv]
        head=next(csv.reader([next(f)],delimiter='\t'));assert head[1:]==gsm and len(set(gsm))==len(gsm)
        idx=[];keep=[];fields=('neutrophil_percent','lymphocyte_percent','monocyte_percent'); omitted=Counter()
        for i,id in enumerate(gsm):
            if meta['disease state'][i]!='SLE' or meta['batch_replicate'][i]!='FALSE':continue
            assert meta['set'][i] in ('Training','Test') and meta['renal'][i] in ('0','1')
            try:y=[float(meta[k][i]) for k in fields]
            except ValueError:omitted['cbc_missing']+=1;continue
            if not all(np.isfinite(y)) or min(y)<0 or max(y)>100 or not 0<sum(y)<=101:omitted['invalid_percent']+=1;continue
            if not meta['visit'][i].isdigit():omitted['no_visit_order']+=1;continue
            keep.append(dict(id=id,subject=meta['subject'][i],split=meta['set'][i],renal=int(meta['renal'][i]),visit=int(meta['visit'][i]),
                             cbc=y,oral=meta['oral_steroids_category'][i],iv=meta['steroid_iv_category'][i],batch=meta['batch'][i]));idx.append(i)
        seen=set()
        for line in f:
            if line.startswith('!series_matrix_table_end'):break
            k,rest=line.split('\t',1);k=k.strip('"');assert k not in seen;seen.add(k)
            if k not in probe:continue
            values=np.fromstring(rest,sep='\t');assert len(values)==len(gsm)
            v=values[idx];g=probe[k]
            if g not in a:a[g]=v.copy()
            else:a[g]+=v
            group[g].append(k)
    genes=sorted(a,key=int);E=np.stack([a[g]/len(group[g]) for g in genes],axis=1)
    assert np.isfinite(E).all() and len(keep)==len({(s['subject'],s['visit']) for s in keep})
    return keep,genes,E,dict(omitted)


if __name__=="__main__":
    raw,out=map(Path,sys.argv[1:]);samples,genes,e,excluded=inputs(raw)
    (out/"visits.json").write_text(json.dumps([samples,genes,excluded]))
    np.save(out/"expression.npy",e,allow_pickle=False)
