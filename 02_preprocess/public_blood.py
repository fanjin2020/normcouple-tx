"""Recreate disease labels and unique donor axes from GEO series metadata."""
import csv,gzip,re,sys
from pathlib import Path
from geo import dump
def metadata(path):
    fields={};char=[]
    with gzip.open(path,'rt',encoding='utf8',newline='') as f:
        for r in csv.reader(f,delimiter='\t'):
            if not r:continue
            if r[0]=='!series_matrix_table_begin':break
            if r[0]=='!Sample_characteristics_ch1':char.append(r[1:])
            elif r[0] in ('!Sample_geo_accession','!Sample_title','!Sample_description','!Sample_source_name_ch1'):
                if r[0] not in fields:fields[r[0]]=r[1:]
    samples=[]
    for i,id in enumerate(fields['!Sample_geo_accession']):
        row={k.replace('!Sample_',''):v[i] for k,v in fields.items()}
        for values in char:
            v=values[i]
            if v:
                key,sep,value=v.partition(': ');assert sep and (key not in row or row[key]==value);row[key]=value
        samples.append(row)
    assert samples and len({s['geo_accession'] for s in samples})==len(samples)
    return samples

def prepare(IN,raw):
    for acc in ('GSE72509','GSE171110','GSE154918'):
        z=metadata(IN/f'{acc}_meta.gz');out=[]
        positive={'GSE72509':{'systemic lupus erythematosus (SLE)'},'GSE171110':{'Severe Covid-19'},'GSE154918':{'Seps_P','Shock_P'}}[acc]
        neg={'GSE72509':'healthy','GSE171110':'Healthy','GSE154918':'Hlty'}[acc]
        for row in z:
            label=row['disease status'] if acc=='GSE72509' else row['status']
            if acc=='GSE154918' and label in ('Seps_FU','Shock_FU','Inf1_P'):continue
            assert label==neg or label in positive
            subject=row['title'].split()[0] if acc=='GSE171110' else row['title']
            if acc=='GSE171110':subject=re.sub(r'-(V|C)$','',subject)
            r=dict(sample_id=row['geo_accession'],subject=subject,exposure=int(label in positive))
            if acc=='GSE154918':
                assert row['Sex'] in ('M','F');r['male']=int(row['Sex']=='M');r['prefix']=subject.split('_')[0]
            out.append(r)
        stats=(len(out),sum(r['exposure'] for r in out));assert stats=={'GSE72509':(117,99),'GSE171110':(54,44),'GSE154918':(79,39)}[acc]
        assert len(set(x['subject'] for x in out))==len(out) and len({x['sample_id'] for x in out})==len(out)
        dump(raw/(acc+'_samples.csv'),out);print(acc,stats,flush=True)


if __name__=="__main__":prepare(*map(Path,sys.argv[1:]))
