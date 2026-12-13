"""Independent read of SOFT, all included count columns and sample order. No repeated pipeline parser."""
from base import *
import tarfile
def run():
    dirs()
    people=read(PREP/'samples.csv');ids={x['sample_id']:j for j,x in enumerate(people)}
    s=gzip.open(RAW/'GSE125583_family.soft.gz','rt').read().split('^SAMPLE = ')[1:]
    meta={}
    for z in s:
        lines=z.splitlines()
        gsm=lines[0].strip()
        fields=dict(x.split(' = ',1)[1].split(': ',1) for x in lines if x.startswith('!Sample_characteristics_ch1 = '))
        meta[gsm]=fields
    assert len(s)==len(meta)==289 and len(ids)==len(people)==288
    missing=[]
    for key,r in meta.items():
        assert r['diagnosis'] in ["Alzheimer's disease",'control'] and r['tissue']=='fusiform gyrus'
        if key not in ids:
            try:age=float(r['age'])
            except ValueError:age=None
            assert age is None or not 18<=age<=120 or r['Sex'] not in ('F','M')
            missing.append(dict(case=r['diagnosis']!='control',age_eligible=age is not None and 18<=age<=120,sex_eligible=r['Sex'] in ('F','M')))
        else:
            a=people[ids[key]]
            assert a['subject']==r['case id'] and r['Sex']==('M' if a['male']=='1' else 'F')
            assert a['exposure']==str(int(r['diagnosis']!='control')) and 18<=float(r['age'])==float(a['age'])<=120
    assert len(missing)==1
    axis=[r['gene'].encode() for r in read(PREP/'background.csv')]
    counts=np.memmap(PREP/'counts.bin',mode='r',dtype='<i4',shape=(N,len(axis)))
    seen=set();eligible=np.zeros(len(axis),int)
    with tarfile.open(RAW/'GSE125583_RAW.tar','r:') as tar:
        for member in tar:
            gsm=member.name.partition('_')[0]
            assert gsm in meta and gsm not in seen
            seen.add(gsm)
            if gsm not in ids:continue
            b=gzip.decompress(tar.extractfile(member).read()).splitlines()
            body=b.index(b'ID_REF\tVALUE\tcount')+1
            row=[line.split(b'\t') for line in b[body:]]
            assert [x[0] for x in row]==axis
            x=np.asarray([v[2] for v in row],dtype=np.int64)
            assert np.array_equal(x,counts[ids[gsm]]) and np.all(x>=0)
            eligible+=(x*1000000>=x.sum())
    assert seen==set(meta)
    assert sum(eligible>=144)==M+148
    for file,digest in get('baseline')['prepared_inputs'].items():assert sha(PREP/file)==digest
    for file,digest in get('baseline')['raw_inputs'].items():
        if file!='fraction_source':assert sha(RAW/file)==digest
    report=dict(series=len(s),included=len(people),excluded=missing,matched_counts=len(people)*len(axis),
      cpm_pass=int(sum(eligible>=144)),marker_removal=148,final=M)
    print(report,flush=True);save('source_reaudit',report)
if __name__=='__main__':run()
