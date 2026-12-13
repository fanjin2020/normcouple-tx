"""Rebuild input selection, TMM, expression and dtangle using the archived R workflow, isolated."""
from pathlib import Path
from subprocess import run
import os, sys, json, hashlib
HOME=Path(__file__).resolve().parent
BASE=HOME.parent
SRC=Path(os.environ['NCT_CODE'])
DATA=Path(os.environ['NCT_WORK'])
RAW=DATA/'raw'
PREP=HOME/'replica'
ARCH=DATA/'results'/'blood'
LINUX=ARCH
OUT=HOME/'outputs'
RS=Path(os.environ.get('NCT_RSCRIPT','Rscript'))
if (SRC/'02_preprocess'/'geo.py').is_file():
    sys.path.insert(0,str(SRC/'02_preprocess'))
    import geo
else:
    geo=None  # Synthetic truth checks require no GEO inputs or external checkout.
def main():
    OUT.mkdir(exist_ok=True)
    PREP.mkdir(exist_ok=True)
    assert __debug__ and geo is not None and RS.is_file()
    inputs=[RAW/f for f in [*geo.FILES.values(),'calcNormFactors.R','dtangle_2.0.9.tar.gz']]
    inputs += [SRC/k for k in ['02_preprocess/blood.R','02_preprocess/geo.py','03_analyze/blood_path.R','03_analyze/geometry.R']]
    digest={('raw/'+p.relative_to(RAW).as_posix() if p.is_relative_to(RAW) else 'code/'+p.relative_to(SRC).as_posix()):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
    (OUT/'inputs.json').write_text(json.dumps(digest,indent=2))
    geo.prepare_meta(RAW,PREP)
    run([RS,'--vanilla',SRC/'02_preprocess'/'blood.R',RAW,PREP],check=True)
    for n in ['cohort.csv','target_lanes.csv','reference_libraries.csv','markers.csv','analyzed_lanes.csv','all59/samples.csv','all59/expression.csv.gz','denominators.csv','reference_scale.csv']:
        import gzip
        def data(p):
            b=p.read_bytes()
            return (gzip.decompress(b) if n.endswith('.gz') else b).replace(b'\r\n',b'\n')
        print(n, 'same_bytes',data(PREP/n)==data(DATA/'prepared'/'blood'/n),flush=True)
    target=PREP/'native'
    target.mkdir(exist_ok=True)
    run([RS,'--vanilla','blood_path.R',PREP,RAW,ARCH,target],cwd=SRC/'03_analyze',check=True)
    print((target/'path_local_summary.csv').read_text(),flush=True)
if __name__=='__main__':main()
