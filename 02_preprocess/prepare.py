import argparse
from pathlib import Path
import subprocess
from geo import prepare_meta
from flow_meta import prepare

def run(track, raw, out, rscript):
    out.mkdir(parents=True,exist_ok=True)
    src=Path(__file__).resolve().parent
    prepare_meta(raw,out,reference_only=track=="flow")
    if track=="flow":
        prepare(raw,out)
        args=(src/"flow.R",raw,out/"reference_libraries.csv",out)
    else:
        args=(src/"blood.R",raw,out)
    subprocess.run([rscript,"--vanilla",*map(str,args)],check=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("track",choices=["blood","flow"]);p.add_argument("raw",type=Path)
    p.add_argument("out",type=Path);p.add_argument("rscript");a=p.parse_args()
    run(a.track,a.raw,a.out,a.rscript)
