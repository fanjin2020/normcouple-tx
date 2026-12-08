import json,sys
from pathlib import Path
from importlib.metadata import version
cfg=json.loads((Path(__file__).resolve().parents[1]/"environment/historical.json").read_bytes())
if sys.version.split()[0]!=cfg["python"] or any(version(p)!=cfg["python_packages"][p] for p in ("numpy","pandas","scipy")):raise RuntimeError("Use the pinned historical mixture interpreter and packages")
from mixtures.brain import run
src,out=map(Path,sys.argv[1:])
for kind in ("alignment","exclusion"):
    d=out/kind;d.mkdir();run(kind,src/"pseudobulk.npz",src/"doses.csv",d)
