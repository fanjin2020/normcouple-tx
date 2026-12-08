"""Fetch exact public deposits, never derived outcomes. Existing mismatches are errors."""
import argparse
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import tempfile
import urllib.request
from cache import discover

CATALOG = json.loads(Path(__file__).with_name("sources.json").read_bytes())


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def ranged(url,out):
    """Some GEO gateways serve a single partial object; verify each continuation."""
    pos=0;total=None;chunk=4<<20
    while total is None or pos<total:
        end=pos+chunk-1 if total is None else min(total-1,pos+chunk-1)
        link=url+("&" if "?" in url else "?")+"part="+str(pos)
        req=urllib.request.Request(link,headers={"User-Agent":"NormCouple-Tx-reproduction/1.0","Range":f"bytes={pos}-{end}"})
        with urllib.request.urlopen(req,timeout=90) as reply:
            if reply.status==200 and pos==0:
                shutil.copyfileobj(reply,out,2**20);return
            cr=re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)",reply.headers.get("Content-Range",""))
            if reply.status!=206 or not cr:raise ValueError("Server does not support a verified range")
            start,stop,size=map(int,cr.groups())
            if start!=pos or not start<=stop<=end or stop>=size or (total is not None and size!=total):raise ValueError("Inconsistent response range")
            block=reply.read(stop-start+2)
            if len(block)!=stop-start+1:raise ValueError("Incomplete response range")
            out.write(block);pos=stop+1;total=size

def obtain(name, entry, dest, mirrors, offline, verified=None, used=None):
    path = dest / name
    if path.exists():
        if digest(path) != entry["sha256"]:
            raise ValueError("Existing raw file differs from study SHA-256: " + name)
        return "verified-existing"
    errors = []
    candidates = [p / name for p in mirrors if (p / name).is_file()]
    if verified is not None:
        candidates.insert(0, verified)
    candidates = list(dict.fromkeys(candidates))
    for source in [*candidates, *([] if offline else entry["urls"])]:
        tmp = None
        try:
            with tempfile.NamedTemporaryFile(dir=dest, prefix=name+".", suffix=".part", delete=False) as f:
                tmp = Path(f.name)
                stream = source.open("rb") if isinstance(source, Path) else urllib.request.urlopen(
                    urllib.request.Request(source, headers={"User-Agent":"NormCouple-Tx-reproduction/1.0"}),timeout=60)
                with stream:
                    shutil.copyfileobj(stream,f,2**20)
            if digest(tmp) != entry["sha256"]:
                if isinstance(source,Path):raise ValueError("SHA-256 mismatch (not repinned)")
                with tmp.open("wb") as f:ranged(source,f)
                if digest(tmp)!=entry["sha256"]:raise ValueError("SHA-256 mismatch after range retry (not repinned)")
            os.replace(tmp,path)
            if used is not None and isinstance(source, Path):
                used.append(str(source.resolve()))
            return "verified-local-mirror" if isinstance(source,Path) else source
        except (OSError, ValueError) as exc:
            errors.append(str(exc))
        finally:
            if tmp is not None:
                tmp.unlink(missing_ok=True)
    if offline and candidates and errors:
        raise ValueError(f"{name}: no checksum-matching cached copy; {errors}")
    raise RuntimeError(f"{name}: no matching public input; {errors or 'offline and missing from supplied mirrors'}")


def fetch(tracks, dest, mirrors=(), offline=False, cache_roots=()):
    dest.mkdir(parents=True,exist_ok=True)
    lock=dest/"acquisition.json"
    receipt=json.loads(lock.read_bytes()) if lock.exists() else {}
    wanted={n:v for n,v in CATALOG.items() if set(tracks).intersection(v["tracks"]) and not (dest/n).exists()}
    discovered,_=discover(wanted,cache_roots,exclude=[dest]) if wanted and cache_roots else ({},{})
    for n,v in CATALOG.items():
        if not set(tracks).intersection(v["tracks"]):
            continue
        used=[]
        origin=obtain(n,v,dest,mirrors,offline,discovered.get(n),used)
        if origin!="verified-existing" or n not in receipt:
            receipt[n]=dict(sha256=v["sha256"],origin=origin,bytes=(dest/n).stat().st_size)
            if used:
                receipt[n]["source_path"]=used[0]
        print(n,origin,flush=True)
    temp=dest/".acquisition.tmp"
    temp.write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8");temp.replace(lock)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest",type=Path)
    p.add_argument("tracks",nargs="+",choices=["blood","flow","cortex","banks","core","mixtures","renal","public-blood","physical"])
    p.add_argument("--mirror",type=Path,action="append",default=[])
    p.add_argument("--cache-root",type=Path,action="append",default=[])
    p.add_argument("--offline",action="store_true")
    a=p.parse_args();fetch(a.tracks,a.dest,a.mirror,a.offline,a.cache_root)
