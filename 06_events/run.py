"""Replay the event study in an empty directory. Run after the cortex and blood tracks."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
THREADS = ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS')


def digest(file):
    with file.open('rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()


def preflight(work):
    for group in ('cortex','blood'):
        for stage in ('prepared','results'):
            loc = work/stage/group
            receipt = json.loads((loc/'.completed.json').read_text(encoding='utf8'))
            for name, sha in receipt['files'].items():
                if digest(loc/name) != sha:
                    raise ValueError('Receipt mismatch: '+str(loc/name))
    for name, sha in json.loads((HERE/'raw_sha256.json').read_text()).items():
        if digest(work/'raw'/name) != sha:
            raise ValueError('Raw source mismatch: '+name)
    for name, sha in json.loads((HERE/'baseline_sha256.json').read_text()).items():
        data=(HERE.parent/name).read_bytes().replace(b'\r\n',b'\n')
        if hashlib.sha256(data).hexdigest()!=sha:
            raise ValueError('Baseline source mismatch: '+name)


def timer_executable(path):
    # Resolving a venv's bin/python symlink would select the base interpreter.
    exe = path.expanduser().absolute()
    if not exe.is_file():
        raise FileNotFoundError(exe)
    if not os.access(exe, os.X_OK):
        raise PermissionError(exe)
    return exe


def check_environment(exe, pins, env):
    probe = (
        'import sys,json,numpy,pandas,flint; '
        'print(json.dumps([sys.executable,sys.prefix,list(sys.version_info[:2]),'
        '{"numpy":numpy.__version__,"pandas":pandas.__version__,"python-flint":flint.__version__}]))'
    )
    result = subprocess.run([str(exe), '-B', '-X', 'utf8', '-c', probe], env=env,
                            cwd=HERE, check=True, stdout=subprocess.PIPE, encoding='utf8')
    binary, prefix, version, actual = json.loads(result.stdout)
    required = dict(line.strip().split('==', 1) for line in pins.read_text(encoding='utf8').splitlines()
                    if line.strip() and not line.lstrip().startswith('#'))
    print(pins.name, binary, 'prefix:', prefix, 'Python:', version, actual, flush=True)
    if version != [3, 12] or actual != required:
        raise RuntimeError(f'{binary}: expected Python 3.12 and {required} from {pins.name}')


def run(a):
    if not __debug__:
        raise RuntimeError('Do not disable assertions.')
    work=a.work.resolve(strict=True)
    dest=a.out.resolve()
    for folder in [work,HERE.parent]:
        if dest==folder or folder in dest.parents:
            raise ValueError('Keep output outside the baseline and the code tree.')
    if dest.exists():
        raise FileExistsError('Choose a new, unused output path: '+str(dest))
    rs=shutil.which(a.rscript)
    if not rs:raise FileNotFoundError('Rscript not found')
    bench=timer_executable(a.bench_python)
    env=dict(os.environ,NCT_CODE=str(HERE.parent),NCT_WORK=str(work),NCT_RSCRIPT=str(Path(rs).resolve()),
             NCT_WORKERS=str(a.workers),**{k:'1' for k in THREADS})
    def py(cwd,script,*args,exe=sys.executable):
        print('Running:',Path(cwd).name,script,*args,flush=True)
        subprocess.run([str(exe),'-B','-X','utf8',str(script),*map(str,args)],
                       cwd=cwd,env=env,check=True)
    check_environment(sys.executable, HERE/'requirements.txt', env)
    check_environment(bench, HERE/'timing-requirements.txt', env)
    preflight(work)
    if a.check_only:
        print('Input receipts and program dependencies verified.')
        return
    dest.mkdir(parents=True)
    frozen={}
    for sub in ('blood','cortex','validation'):
        root=dest/sub
        root.mkdir()
        for f in (HERE/sub).iterdir():
            if f.suffix not in ('.R','.py'):continue
            shutil.copy2(f,root/f.name)
            frozen[sub+'/'+f.name]=digest(f)
    (dest/'freeze.json').write_text(json.dumps(frozen,indent=2),encoding='utf8')
    blood,cortex,val=(dest/k for k in ('blood','cortex','validation'))
    reports=val/'reports'
    reports.mkdir()
    for script in ('replay','inputs','blocks','events','verify','native','analyze','audit',
                   'resolution','pulses','monotone','confirm','truth','truth_hc3','validate_outputs'):
        py(blood,script+'.py')
    for script in ('baseline','source_audit'):
        py(cortex,script+'.py')
    py(cortex,'search.py',a.workers)
    for script in ('alternate','independent','recheck','summary','roundtrip'):
        py(cortex,script+'.py')
    subprocess.run([rs,'--vanilla','native.R',str(work/'prepared/cortex'),str(cortex/'outputs')],
                   env=env,cwd=cortex,check=True)
    for script in ('audit','verify_tables'):
        py(cortex,script+'.py')
    for cohort,second in [('blood','refit'),('cortex','logratio')]:
        for path in ('linear',second):
            for task in ('peers','timing'):
                py(val,'extras.py',cohort,path,task)
    for script in ('claims','scope','truth_cortex'):
        py(val,script+'.py')
    py(val,'bench.py',exe=bench)
    py(HERE,'collect.py','--work',work,'--blood',blood/'outputs','--cortex',cortex/'outputs',
       '--reports',reports,'--out',dest/'source')
    py(HERE,'check.py','--source',dest/'source')
    subprocess.run([rs,'--vanilla',str(HERE/'example_audit.R'),str(work/'prepared/cortex'),
                    str(dest/'source'),str(reports/'example_check.csv')],env=env,check=True)
    print('Ready for figures.py --source',dest/'source')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work',type=Path,required=True,help='Completed V3.0.1 study directory')
    ap.add_argument('--out',type=Path,required=True,help='New event output directory')
    ap.add_argument('--rscript',default='Rscript')
    ap.add_argument('--workers',default=2,type=int,choices=range(1,9))
    ap.add_argument('--bench-python',type=Path,required=True,help='Serial timing environment')
    ap.add_argument('--check-only',action='store_true')
    run(ap.parse_args())

