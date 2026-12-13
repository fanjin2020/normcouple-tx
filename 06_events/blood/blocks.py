import os
"""Prepare operator enclosures once per path; bound the top derivative on each whole block."""
from operators import *
import hashlib
from concurrent.futures import ProcessPoolExecutor
def sign():
    return hashlib.sha256(b''.join((HOME/f).read_bytes() for f in ['operators.py','inputs.py','outputs/model.npz'])).hexdigest()
def path(kind,i,count,order):
    return OUT/'blocks'/f'{kind}_{count}_{order}_{i}.npz'
def prepare(req):
    kind,i,count,order=req
    dst=path(*req)
    if dst.exists() and np.load(dst)['sig'].item()==sign():return
    d=Data(kind)
    c,z=build(d,i/count,(i+1)/count,order)
    # f(u)=sum_{k<order-1} c_k u^k + J u^(order-1) for some J in z[-1].
    # The derivative has the corresponding enclosure (order-1)*J' u^(order-2).
    mid=c[:-1,0]
    rad=c[:-1,1]+2e-15*abs(mid)+1e-45
    tail=(abs(z[-1,0])+z[-1,1])*(1+2e-15)+1e-45
    for t in [i/count,(i+0.5)/count,(i+1)/count]:
        a=d.design(t)
        inv=np.linalg.pinv(a)
        e=np.eye(59)-a@inv
        op=np.vstack([inv[1],(inv[1]/e.diagonal())[:,None]*e])
        x=t*count*2-(2*i+1)
        diff=abs(op-np.polynomial.polynomial.polyval(x,mid))
        assert np.max(diff-tail)<1e-11
    np.savez(dst,mid=mid,rad=rad,tail=tail,sig=sign())
    return tail.max()
if __name__=='__main__':
    (OUT/'blocks').mkdir(exist_ok=True)
    checkcrit(Data())
    start=time.perf_counter()
    with ProcessPoolExecutor(max_workers=int(os.environ.get('NCT_WORKERS',2))) as pool:
        for tag,num,order in [('refit',64,11),('linear',32,11)]:
            for i,tail in enumerate(pool.map(prepare,[(tag,j,num,order) for j in range(num)])):
                if i%8==0 or i+1==num:print(tag,i+1,tail,round(time.perf_counter()-start,2),flush=True)
