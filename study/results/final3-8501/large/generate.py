from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,wait,FIRST_COMPLETED
from functools import lru_cache
import threading,subprocess,json,time,fcntl,os
import pandas as pd,numpy as np
from rcpgenerator import Packing
from solver import run

root=Path(__file__).resolve().parent
os.chdir(root)
lock=open("batch.lock","w")
fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)

mutex=threading.Lock()
@lru_cache(None)
def scaffold(seed,n):
    d=np.random.default_rng(seed).normal(3500,175,n)
    p=Packing(N=n,Ndim=3,phi=.06,box=[1]*3,walls=[0]*3,seed=seed,dist={"type":"custom","custom":d.tolist()})
    p.pack()
    return np.array(p.positions)%1,np.array(p.diameters).ravel()/2
def job(row,seed):
    name=f"{row.point}-S{seed}"
    done=Path(name+".json")
    if done.exists():return json.loads(done.read_text())
    start=time.monotonic(); t=np.array([row.large_pct,row.medium_pct,row.fine_pct]);t=t/t.sum()
    vol=lambda r:4*np.pi/3*np.sum(r**3)
    with mutex: pos,r=scaffold(seed,row.n_coarse)
    # Use a dilute start when insertion of the dominant smaller class would exhaust its budget.
    for initial in (.48,.445,.410,.375,.340,.305,.270,.235):
        if initial*max(t[1:])>.31:continue
        np.savetxt(name+".txt",np.column_stack((pos,r*(initial*t[0]/vol(r))**(1/3))))
        trials=max(2500000,int(row.N_est*50))
        raw=subprocess.check_output(["./insert",name+".txt",name+".bin",str(seed),("500000" if row.point.startswith("Map") else "1000000"),str(20000000 if row.point.startswith("Map") else trials),str(initial*t[1]),str(initial*t[2])],text=True)
        n=np.fromstring(raw,sep=" ",dtype=int)
        a=np.fromfile(name+".bin").reshape(-1,4); groups=np.split(a,np.cumsum(n)[:-1])
        scale=np.array([initial*w/vol(g[:,3]) for w,g in zip(t,groups)])
        if max(scale)<=1+1e-9:break
    else:raise RuntimeError("initialization "+name)
    for g,k in zip(groups,scale):g[:,3]*=k**(1/3)
    actual=np.array([vol(g[:,3]) for g in groups])/initial
    assert np.max(abs(t-actual))<1e-9
    res=run(name,a,n)
    result=dict(zip("run N initial side phi overlap pressure rmsL rmsM rmsF".split(),res))
    result.update(point=row.point,seed=seed,large=float(actual[0]),medium=float(actual[1]),fine=float(actual[2]),counts=n.tolist(),seconds=time.monotonic()-start)
    tmp=done.with_suffix(".tmp");tmp.write_text(json.dumps(result));tmp.replace(done)
    for ext in (".txt",".bin"): Path(name+ext).unlink()
    return result
