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
plan=pd.read_csv("grid.csv").rename(columns={k:k+"_pct" for k in ["large","medium","fine"]})
assert len(plan)==261 and (plan[["large_pct","medium_pct","fine_pct"]]>0).all().all()
assert (plan.large_pct>=33-1e-7).all() and (plan.fine_pct<=33).all()
def key(m,f): return round(m,6),round(f,6)
legacy=pd.read_csv(root.parent/"global325"/"queue-plan.csv")
names={key(r.medium_pct,r.fine_pct):r.point for r in legacy.itertuples()}
plan["point"]=[names.get(key(r.medium_pct,r.fine_pct),f"R{i:03}") for i,r in enumerate(plan.itertuples())]
assert plan.point.is_unique
plan=plan.sample(frac=1,random_state=261)
rate=(plan.medium_pct*(3500/600)**3+plan.fine_pct*35**3)/plan.large_pct
plan["n_coarse"]=np.clip(np.floor(280000/(1+rate)),4,32).astype(int)
plan["N_est"]=np.ceil(plan.n_coarse*(1+rate)).astype(int)
plan.to_csv("queue-plan.csv",index=False)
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
    old=root.parent/"global325"/done
    if not old.is_file(): old=root.parent/"night56"/done
    if old.is_file():
        rec=json.loads(old.read_text())
        assert rec["point"]==row.point and rec["seed"]==seed and old.with_suffix(".npz").is_file()
        assert max(abs(rec[k]-w/100) for k,w in zip(("large","medium","fine"),(row.large_pct,row.medium_pct,row.fine_pct)))<1e-8
        return rec
    start=time.monotonic(); t=np.array([row.large_pct,row.medium_pct,row.fine_pct]);t=t/t.sum()
    vol=lambda r:4*np.pi/3*np.sum(r**3)
    with mutex: pos,r=scaffold(seed,row.n_coarse)
    # Use a dilute start when insertion of the dominant smaller class would exhaust its budget.
    for initial in (.48,.445,.410,.375,.340,.305,.270,.235):
        if initial*max(t[1:])>.31:continue
        np.savetxt(name+".txt",np.column_stack((pos,r*(initial*t[0]/vol(r))**(1/3))))
        trials=max(2500000,int(row.N_est*50))
        raw=subprocess.check_output(["./insert",name+".txt",name+".bin",str(seed),"1000000",str(trials),str(initial*t[1]),str(initial*t[2])],text=True)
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
jobs=[(row,s) for s in range(381,386) for row in plan.itertuples()]
jobs.sort(key=lambda x:not any((root.parent/d/f"{x[0].point}-S{x[1]}.json").is_file() for d in ("global325","night56")))
live={};results=[];errors=[]
with ThreadPoolExecutor(8) as pool,open("progress.csv","w") as file:
    import csv
    writer=None
    while jobs or live:
        while jobs and len(live)<8:
            row,s=jobs[0]
            if live and sum(v[0] for v in live.values())+row.N_est>7000000:break
            jobs.pop(0);live[pool.submit(job,row,s)]=(row.N_est,row.point,s)
        for f in wait(live,return_when=FIRST_COMPLETED).done:
            _,point,s=live.pop(f)
            try: rec=f.result()
            except Exception as exc:
                errors.append((point,s,repr(exc)));Path("errors.json").write_text(json.dumps(errors));continue
            if writer is None:writer=csv.DictWriter(file,fieldnames=rec);writer.writeheader()
            writer.writerow(rec);file.flush();results.append(rec)
assert not errors and len(results)==1305
df=pd.DataFrame(results)
assert df.groupby("point").seed.nunique().eq(5).all()
tab=plan.merge(df.groupby("point").phi.agg(["mean","std","min","max"]).reset_index(),on="point")
tab.sort_values("mean",ascending=False).to_csv("ranking.csv",index=False)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(8,7),layout="constrained")
x=tab.medium_pct+tab.fine_pct/2;y=tab.fine_pct*np.sqrt(3)/2
im=ax.tripcolor(x,y,100*tab["mean"],shading="gouraud")
ax.plot([67,50.5],[0,33*np.sqrt(3)/2],"r--",lw=1,label="3500 нм = 33%")
ax.plot([16.5,50.5],[33*np.sqrt(3)/2]*2,"b--",lw=1,label="100 нм = 33%")
ax.legend(loc="upper right")
ax.scatter(x,y,s=3,c="white");ax.plot([0,100,50,0],[0,0,86.60254,0],color="grey")
for xx,yy,label in [(0,-3,"3500 нм"),(100,-3,"600 нм"),(50,90,"100 нм")]:ax.text(xx,yy,label,ha="center")
ax.set_aspect("equal");ax.axis("off");fig.colorbar(im,label="Средняя плотность, %")
fig.savefig("ternary.png",dpi=200)
