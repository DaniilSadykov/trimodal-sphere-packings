from pathlib import Path
import csv, json, os, subprocess, time, fcntl
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
import pandas as pd
from rcpgenerator import Packing
from solver import run
root=Path(__file__).resolve().parent
os.chdir(root)
lock=open("batch.lock","w")
fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
targets=[(100-m-f,m,f) for m in np.linspace(18.9,23.1,18) for f in np.linspace(6.3,7.7,12)]
rng=np.random.default_rng(7217)
rng.shuffle(targets)
targets=[(72.,21.,7.)]+targets
plan=pd.DataFrame(targets,columns=["large_pct","medium_pct","fine_pct"])
plan.index.name="id"
assert len(plan.drop_duplicates())==217 and np.allclose(plan.sum(axis=1),100)
plan.to_csv("compositions.csv")
seeds=[181,182,183,184,185]
bases={}
for seed in seeds:
    d=np.random.default_rng(seed).normal(3500,175,32)
    p=Packing(N=32,Ndim=3,phi=.06,box=[1]*3,walls=[0]*3,seed=seed,dist={"type":"custom","custom":d.tolist()})
    p.pack()
    bases[seed]=(np.asarray(p.positions)%1,np.asarray(p.diameters).ravel()/2)
def job(i,seed):
    name=f"P{i:03}-S{seed}"
    done=Path(name+".json")
    if done.exists():return json.loads(done.read_text())
    start=time.monotonic()
    t=np.array(targets[i])/100
    pos,r=bases[seed]
    vol=lambda r:4*np.pi/3*np.sum(r**3)
    initial=.48
    np.savetxt(name+".txt",np.column_stack((pos,r*(initial*t[0]/vol(r))**(1/3))))
    count=subprocess.check_output(["./insert",name+".txt",name+".bin",str(seed),"500000","2500000",str(initial*t[1]),str(initial*t[2])],text=True)
    n=np.fromstring(count,sep=" ",dtype=int)
    a=np.fromfile(name+".bin").reshape(-1,4)
    groups=np.split(a,np.cumsum(n)[:-1])
    for g,w in zip(groups,t):
        ratio=initial*w/vol(g[:,3])
        assert ratio<=1+1e-9
        g[:,3]*=ratio**(1/3)
    result=run(name,a,n)
    row=dict(zip("run N phi_initial side phi_final max_overlap P_over_E rms_large rms_medium rms_fine".split(),result))
    row.update(id=i,seed=seed,seconds=round(time.monotonic()-start,2))
    tmp=done.with_suffix(".tmp");tmp.write_text(json.dumps(row));tmp.replace(done)
    for suffix in (".txt",".bin"):Path(name+suffix).unlink()
    return row
with ThreadPoolExecutor(8) as pool:
    futures=[pool.submit(job,i,seed) for i in range(len(targets)) for seed in seeds]
    with open("progress.csv","w",newline="") as out:
        writer=None
        for future in as_completed(futures):
            row=future.result()
            if writer is None:
                writer=csv.DictWriter(out,fieldnames=row.keys());writer.writeheader()
            writer.writerow(row);out.flush()
d=pd.read_csv("progress.csv")
assert len(d)==1085 and len(d.drop_duplicates(["id","seed"]))==1085
d["paired_gain"]=d.phi_final-d.seed.map(d[d.id==0].set_index("seed").phi_final)
summary=d.groupby("id").agg(mean_phi=("phi_final","mean"),std_phi=("phi_final","std"),min_phi=("phi_final","min"),max_phi=("phi_final","max"),mean_gain=("paired_gain","mean"),wins=("paired_gain",lambda x:(x>0).sum()))
plan.join(summary).sort_values("mean_phi",ascending=False).to_csv("ranking.csv")
