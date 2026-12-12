from pathlib import Path
import sys,os,json,threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent
base=root.parent/"map9-seeds481"
sys.path[:0]=[str(root/"large"),str(root/"slow")]
from generate import job
from slow_solver import run
plan=pd.read_csv(root/"plan.csv")
def trial(pair):
 row,seed=pair
 size=row.n_coarse
 name=f"{row.point}-S{seed}"
 job(row,seed)
 directory=root/"large"
 initial=json.loads((directory/(name+".json")).read_text())
 label=name
 record=root/"slow"/(label+".json")
 if record.exists():return json.loads(record.read_text())
 with np.load(directory/(name+".npz")) as g:
  n=g["counts"]
  a=g["xyzr"]/float(g["side"])
 assert n[0]==size and abs(4*np.pi/3*np.sum(a[:,3]**3)-initial["phi"])<1e-8
 res=run(label,a,n)
 assert res[4]>=initial["phi"]-1e-9
 result=dict(point=row.point,coarse=size,seed=seed,N=int(sum(n)),base_phi=initial["phi"],slow_phi=res[4],gain_pp=100*(res[4]-initial["phi"]),overlap=res[5],pressure=res[6])
 tmp=record.with_suffix(".tmp");tmp.write_text(json.dumps(result));tmp.replace(record)
 return result
with ThreadPoolExecutor(16) as pool:
 rows=list(pool.map(trial,[(row,seed) for seed in range(8501,8511) for row in plan.itertuples()]))
pd.DataFrame(rows).to_csv(root/"comparison.csv",index=False)
