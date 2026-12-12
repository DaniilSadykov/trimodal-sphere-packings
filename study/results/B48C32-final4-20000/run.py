from pathlib import Path
import os,csv,json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from solver import run
d=Path(__file__).resolve().parent
src=d.parent/"final3-8501/slow"
def work(pair):
 seed,cpu=pair
 os.sched_setaffinity(0,{cpu})
 name=f"B48C32-S{seed}"
 with np.load(src/(name+".npz")) as z:
  a=z["xyzr"]/float(z["side"]);n=z["counts"]
 phi=json.loads((src/(name+".json")).read_text())["slow_phi"]
 assert abs(np.sum(a[:,3]**3)*4*np.pi/3-phi)<1e-9
 with (src/(name+".csv")).open() as f:
  target=min(float(row["target"]) for row in csv.DictReader(f) if row["accepted"]=="0" and float(row["target"])>phi)
 res=run(name,a,n,target)
 assert res[4]>=phi-1e-9
 row=dict(seed=seed,start_phi=phi,first_target=target,final_phi=res[4],gain_pp=(res[4]-phi)*100,overlap=res[5],pressure=res[6])
 (d/(name+".json")).write_text(json.dumps(row))
 return row
if __name__=="__main__":
 with ProcessPoolExecutor(4) as pool:
  rows=list(pool.map(work,zip([8510,8508,8509,8502],[0,2,4,6])))
 with (d/"comparison.csv").open("w") as f:
  writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
