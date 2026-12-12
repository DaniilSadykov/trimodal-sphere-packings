from pathlib import Path
import csv,sys,math,collections
import numpy as np
from concurrent.futures import ThreadPoolExecutor
r=Path(sys.argv[1]).resolve()
sup=Path(sys.argv[2]).resolve()
sup.mkdir(exist_ok=True)
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
jobs=[]
def add(stage,p,point,seed,target,phi):
 assert p.is_file(),p
 jobs.append((stage,p,point,int(seed),tuple(float(v) for v in target),float(phi)))
night={x['run'] for x in read(r/'night56/progress.csv')}
for stage in ['refined261','local145','map9-seeds481']:
 for x in read(r/stage/'progress.csv'):
  f=x['run']+'.npz'
  parents=[r/stage]+([r/'global325',r/'night56'] if stage=='refined261' else [])
  p=next(y/f for y in parents if (y/f).exists())
  add(stage,p,x['point'],x['seed'],[100*float(x[k]) for k in ['large','medium','fine']],x['phi'])
plans={x['point']:x for x in read(r/'local145/plan.csv')}
for x in read(r/'local145/historical.csv'):
 a=plans[x['point']]
 add('local145',r/x['source']/(x['original_run']+'.npz'),x['point'],x['seed'],[a[k+'_pct'] for k in ['large','medium','fine']],x['phi'])
plans={x['point']:x for x in read(r/'final3-8501/plan.csv')}
for x in read(r/'final3-8501/comparison.csv'):
 a=plans[x['point']]
 add('final3-8501',r/'final3-8501/large'/(x['point']+'-S'+x['seed']+'.npz'),x['point'],x['seed'],[a[k+'_pct'] for k in ['large','medium','fine']], x['base_phi'])
def one(job):
 stage,p,point,seed,t,expected=job
 with np.load(p) as g:
  radii=g['xyzr'][:,3].copy();counts=g['counts'];side=float(g['side'])
 parts=np.split(radii,np.cumsum(counts)[:-1])
 vols=np.array([4*np.pi/3*np.sum(x**3) for x in parts]); phi0=sum(vols)
 assert abs(phi0/side**3-expected)<1e-8 and np.allclose(vols/phi0*100,t,atol=2e-6),(p,t,vols/phi0*100,expected)
 mean=np.array([v.mean()*2 for v in parts]); nom=np.array([3500.,600.,100.])
 ratios=mean*3500/mean[0]
 coarse=parts[0]*2
 pool=np.random.default_rng(seed).normal(3500.,175.,len(coarse))
 # Test if all saved coarse diameters are scaled copies of input diameters.
 # Use shape recovery only if exactly one common conversion matches all samples.
 matched=[]
 for anchor in pool:
  k=anchor/coarse[0]
  if max(abs(coarse[:,None]*k-pool).min(axis=1))<2e-5:matched.append(k)
 physical=mean*matched[0] if len(matched)==1 else [None]*3
 return dict(series=stage,point=point,seed=seed,archive=str(p.relative_to(r)).replace('\\','/'),in_night56=int(stage=='refined261' and p.stem in night),**dict(zip(['L_pct','M_pct','F_pct'],t)),nL=counts[0],nM=counts[1],nF=counts[2],N=sum(counts),phi0=phi0,phi1000=expected,**dict(zip(['mean_L_box','mean_M_box','mean_F_box'],mean)),**dict(zip(['mean_L_nm_anchor3500','mean_M_nm_anchor3500','mean_F_nm_anchor3500'],ratios)),**dict(zip(['mean_L_nm_input','mean_M_nm_input','mean_F_nm_input'],physical)))
if __name__=='__main__':
 with ThreadPoolExecutor(4) as e: rows=list(e.map(one,jobs))
 write(sup/'geometries.csv',rows)
 for stage in ['night56','refined261','local145','map9-seeds481','final3-8501','all']:
  rr=[x for x in rows if stage=='all' or x['series']==stage or (stage=='night56' and x['in_night56'])]
  print(stage,len(rr),{k:(min(z[k] for z in rr),max(z[k] for z in rr)) for k in ['phi0','N','nL','nM','nF','mean_M_nm_anchor3500','mean_F_nm_anchor3500']},'calibrated',sum(z['mean_L_nm_input'] is not None for z in rr),flush=True)
 for pt in plans:
  rr=[x for x in rows if x['series']=='final3-8501' and x['point']==pt]
  print(pt,{k:(min(z[k] for z in rr),max(z[k] for z in rr)) for k in ['nL','nM','nF','N','mean_M_nm_anchor3500','mean_F_nm_anchor3500']})

