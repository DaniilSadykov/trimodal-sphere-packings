"""Recalculate the manuscript tables. Only the Python standard library is needed."""
from pathlib import Path
import math
import csv
from collections import defaultdict
from statistics import mean, stdev
root=Path(__file__).resolve().parent
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def write(name,rows):
 with (root/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def summary(a,random_sample):
 n=len(a);m=mean(a);s=stdev(a)
 h={5:2.7764451051978,10:2.26215716274}[n]*s/math.sqrt(n) if random_sample else None
 return dict(n=n,mean=m,sample_sd=s,min=min(a),max=max(a),ci95_lo=m-h if h is not None else '',ci95_hi=m+h if h is not None else '')
def main():
 geom=read(root/'geometries.csv')
 groups=defaultdict(list)
 for row in geom:groups[(row['series'],row['point'])].append(row)
 nodes=[]
 for (series,pt),g in sorted(groups.items()):
  assert len({z['seed'] for z in g})==len(g)
  item=dict(series=series,point=pt,L_pct=round(float(g[0]['L_pct']),8),M_pct=round(float(g[0]['M_pct']),8),F_pct=round(float(g[0]['F_pct']),8))
  item.update(summary([100*float(z['phi1000']) for z in g],True))
  for col in ['phi0','nL','nM','nF','N','mean_L_nm_input','mean_M_nm_input','mean_F_nm_input']:
   v=[float(z[col]) for z in g];item[col+'_min']=min(v);item[col+'_max']=max(v)
  nodes.append(item)
 write('nodes_1000.csv',nodes)
 base=read(root/'results/final3-8501/comparison.csv')
 detailed=[];tables=[];paired=[]
 bypoint={pt:{int(z['seed']):z for z in base if z['point']==pt} for pt in ('B48C32','B50C33','Map06')}
 for pt,g in bypoint.items():
  assert set(g)==set(range(8501,8511))
  v=[100*float(z['slow_phi']) for z in g.values()]
  tables.append(dict(point=pt,cap=5000,**summary(v,True)))
  folder=root/'results'/(pt+'-final4-20000')/'comparison.csv'
  high={int(z['seed']):z for z in read(folder)} if folder.exists() else {}
  if high:
   last=min(float(g[s]['slow_phi']) for s in high);rest=max(float(z['slow_phi']) for s,z in g.items() if s not in high)
   assert len(high)==4 and last+1e-10>=rest
   tables.append(dict(point=pt,cap=20000,**summary([100*float(z['final_phi']) for z in high.values()],False)))
  for s,z in sorted(g.items()):
   if s in high:assert abs(float(z['slow_phi'])-float(high[s]['start_phi']))<1e-10
   detailed.append(dict(point=pt,seed=s,N=z['N'],phi1000_pct=100*float(z['base_phi']),phi5000_pct=100*float(z['slow_phi']),phi20000_pct=100*float(high[s]['final_phi']) if s in high else ''))
 for pt in ('Map06','B50C33'):
  d=[100*(float(bypoint['B48C32'][s]['slow_phi'])-float(bypoint[pt][s]['slow_phi'])) for s in sorted(bypoint[pt])]
  paired.append(dict(point_a='B48C32',point_b=pt,cap=5000,**summary(d,True)))
 write('final_by_seed.csv',detailed);write('final_statistics.csv',tables);write('paired_5000.csv',paired)
if __name__=='__main__': main()

