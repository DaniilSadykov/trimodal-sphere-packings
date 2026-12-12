from pathlib import Path
import subprocess,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
from scipy.spatial import cKDTree

root=Path(__file__).resolve().parent
def run(name,a,n,target):

    inp=root/(name+".in"); out=root/(name+".out")
    with inp.open("wb") as f:
        n.astype("int32").tofile(f); a.tofile(f)
    subprocess.run([str(root/"compress"),str(inp),str(root/(name+".csv")),str(out),"20000",str(target)],check=True)
    with out.open("rb") as f:
        L=np.fromfile(f,count=1)[0]; b=np.fromfile(f).reshape(-1,4)
    assert np.array_equal(a[:,3],b[:,3])
    d=b[:,:3]-a[:,:3]; d-=np.rint(d)
    motion=np.sqrt(np.sum(d*d,axis=1))*L/(2*a[:,3])
    groups=np.split(b,np.cumsum(n)[:-1]); worst=0.; virial=0.
    for i,g in enumerate(groups):
        for j,h in enumerate(groups[:i+1]):
            p=cKDTree(g[:,:3],boxsize=1).sparse_distance_matrix(cKDTree(h[:,:3],boxsize=1),(g[:,3].max()+h[:,3].max())/L,output_type="ndarray")
            if i==j:p=p[p["i"]<p["j"]]
            if not len(p):continue
            ri=g[p["i"],3];rj=h[p["j"],3];dist=p["v"]*L
            overlap=np.maximum(0.,ri+rj-dist)
            worst=max(worst,np.max(overlap/(ri+rj)))
            virial+=np.sum(ri*rj/(ri+rj)*overlap*dist)/(3*L**3)
    assert worst<1e-4 and virial<1e-8
    phi0=np.pi*4/3*np.sum(a[:,3]**3)
    np.savez_compressed(root/(name+".npz"),xyzr=np.column_stack((b[:,:3]*L,b[:,3])),counts=n,side=L)
    inp.unlink();out.unlink()
    rms=[np.sqrt(np.mean(t**2)) for t in np.split(motion,np.cumsum(n)[:-1])]
    return [name,len(b),phi0,L,phi0/L**3,worst,virial,*rms]
