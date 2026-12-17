"""Apply cooler 0.9.x genome-wide ICE equations to the two count columns.

Each shard is an upper-triangle pixel table. Only the marginal accumulation
is compiled. Compare chromosome-only weights against the actual prior Cooler.
"""
import concurrent.futures as cf
import ctypes as ct
import json,os,subprocess
from pathlib import Path
import cooler
from cooler.util import mad
import numpy as np
import pandas as pd
from prepare_pixels import OUTPUT,HERE,ROOT

def main(output=OUTPUT, scopes=('chr5','genome'), labels=((2,'raw'),(3,'binary'))):
    scratch=Path((output/'scratch_path.txt').read_text())
    p=sorted(scratch.glob('block*.npy'))
    blocks=[np.load(f,mmap_mode='r') for f in p]
    expected=json.loads((output/'pixel_summary.json').read_text())
    assert sum(map(len,blocks))==expected['nnz']
    so=scratch/'marginal.so'
    subprocess.run(['g++','-O3','-shared','-fPIC',str(HERE/'marginal.cpp'),'-o',str(so)],check=True)
    accumulate=ct.CDLL(str(so)).marginal
    accumulate.argtypes=[ct.c_void_p,ct.c_int64,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int]
    accumulate.restype=None
    sizes=pd.read_csv(output/'chrom.sizes',header=None,sep='\t')
    offsets=np.r_[0,np.cumsum((sizes[1].values+4999)//5000)]
    nb=int(offsets[-1]); chrom=list(sizes[0]).index('chr5');lo,hi=map(int,offsets[chrom:chrom+2])
    bands=np.zeros((2,hi-lo,300),dtype=np.int32); cis_total=0
    chrblocks=[]
    for b in blocks:
        if int(b[0,0])>=hi or int(b[-1,0])<lo:continue
        loc=np.array(b[(b[:,0]>=lo)&(b[:,1]<hi)])
        chrblocks.append(loc)
        cis_total+=int(loc[:,2].sum())
        delta=loc[:,1]-loc[:,0]; m=delta<300
        bands[:,loc[m,0]-lo,delta[m]]=loc[m,2:].T
    stats={}
    workers = int(os.environ.get("SCSTRIPE_JOBS", "1"))
    with cf.ThreadPoolExecutor(workers) as pool:
        for scope in scopes:
            data=chrblocks if scope=='chr5' else blocks
            l,h=(lo,hi) if scope=='chr5' else (0,nb)
            chromranges=[(lo,hi)] if scope=='chr5' else list(zip(offsets[:-1],offsets[1:]))
            def marginal(col,w):
                def thread(shards):
                    s=np.zeros(nb)
                    for b in shards:accumulate(b.ctypes.data,len(b),col,w.ctypes.data,s.ctypes.data,l,h)
                    return s
                return sum(pool.map(thread,[data[k::workers] for k in range(workers)]))
            nnz=marginal(-1,np.ones(nb))
            for col,label in labels:
                key=f'{scope}_{label}';w=np.ones(nb)
                marg=marginal(col,w)
                for a,b in chromranges:
                    sub=marg[a:b];sub/=np.median(sub[sub>0])
                logm=np.log(marg[marg>0]);cut=np.exp(np.median(logm)-5*mad(logm))
                w[(nnz<10)|(marg<cut)]=0
                for it in range(1,201):
                    m=marginal(col,w);v=m[m!=0];scale=v.mean();var=v.var()
                    m/=scale;m[m==0]=1;w/=m
                    if var<1e-5:break
                w[w==0]=np.nan; w/=np.sqrt(scale)
                stats[key]=dict(iterations=it,variance=float(var),scale=float(scale),converged=bool(var<1e-5))
                assert var<1e-5,key
                np.save(output/f'{key}_weights.npy',w[lo:hi])
                if scope=='genome':
                    np.save(output/f'{key}_all_weights.npy',w)
                print(key,stats[key],flush=True)
    for i,label in enumerate(['raw','binary']):np.save(output/f'chr5_band_{label}.npy',bands[i])
    (output/'ice_summary.json').write_text(json.dumps(stats,indent=2))

if __name__=='__main__':main()
