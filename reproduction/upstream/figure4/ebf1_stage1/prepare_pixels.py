"""Create genome-wide raw and per-cell occupied pixel counts from the same pairs."""
import concurrent.futures as cf
import gzip, json, os, subprocess, tempfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
CODE = HERE.parent
PROJECT = Path(os.environ.get('SCSTRIPE_BASE', CODE.parent.parent)).resolve()
ROOT = PROJECT / 'data/raw/figure4'
OUTPUT = PROJECT / "data/processed/figure4/stage1"
MASK = (1<<20)-1


def main(output=OUTPUT, save_local=False, cells_file=None):
    output.mkdir(parents=True,exist_ok=True)
    scratch_base = Path(os.environ.get("SCSTRIPE_SCRATCH", PROJECT / "tmp"))
    scratch_base.mkdir(parents=True, exist_ok=True)
    scratch = Path(tempfile.mkdtemp(prefix="scstripe-ebf1-", dir=scratch_base))
    (output/"scratch_path.txt").write_text(str(scratch))
    cells = pd.read_csv(cells_file or PROJECT/"data/processed/figure4/retained_cells.csv")
    assert len(cells)==758
    chromosomes = {}
    with gzip.open(ROOT/"raw_pairs"/(cells.accession[0]+".pairs.gz"), "rt") as f:
        for line in f:
            if not line.startswith("#"): break
            if line.startswith("#chromsize:"):
                _, name, size = line.split()
                chromosomes[name] = int(size)
    assert len(chromosomes)==23
    sizes=output/"chrom.sizes"
    sizes.write_text("".join(f"{k}\t{v}\n" for k,v in chromosomes.items()))
    subprocess.run(["g++","-O3","-std=c++11",str(HERE/"count_cell.cpp"),"-lz","-o",str(scratch/"count_cell")],check=True)
    if save_local:
        (output/"local_contacts").mkdir(exist_ok=True)
    def convert(row):
        path=scratch/(row.accession+".packed")
        command=[str(scratch/"count_cell"),str(sizes),str(ROOT/"raw_pairs"/(row.accession+".pairs.gz")),str(path),str(row.total_contacts)]
        if save_local:
            command.append(str(output/"local_contacts"/(row.accession+".u32")))
        subprocess.run(command,check=True)
        return path
    paths=[]
    with cf.ThreadPoolExecutor(int(os.environ.get("SCSTRIPE_JOBS", "1"))) as pool:
        for i,path in enumerate(pool.map(convert,cells.itertuples()),1):
            paths.append(path)
            if i%100==0: print("read cells",i,flush=True)
    sources=[np.memmap(path,dtype="<u8",mode="r") for path in paths]
    nbin=sum((v+4999)//5000 for v in chromosomes.values())
    limits=np.arange(0,nbin+4096,4096).astype('uint64')<<40
    splits=np.array([np.searchsorted(src, limits) for src in sources])
    total_rows=total_occupied=distinct=0
    for k in range(len(limits)-1):
        packed=np.concatenate([src[i:j] for src,(i,j) in zip(sources,splits[:,k:k+2])])
        packed.sort()
        keys=packed>>20
        if not len(keys):continue
        ix=np.r_[0,np.flatnonzero(keys[1:]!=keys[:-1])+1]
        unique=keys[ix]
        raw=np.add.reduceat(packed&MASK,ix)
        occupied=np.diff(np.r_[ix,len(keys)])
        block=np.column_stack([unique>>20,unique&MASK,raw,occupied]).astype('uint32')
        np.save(scratch/f"block{k:03}.npy",block)
        total_rows+=int(raw.sum());total_occupied+=int(occupied.sum());distinct+=len(ix)
    assert total_rows==int(cells.total_contacts.sum())
    assert total_occupied==sum(len(src) for src in sources)
    (output/"pixel_summary.json").write_text(json.dumps(dict(n_cells=len(cells),raw=total_rows,occupied=total_occupied,nnz=distinct,nbins=nbin),indent=2))
    for path in paths: path.unlink()
    print("genome pixels ready",total_rows,total_occupied,distinct,flush=True)

if __name__=="__main__":main()
