"""Whole chr5 candidate family in chromosome-aligned windows; no dense chromosome."""
from pathlib import Path
import argparse, ast, contextlib, io, json, multiprocessing as mp, os, sys, warnings
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
PROJECT=Path(os.environ.get('SCSTRIPE_BASE', HERE.parent.parent.parent)).resolve()
OUT=PROJECT/'data/processed/figure4/stage1'
from scStripe import stripe_detect as caller
from scStripe.stripe_post import parse_stripe,remove_redundant

PARAM=dict(penalty=.1,fold_threshold1=1.3,split_length=200,step_size=50,max_width=8,
           min_length=20,eigenvalue_ratio=1.1,p_thresh_wid=.001,p_thresh_len=.05,fc_thresh_wid=1.1)

def map_region(start,end):
    ids=np.arange(start,end)
    counts=BAND[np.minimum.outer(ids,ids),np.abs(ids[:,None]-ids)]
    return np.nan_to_num(counts*(WEIGHTS[ids,None]*WEIGHTS[None,ids]))

def oe(matrix):
    n=len(matrix);indices=np.arange(n)
    means=np.array([np.mean(matrix.diagonal(d).copy()) for d in range(1-n,n)])
    means[means==0]=1e-10
    return matrix/means[n-1+indices[None,:]-indices[:,None]]

def window(start):
    n=len(WEIGHTS);end=min(n,start+200);obs=map_region(start,end)
    with warnings.catch_warnings(),contextlib.redirect_stdout(io.StringIO()):
        warnings.simplefilter('ignore')
        bkps=caller.get_stripe_algo_from_matrix(obs,0,caller.compare_eigenvalues,1.1).predict(pen=.1)[:-1]
        if len(bkps)<3:return [],[],[]
        small=oe(obs)
        if start>=50 and start+250<=n:large=oe(map_region(start-50,start+250))
        else:
            # Edge padding fixed once per run; the EBF1 windows all have real flanks.
            rng=np.random.RandomState(20261117+start)
            large=np.exp(rng.normal(np.log(600)*(-.7)+1,np.log(600)*.17+.15,(len(obs)+100,)*2))
            large=caller.make_symmetric(large);large[50:50+len(obs),50:50+len(obs)]=small
        background=np.nanmean(small)
        def segment_fc(sub,r0,r1,c0,c1):
            rect=sub[r0:r1,c0:c1]
            return np.nanmean(rect)/background if rect.size and background else 0
        caller.get_candidate_stripe_foldchange=segment_fc
        cands=caller.intervals_limit(caller.calculate_fold_changes(small,1.3,8,20,bkps,10),8,20)
        trace=[]
        rows=[]
        for a,b,d in cands:
            width,distal=caller.adjust_stripe_position(large,50,20,[a,b],d,8,.5)
            z=caller.stripe_t_test_len_slant_within_out(large,width,distal,50,20)
            if z[3] is None: continue
            rows.append([[int(v+start) for v in z[0]],[int(distal+start),int(z[1])],z[2],*z[3:8],start//50+1])
            if (width[0]+start)*5000<=159105000 and (width[1]+start)*5000>=159095000 and z[2]=='right':
                trace.append(dict(window_start=start*5000,initial_anchor_left=(a+start)*5000,
                                  initial_anchor_right=(b+start)*5000,distal=(distal+start)*5000,
                                  contains_reference_breakpoint=158680000//5000-start in bkps))
        return rows,[b+start for b in bkps],trace

def prep_case(case,output=OUT):
    global BAND,WEIGHTS
    label=case.split('_')[1]
    BAND=np.load(output/f'chr5_band_{label}.npy',mmap_mode='r')
    WEIGHTS=np.load(output/f'{case}_weights.npy')

def run(case,jobs,output=OUT):
    prep_case(case,output)
    dest=output/case;dest.mkdir(exist_ok=True)
    # Validate the accelerated O/E implementation against the installed source.
    block=map_region(31700,31740)
    assert np.array_equal(oe(block),caller.calculate_observed_expected_matrix(block))
    allrows=[];allbkps=[];trace=[]
    with mp.get_context('fork').Pool(jobs) as pool:
        for i,(rows,bkps,info) in enumerate(pool.imap(window,range(0,len(WEIGHTS),50),chunksize=3),1):
            allrows.extend(rows);allbkps.extend(bkps);trace.extend(info)
            if i%200==0:print(case,'windows',i,flush=True)
    corrected=caller.correct_pvalues(allrows,.001,.05);caller.apply_filters(corrected,1.1)
    candidates=caller.write_outputs(dest,allbkps,corrected,**PARAM)
    passing=parse_stripe(candidates,'5',5000).reset_index(drop=True)
    final=remove_redundant(passing,200,50,n_jobs=1);final.to_csv(dest/'final_chr5.tsv',sep='\t',index=False)
    kept=set(tuple(row) for row in final[['pos1','pos2','pos3','split_mat_id']].to_numpy())
    focal=[]
    for width,dist,direction,*other in corrected:
        left,right=np.array(width)*5000;endpoint=dist[0]*5000
        if direction!='right' or left>159105000 or right<159095000:continue
        p1,p2,p3,fc1,fc2,window_id,qt,pass_fc=other
        focal.append(dict(window_start=(window_id-1)*250000,anchor_left=int(left),anchor_right=int(right),
                          distal=int(endpoint),length=int(right-endpoint),width=int(right-left),
                          q_left=qt[1],q_right=qt[2],q_end=qt[3],fc_left=fc1,fc_right=fc2,
                          pass_tests=bool(qt[0]),pass_fc=bool(pass_fc),
                          final=(left+1,right,endpoint+1,window_id) in kept))
    df=pd.DataFrame(focal)
    df.to_csv(dest/'EBF1_candidates.tsv',sep='\t',index=False)
    pd.DataFrame(trace).to_csv(dest/'EBF1_trace.tsv',sep='\t',index=False)
    if case=='chr5_raw':
        prev=pd.read_csv(next((HERE.parent/'analysis/local_detection').glob('results_*.csv')))
        old=[]
        for r in prev.itertuples():
            w=np.array(ast.literal_eval(r.stripe_width))*5000
            if w[0]<=159105000 and w[1]>=159095000 and r.direction=='right':
                old.append([*w,ast.literal_eval(r.stripe_len_anchor_and_length)[0]*5000,r.p_len,r.fc_wid_up])
        now=[[r['anchor_left'],r['anchor_right'],r['distal'],r['fc_left']] for r in focal]
        assert np.allclose(sorted([a[:3]+a[4:] for a in old]),sorted(now),rtol=1e-9)
    print(case,'final',df[df.final][['anchor_left','anchor_right','distal','length']].to_dict('records'),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--jobs',type=int,default=10);ap.add_argument('cases',nargs='*')
    args=ap.parse_args()
    for case in args.cases or ['chr5_raw','genome_binary','genome_raw','chr5_binary']:run(case,args.jobs)
