import csv, sys, numpy as np
sys.path.insert(0,'/home/dan/Dropbox/AAA_METASCIENCE_OBSERVATORY/AA_forensic_metascience/metascience-observatory-rng-detector')
from rngdetect.generators import SPEC_BY_NAME, generate
D='/home/dan/Dropbox/AAA_METASCIENCE_OBSERVATORY/forensic_metascience_papers/rng_europepmc_screen/10.7717--peerj.20909/PeerJ-2026-PMC12989152-10.7717--peerj.20909-leg-extension-emg/'
N='PeerJ-2026-PMC12989152-10.7717--peerj.20909-leg-extension-emg'
FILES={'VLmax':f'{N}.csv','VMmax':f'{N}-VMmax.csv','RFmax':f'{N}-RFmax.csv','HHBmax':f'{N}-HHBmax.csv'}
def load(sh,col):
    rows=list(csv.DictReader(open(D+FILES[sh])))
    return [(int(r['xlsx_row']),float(r[col])) for r in rows if r[col]]
def verify(sh,col,spec,off,tol=1.5e-5,seed=42):
    pts=load(sh,col); y=np.array([v for _,v in pts]); n=len(y)
    w=generate(SPEC_BY_NAME[spec],seed,off+n+5)[off:off+n]
    t=np.arange(n,dtype=float)
    best=None
    for deg in (1,2,3):
        A=np.c_[np.vander(t,deg+1,increasing=True),w]
        keep=np.ones(n,bool)
        for it in range(30):
            c,*_=np.linalg.lstsq(A[keep],y[keep],rcond=None)
            res=y-A@c
            new=np.abs(res)<tol
            if new.sum()<deg+3: break
            if (new==keep).all(): break
            keep=new
        c,*_=np.linalg.lstsq(A[keep],y[keep],rcond=None); res=y-A@c
        inl=int((np.abs(res)<tol).sum())
        cand=(inl,-deg,c,res)
        if best is None or cand[:2]>best[:2]: best=cand
    inl,nd,c,res=best
    return pts,inl,-nd,c,res
if __name__=='__main__':
    for sh,col,off in [('VLmax','50pct_SUBJ5_AH',0),('RFmax','50pct_SUBJ5_AH',32),('VMmax','50pct_SUBJ5_AH',64),
                       ('VLmax','50pct_SUBJ11_AK',0),('RFmax','50pct_SUBJ11_AK',25),('VMmax','50pct_SUBJ11_AK',50),
                       ('RFmax','50pct_SUBJ11_AE',0),('VMmax','50pct_SUBJ11_AE',0)]:
        pts,inl,deg,c,res=verify(sh,col,'numpy_legacy:normal:even',off)
        bad=[(pts[i][0],round(float(res[i]),4)) for i in range(len(pts)) if abs(res[i])>=1.5e-5]
        print(sh,col,'off',off,'n',len(pts),'inliers',inl,'deg',deg,'coef',np.round(c,6),'outliers',bad)
