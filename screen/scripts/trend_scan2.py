import csv, sys, numpy as np
from math import lgamma, log
sys.path.insert(0,'/home/dan/Dropbox/AAA_METASCIENCE_OBSERVATORY/AA_forensic_metascience/metascience-observatory-rng-detector')
from rngdetect.generators import SPEC_BY_NAME, generate
D='/home/dan/Dropbox/AAA_METASCIENCE_OBSERVATORY/forensic_metascience_papers/rng_europepmc_screen/10.7717--peerj.20909/PeerJ-2026-PMC12989152-10.7717--peerj.20909-leg-extension-emg/'
N='PeerJ-2026-PMC12989152-10.7717--peerj.20909-leg-extension-emg'
SEED=int(sys.argv[1]); L=int(sys.argv[2]); DEG=int(sys.argv[3]) if len(sys.argv)>3 else 3
import os
specs=os.environ.get('SPECS','numpy_legacy:normal:even,numpy_legacy:normal:odd,numpy_legacy:normal:even:w1,numpy_legacy:normal:odd:w1').split(',')
streams={s:generate(SPEC_BY_NAME[s],SEED,L) for s in specs}
from scipy import stats
def basis(n,deg):
    t=np.arange(n,dtype=float); t=(t-t.mean())/(t.std() or 1)
    return np.vander(t,deg+1,increasing=True)
for sh,fn in [('VLmax',f'{N}.csv'),('VMmax',f'{N}-VMmax.csv'),('RFmax',f'{N}-RFmax.csv'),('HHBmax',f'{N}-HHBmax.csv')]:
    rows=list(csv.DictReader(open(D+fn)))
    for c in [c for c in rows[0] if '_SUBJ' in c]:
        v=np.array([(float(r[c].split()[0]) if r[c] else np.nan) for r in rows]); idx=np.where(~np.isnan(v))[0]
        if len(idx)<12 or len(idx)>200: continue
        y=v[idx]
        for drop,tag in [(0,'all'),(1,'drop-last')]:
            yy=y[:len(y)-drop]; n=len(yy)
            Q,_=np.linalg.qr(basis(n,DEG)); r=yy-Q@(Q.T@yy); rn=np.linalg.norm(r)
            best=None
            for sname,w in streams.items():
                num=np.correlate(w,r,'valid')
                qs=np.stack([np.correlate(w,Q[:,k],'valid') for k in range(Q.shape[1])],1)
                w2=np.convolve(w*w,np.ones(n),'valid')
                rho=num/(np.sqrt(np.maximum(w2-(qs**2).sum(1),1e-12))*rn)
                p=int(np.argmax(np.abs(rho)))
                if best is None or abs(rho[p])>best[0]: best=(abs(rho[p]),sname,p)
            rr,sname,p=best
            dof=n-DEG-2
            tstat=rr*np.sqrt(dof/max(1e-12,1-rr*rr)); pv=2*stats.t.sf(tstat,dof)*(len(streams)*(L-n))
            if pv<1e-4: print(f'{sh} {c} n={n} ({tag}) rho={rr:.4f} {sname} offset {p} p~{pv:.1e}',flush=True)
print('done')
