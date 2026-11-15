import csv, sys, numpy as np
from numpy.lib.stride_tricks import sliding_window_view as swv
src=sys.argv[1]; seed=int(sys.argv[2]); W=int(sys.argv[4]) if len(sys.argv)>4 else 5; TOL=float(sys.argv[3]) if len(sys.argv)>3 else 2.5e-5
rows=list(csv.reader(open(src))); hdr=rows[0]
import os; L=int(os.environ.get("SCAN_L","4000"))
u=np.random.RandomState(seed).random_sample(L)
res=[]
for c,name in enumerate(hdr):
    v=np.array([float(r[c]) if r[c]!='' else np.nan for r in rows[1:]])
    n=len(v)
    if np.sum(~np.isnan(v))<W: continue
    V=swv(v,W)                      # (n-W+1, W)
    ok=~np.isnan(V).any(1)
    for d in range(-(L-n-1),n-W+1):   # p = i - d (row index i -> position)
        # window start row i needs positions i-d .. i-d+W-1 within [0,L)
        i0=max(0,d); i1=min(n-W, L-W+d)
        if i1<i0: continue
        idx=np.arange(i0,i1+1)
        m=ok[idx]
        if not m.any(): continue
        idx=idx[m]
        X=swv(u,W)[idx-d]           # (k,W)
        Y=V[idx]
        xm=X.mean(1,keepdims=True); ym=Y.mean(1,keepdims=True)
        sxx=((X-xm)**2).sum(1); sxy=((X-xm)*(Y-ym)).sum(1)
        good=sxx>0.15
        b=np.where(good,sxy/np.where(sxx>0,sxx,1),0)
        a=ym[:,0]-b*xm[:,0]
        r=np.abs(Y-(a[:,None]+b[:,None]*X)).max(1)
        hit=good&(r<TOL)&(np.abs(b)>1e-3)
        for j in np.where(hit)[0]:
            res.append((name,int(idx[j]),int(idx[j]-d),float(a[j]),float(b[j]),float(r[j])))
# merge consecutive windows with same d
import collections
by=collections.defaultdict(list)
for name,i,p,a,b,r in res: by[(name,i-p)].append((i,p,a,b,r))
for (name,d),lst in sorted(by.items()):
    lst.sort(); 
    # group contiguous rows
    grp=[[lst[0]]]
    for t in lst[1:]:
        if t[0]-grp[-1][-1][0]<=1: grp[-1].append(t)
        else: grp.append([t])
    for g in grp:
        i0=g[0][0]; i1=g[-1][0]+W-1
        print(f"{name} rows(0-based idx) {i0}-{i1} (xlsx {i0+3}-{i1+3}) -> positions {g[0][1]}-{g[-1][1]+W-1}  a={np.median([x[2] for x in g]):.5f} b={np.median([x[3] for x in g]):.5f} maxres={max(x[4] for x in g):.1e}")
