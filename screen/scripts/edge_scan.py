import csv, sys, numpy as np
from numpy.lib.stride_tricks import sliding_window_view as swv
seeds=[42]+list(range(0,1001))+[1234,12345,123456,2020,2021,2022,2023,2024,2025,31337,1337,5489,9999,10000,314159,271828,777,888,666,4242,1111,2222,3333,54321,98765,123,321,7777]
W=5; L=20000; TOL=6e-6
rows=list(csv.reader(open('/tmp/peerj20909/vl_all_cols.csv'))); hdr=rows[0]
cols={}
for c,name in enumerate(hdr):
    v=[]
    for r in rows[1:]:
        t=r[c]
        if t=='': v.append(np.nan); continue
        try: v.append(float(t))
        except: v.append(float(t.split()[0]))   # the 5-number cell in VMmax J (row 449)
    v=np.array(v); idx=np.where(~np.isnan(v))[0]
    if len(idx)<W: continue
    cols[name+'|tail']=v[idx][-W:]; cols[name+'|head']=v[idx][:W]
print(len(cols),'edge sequences',flush=True)
def lp(x,y):
    xm=x.mean(1,keepdims=True); ym=y.mean()
    sxx=((x-xm)**2).sum(1); sxy=((x-xm)*(y-ym)).sum(1)
    b=sxy/np.where(sxx>0,sxx,1); a=ym-b*xm[:,0]
    r=np.abs(y[None,:]-(a[:,None]+b[:,None]*x)).max(1)
    return a,b,r,sxx
for s in seeds:
    u=np.random.RandomState(s).random_sample(L); X=swv(u,W)
    for name,y in cols.items():
        a,b,r,sxx=lp(X,y)
        hit=np.where((r<TOL)&(sxx>0.08)&(np.abs(b)>1e-3))[0]
        for p in hit: print(f'seed {s} {name} pos {p}-{p+W-1} a={a[p]:.5f} b={b[p]:.5f} res={r[p]:.1e}',flush=True)
print('done')
