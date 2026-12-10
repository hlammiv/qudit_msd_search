import time, numpy as np
import ad_engine215 as E
ref=[4, 11, 38, 41, 43, 51, 52, 54, 57, 59, 67, 74, 77, 88, 110, 140, 146, 147, 153, 180, 183, 190, 191, 198, 200, 206, 222, 228]
Sb=np.zeros(243,bool); Sb[np.array(ref)-1]=True
t=time.time(); r=E.evaluate(Sb); print(r['A5_span_le4'],r['violations'],r['K'],r['dim_hist'],time.time()-t)
dA,V=r['dA'],r['V']; print('valid swaps',(V==0).sum(),'min dA',dA[V==0].min(), 'hist', np.unique(dA[V==0],return_counts=True))
rng=np.random.default_rng(0)
ok=np.argwhere(V==0)
for t_ in range(4):
    i,j=ok[rng.integers(len(ok))] if t_<3 else np.unravel_index(np.where(V==0,dA,10**9).argmin(),dA.shape)
    S2=Sb.copy(); S2[r['Sidx'][i]]=False; S2[r['Uidx'][j]]=True
    t=time.time(); r2=E.evaluate(S2,with_delta=False); print('pred',r['A5_span_le4']+dA[i,j],'got',r2['A5_span_le4'],r2['violations'],E.full_rank(np.nonzero(S2)[0]),time.time()-t)
