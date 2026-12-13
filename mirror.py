"""reg.q in NumPy, line for line: the figures quoted in the paper. Needs no q."""
import numpy as np, json
def u(s,n):
    o=[]
    for _ in range(n): s=16807*s%2147483647; o.append(s)
    return np.array(o)/2147483647
def z(s,n): v=u(s,2*n); return np.sqrt(-2*np.log(v[:n]))*np.cos(2*np.pi*v[n:])
def sim(n): a,d,e=z(42,3*n).reshape(3,n); b=a+.2*d; return np.array([a,b]),a+b+3*e
def mom(C,y): return len(y),C@C.T,C@y,y@y
def tik(m,l): return ls(m) if l==0 else np.linalg.inv(m[1]+l*np.eye(len(m[2])))@m[2]
def rss(m,b): return m[3]+b@m[1]@b-2*b@m[2]
def step(m,r,l):
    P=np.linalg.inv(m[1]+l*np.eye(len(m[2]))); b=P@m[2]; t=np.sqrt(b@b)
    return l+(b@b)/(b@P@b)*(t-r)/r
def ls(m):
    try: Gi=np.linalg.inv(m[1])
    except np.linalg.LinAlgError: raise ValueError('singular')
    if not np.isfinite(Gi).all() or abs(m[1]@Gi-np.eye(len(Gi))).max()>=1e-8: raise ValueError('singular')
    return Gi@m[2]
def newton(m,r):
    l=0.
    for _ in range(100):
        n=step(m,r,l)
        if abs(n-l)<=1e-14*max(1,n): return n
        l=n
    return l
def iv(m,r):
    if r<0: raise ValueError('negative budget')
    b=ls(m)
    if r>=np.sqrt(b@b): return b,0.
    if r==0: return 0*b,np.inf
    l=newton(m,r); return tik(m,l),l
def mor(m,d2):
    if d2<0: raise ValueError('negative noise')
    b=ls(m); f=rss(m,b)
    if d2<f*(1-1e-12): raise ValueError('infeasible: delta^2 below the least-squares floor')
    if d2<=f*(1+1e-12): return b,0.
    if d2>=m[3]: return 0*b,np.inf
    g=lambda k: d2>rss(m,tik(m,np.exp(k)))
    c=np.log(np.trace(m[1])/len(b)); hi=lo=c
    while hi<700 and g(hi): hi+=2
    while lo>-700 and not g(lo): lo-=2
    for _ in range(100):
        k=(lo+hi)/2
        if d2>rss(m,tik(m,np.exp(k))): lo=k
        else: hi=k
    l=np.exp((lo+hi)/2); return tik(m,l),l
def gcv(m,l):
    P=np.linalg.inv(m[1]+l*np.eye(len(m[2])))
    return m[0]*rss(m,P@m[2])/(m[0]-np.trace(m[1]@P))**2
def pick(m,L): return L[int(np.argmin([gcv(m,l) for l in L]))]
def soft(x,t): return np.sign(x)*max(abs(x)-t,0.)
def enet(m,l1,l2):
    """|Ab-y|^2 + l1|b|_1 + l2|b|^2 by coordinate descent on the moments, as .reg.enet"""
    if l1<0 or l2<0: raise ValueError('negative penalty')
    G,c=m[1],m[2]; p=len(c); b=np.zeros(p)
    for _ in range(10000):
        o=b.copy()
        for j in range(p): r=c[j]-(G[j]@b-G[j,j]*b[j]); b[j]=soft(r,l1/2)/(G[j,j]+l2)
        if abs(b-o).max()<=1e-13*max(1,abs(b).max()): break
    return b
def impact(n):
    """fills: standardised spread, vol, root participation; slippage; as .reg.impact"""
    w=z(7,4*n).reshape(4,n); v=w[0]; sp=.95*v+.3122499*w[1]; q=w[2]
    return np.array([sp,v,q]), .5*sp+1.*v+1.5*q+2*w[3]
def alpha(n):
    """seven book indicators, five of them OFI at five levels; next return; as .reg.alpha"""
    w=z(11,9*n).reshape(9,n); f=w[0]; X=np.array([f+.4*w[k] for k in range(1,6)]+[w[6],w[7]])
    return X, .6*X[0]+.3*X[1]+.4*X[5]+3*w[8]
if __name__=="__main__":
    nm=np.linalg.norm
    C,y=sim(200); m=mom(C,y)
    print('G',m[1],'c',m[2],'s',m[3],'cond',np.linalg.cond(m[1]),'cor',np.corrcoef(C)[0,1])
    for l in (0,1,5,10,20,100,1000): b=tik(m,l); print('tik',l,b,nm(b),rss(m,b))
    l=0.;tr=[l]
    for _ in range(6): l=step(m,1.4,l); tr.append(l)
    print('newton',[f'{v:.10g}' for v in tr],[f'{nm(tik(m,v)):.10g}' for v in tr])
    b,l=iv(m,1.4); print('iv',b,l,rss(m,b),'round trip',abs(tik(m,l)-b).max(),'direct lagr',m[1]@b-m[2]+l*b)
    print('slack',iv(m,10.))
    for d2 in (1800.,1782.): b,l=mor(m,d2); print('mor',d2,b,l,rss(m,b))
    try: mor(m,1700.)
    except ValueError as e: print('mor 1700:',e)
    for l1,l2 in ((10.,0.),(10.,20.),(0.,20.),(400.,0.),(400.,20.)): print('enet',l1,l2,enet(m,l1,l2))
    L=2.0**np.arange(-4,11); print('gcv',[f'{l:g}:{gcv(m,l):.4f}' for l in L],'pick',pick(m,L),tik(m,pick(m,L)))
    y2=y.copy(); y2[np.arange(200)%10==0]+=2     # nudged data
    m2=mom(C,y2); print('nudge ols',tik(m,0),tik(m2,0),'iv',iv(m,1.4)[0],iv(m2,1.4)[0],'tik',tik(m,tr[-1]),tik(m2,tr[-1]))
    C,y=sim(20000); R=[]
    for n in (200,500,1000,2000,5000,10000,20000):
        k=mom(C[:,:n],y[:n]); t=tik(k,20.); q=iv(k,1.2); R.append((n,nm(tik(k,0)),nm(t),nm(q[0]),q[1])); print(R[-1],t,q[0])
    P=[mom(C[:,i:i+2500],y[i:i+2500]) for i in range(0,20000,2500)]
    M=[sum(p[j] for p in P) for j in range(4)]; print('merge',abs(iv(M,1.2)[0]-iv(mom(C,y),1.2)[0]).max())
    Ci,yi=impact(2000); D=[mom(Ci[:,i:i+200],yi[i:i+200]) for i in range(0,2000,200)]
    LS=np.array([tik(k,0.) for k in D]); pk=[pick(k,L) for k in D]; rg=np.array([tik(k,l) for k,l in zip(D,pk)])
    print("impact day1 ls",LS[0],'ridge',rg[0],'picks',pk); print("ls mean/sd",LS.mean(0),LS.std(0,ddof=1),'ridge mean/sd',rg.mean(0),rg.std(0,ddof=1))
    print('floors',[round(rss(k,tik(k,0.)),2) for k in D])
    X,r=alpha(5300); tr=mom(X[:,:300],r[:300]); te=mom(X[:,300:],r[300:]); oos=lambda b: rss(te,b)/te[0]
    print('alpha ls',oos(tik(tr,0.)),'ridge',pick(tr,L),oos(tik(tr,pick(tr,L))),'lasso100',oos(enet(tr,100.,0.)),enet(tr,100.,0.),'truth',oos(np.array([.6,.3,0,0,0,.4,0])))
    json.dump(dict(G=m[1].tolist(),c=m[2].tolist(),s=m[3],R=[list(map(float,r)) for r in R]),open('res.json','w'))
