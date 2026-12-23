import sys,json,numpy as np
z=np.load('sif/spec.npz');S=z['S'].astype(float);G=z['G'];t=z['t'];mjd=z['mjd'];snr=z['snr'];mode=z['mode']
ed=np.arange(3900,7861,100.);cen=(ed[1:]+ed[:-1])/20
MK=[(3930,3937),(3965,3972),(5870,5990),(6270,6340),(6460,6605),(6860,6960),(7150,7350),(7585,7720),(7810,7870)]
M=np.ones(len(G),bool)
for a,b in MK: M&=~((G>a)&(G<b))
bi=np.digitize(G,ed)-1;IDX=[np.where((bi==i)&M)[0][::4] for i in range(len(cen))];FULL=[(bi==i).sum()/4 for i in range(len(cen))];GOOD=np.array([len(a)>.5*n for a,n in zip(IDX,FULL)])
UH=(mode=='SINGLEUHR')
def fit(s,R):
    R1=np.gradient(R);R2=np.gradient(R1);f=np.full(len(cen),np.nan);e=f.copy()
    for i,ix in enumerate(IDX):
        if not GOOD[i]: continue
        x=(G[ix]/10-cen[i])/5;A=np.stack([R[ix],x*R[ix],x*x*R[ix],R1[ix],R2[ix],np.ones(len(ix))],1);y=s[ix];k=np.ones(len(ix),bool)
        for _ in range(3):
            C=np.linalg.inv(A[k].T@A[k]);p=C@(A[k].T@y[k]);r=y-A@p;sg=1.4826*np.median(np.abs(r[k]));k=np.abs(r)<4*sg
        rr=r[k];ac=1+2*sum(np.corrcoef(rr[:-l],rr[l:])[0,1] for l in(1,2,3,4));f[i]=p[5]/p[0];e[i]=np.sqrt(C[5,5]*sg**2*max(ac,1))/p[0]
    return f,e
def ref(ix): w=snr[ix]**2;return (S[ix]*w[:,None]).sum(0)/w.sum()
def group(F,E):
    W=1/E**2;f=(F*W).sum(0)/W.sum(0);e=W.sum(0)**-.5
    if len(F)>2: e=e*max(1,np.nanmedian(np.sqrt(np.nansum((F-f)**2/E**2,0)/(len(F)-1))))
    return f,e
REFV=np.where((t=='vesta')&UH)[0];REFA=np.where(t=='vesta')[0]
def model(d,e,band=None):
    g=GOOD;A=[np.ones(g.sum()),(400/cen[g])**4]
    if band: A.append(np.exp(-4*np.log(2)*((cen[g]-band[0])/band[1])**2))
    A=np.stack(A,1);W=1/e[g]**2;C=np.linalg.inv((A*W[:,None]).T@A);p=C@((A*W[:,None]).T@d[g]);return p,np.sqrt(np.diag(C)),float((W*(d[g]-A@p)**2).sum())
def best(d,e):
    b=(0,)
    for c in np.arange(450,771,10.):
        for wd in (20,30,40,60,80):
            if (GOOD&(np.abs(cen-c)<wd/2)).sum()<max(1,.5*wd/10): continue
            p,s,x=model(d,e,(c,wd));q=p[2]/s[2]
            if q>b[0]: b=(float(q),float(c),float(wd),float(p[2]*100))
    return b
