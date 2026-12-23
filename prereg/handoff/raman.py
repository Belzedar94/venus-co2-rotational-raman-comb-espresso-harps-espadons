import sys;sys.path.insert(0,'sif');from a22 import *
# solar-like reference with absolute continuum shape needed only over a few nm: use normalised mirror spectrum times smooth 5772 K Planck photon curve (local slope only)
def shifts(gas,T):
    B,gw={'n2':(1.98957,(6,3)),'co2':(0.39022,(1,0))}[gas];k=.695035;J=np.arange(0,90);g=np.where(J%2==0,gw[0],gw[1]);p=g*(2*J+1)*np.exp(-B*J*(J+1)/k/T);p/=p.sum();o=[]
    for j in J:
        if p[j]<1e-5: continue
        o.append((-B*(4*j+6),p[j]*3*(j+1)*(j+2)/(2*(2*j+1)*(2*j+3))))       # Stokes, photon loses energy
        if j>1: o.append((B*(4*j-2),p[j]*3*j*(j-1)/(2*(2*j+1)*(2*j-1))))
    return np.array(o)
def blur(R,gas,T):
    nu=1e8/G;out=np.zeros_like(R);W=shifts(gas,T)
    for d,w in W: out+=w*np.interp(1e8/(nu-d),G,R)   # light arriving at nu came from nu-d
    return out/W[:,1].sum()
if __name__=='__main__':
    gas,T=sys.argv[1],float(sys.argv[2]);who=sys.argv[3].split(',');era=float(sys.argv[4])
    MI=[i for i in np.where(np.isin(t,['vesta','ceres','ganymede']))[0] if (mjd[i]>59000)==(era>59000)];MI=[i for i in MI if t[i]!='ceres' or mjd[i]>59000 or era<59000]
    W0=np.arange(3900,6100,300.)
    def fit2(s,R):
        Rb=blur(R,gas,T);R1=np.gradient(R);R2=np.gradient(R1);res=[]
        for a in W0:
            ix=np.where((G>a)&(G<a+300)&M)[0][::4];x=(G[ix]-a-150)/150;B=[R[ix]*x**k for k in range(6)]+[R1[ix],R1[ix]*x,R2[ix],R2[ix]*x];y=s[ix];k=np.ones(len(ix),bool);o=[]
            for T_ in ([np.ones(len(ix))],[Rb[ix]],[np.ones(len(ix)),Rb[ix]]):
                A=np.stack(B+T_,1);kk=k.copy()
                for _ in range(3):
                    p=np.linalg.lstsq(A[kk],y[kk],rcond=None)[0];r=y-A@p;sg=1.4826*np.median(np.abs(r[kk]));kk=np.abs(r)<4*sg
                o.append((p,kk,r))
            kk=o[0][1]&o[1][1]&o[2][1];sg2=np.var(o[2][2][kk]);rr=o[2][2][kk];ac=max(1,1+2*sum(np.corrcoef(rr[:-l],rr[l:])[0,1] for l in range(1,9)));c=[(q[2][kk]**2).sum()/sg2/ac for q in o]
            A=np.stack(B+[np.ones(len(ix)),Rb[ix]],1)[kk];C=np.linalg.inv(A.T@A)*sg2*ac;p=np.linalg.lstsq(A,y[kk],rcond=None)[0];res.append((o[0][0][10],o[1][0][10],c[0]-c[1],p[10],p[11],np.sqrt(C[10,10]),np.sqrt(C[11,11])))
        return np.array(res)
    RM=ref(MI)
    print('mirrors',[(str(t[i]),int(mjd[i])) for i in MI]);print('window start:',W0.astype(int))
    for nm_ in who:
        for i in (np.where(t==nm_)[0] if nm_!='mirrors' else MI):
            r=fit2(S[i],RM if i not in MI else ref([j for j in MI if j!=i]));w=1/r[:,6]**2;v=1/r[:,5]**2
            print(t[i],int(mjd[i]),'flat only %',np.round(r[:,0]*100,2),'| Raman only %',np.round(r[:,1]*100,2),'| chi2 gain Raman over flat',np.round(r[:,2],0),'sum %.0f'%r[:,2].sum(),'| both: flat %.2f (%.1f s) Raman %.2f (%.1f s)'%((r[:,3]*v).sum()/v.sum()*100,(r[:,3]*v).sum()/v.sum()**.5,(r[:,4]*w).sum()/w.sum()*100,(r[:,4]*w).sum()/w.sum()**.5),flush=True)
