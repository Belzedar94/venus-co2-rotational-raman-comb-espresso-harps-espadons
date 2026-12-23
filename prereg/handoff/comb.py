import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from ker import *
import raman
def sh_(B,T,even=True):
    k=.695035;J=np.arange(0,100);p=(2*J+1)*np.exp(-B*J*(J+1)/k/T)*np.where(J%2==0,1,0 if even else 1);p/=p.sum();o=[]
    for j in J:
        if p[j]<1e-5: continue
        o.append((-B*(4*j+6),p[j]*3*(j+1)*(j+2)/(2*(2*j+1)*(2*j+3))))
        if j>1:o.append((B*(4*j-2),p[j]*3*j*(j-1)/(2*(2*j+1)*(2*j-1))))
    o=np.array(o);o[:,1]/=o[:,1].sum();return o
def tpl(R,o,env=0):
    # env>0: replace comb by its smooth envelope (gaussian of env cm-1)
    out=np.zeros(len(R));i=np.arange(len(R))
    for d,w in o: out+=w*np.interp(i-d/D,i,R)
    if env: out=gf(out,env/D)
    return out
def chi(y,R,T_,rng=(1e8/6200,1e8/4000),L=300.,npoly=5):
    K=np.stack(T_,1) if T_ else np.zeros((len(R),0));R1=np.gradient(R);R2=np.gradient(R1);parts=[]
    for a in np.arange(rng[0],rng[1]-L+1,L):
        k=np.where((nu>=a)&(nu<a+L)&Mg)[0]
        if len(k)<.5*L/D: continue
        x=(nu[k]-a-L/2)/(L/2);P=np.stack([R[k]*x**j for j in range(npoly)]+[R1[k],R1[k]*x,R2[k]],1);Q,_=np.linalg.qr(P);parts.append((K[k]-Q@(Q.T@K[k]),y[k]-Q@(Q.T@y[k])))
    return parts
def gls(parts,sg=None,good=None):
    N=parts[0][0].shape[1];p=np.zeros(N)
    for it in range(4):
        A=np.zeros((N,N));B=np.zeros(N);c=0
        for j,(k,y) in enumerate(parts):
            r=y-k@p;s=1.4826*np.median(np.abs(r))+1e-9 if sg is None else sg[j];g=(np.abs(r)<4*s if (it and N) else np.ones(len(r),bool)) if good is None else good[j];w=1/s**2;A+=w*k[g].T@k[g];B+=w*k[g].T@y[g]
        if N:p=np.linalg.solve(A,B)
    out=[];gs=[];ss=[];ch=0
    for j,(k,y) in enumerate(parts):
        r=y-k@p;s=1.4826*np.median(np.abs(r)) if sg is None else sg[j];g=np.abs(r)<4*s if good is None else good[j];rr=r[g];ac=max(1,1+2*sum(np.corrcoef(rr[:-l],rr[l:])[0,1] for l in range(1,8)));ss.append(s if sg is not None else s*np.sqrt(ac));gs.append(g);ch+=(rr**2).sum()/ss[-1]**2
    return p,ch,ss,gs,(np.sqrt(np.diag(np.linalg.inv(A))) if N else None)
def compare(y,R,sets):
    # noise and mask frozen from the richest set, then every model judged with the same weights
    full=max(sets.values(),key=len);_,_,s,g,_=gls(chi(y,R,full));o={}
    for k,v in sets.items(): p,c,_,_,e=gls(chi(y,R,v),s,g);o[k]=(c,p,e)
    return o
if __name__=='__main__':
    z=np.load('sif/ab.npz');RV=tog(ref(REFV));one=np.ones(len(nu));B0=.39022
    co=tpl(RV,sh_(B0,240));n2=tpl(RV,raman.shifts('n2',240)/np.array([1,1]));n2/=1;n2=tpl(RV,np.c_[raman.shifts('n2',240)[:,0],raman.shifts('n2',240)[:,1]/raman.shifts('n2',240)[:,1].sum()]);co2x=tpl(co,sh_(B0,240))
    sets={'none':[],'flat':[one],'N2':[n2],'CO2':[co],'CO2 envelope':[tpl(RV,sh_(B0,240),2.)],'CO2+flat':[co,one],'CO2+N2':[co,n2],'CO2+CO2twice':[co,co2x],'CO2+twice+flat':[co,co2x,one],'all':[co,co2x,n2,one]}
    for a,y in list(zip(z['n'],z['s']))+[('titan21',tog(S[np.where(t=='titan')[0][0]])),('mirror',tog(S[REFV[1]]))]:
        o=compare(y,RV,sets);b=o['all'][0];print(a,'chi2 above the full model:');[print('   %-16s %8.0f   %s'%(k,v[0]-b,' '.join('%.2f+-%.2f%%'%(q*100,e*100) for q,e in zip(v[1],v[2])) if len(v[1]) else '')) for k,v in o.items()]
        sc=np.arange(.86,1.145,.02);c=[compare(y,RV,{'m':[tpl(RV,sh_(B0*q,240/q)),one],'e':[tpl(RV,sh_(B0,240),2.),one]})['m'][0] for q in sc];c=np.array(c);print('   spacing scan (1 = CO2), envelope kept fixed:',' '.join('%.2f:%.0f'%(q,v-c.min()) for q,v in zip(sc,c)),flush=True)
