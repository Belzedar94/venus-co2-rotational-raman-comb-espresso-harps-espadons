"""A second method for the main claim, written by a separate reviewer (an AI agent that was asked to break the claim and did not use the fit code).
Per window of 250 cm-1 the solar spectrum, its first two derivatives and slope terms are removed; the rest is multiplied with copies of the mirror
spectrum shifted by -60 to 60 cm-1. In that curve a wave is fitted with a free period (0.70 to 1.30 times 8B) and the phase of even or odd J.
Shares with the first method only the inputs, and for ESPaDOnS the measured velocity of the sky. usage: second_method.py [workers] [outdir]"""
import os,sys,json
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"): os.environ[k]="1"
import numpy as np
from multiprocessing import Pool
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); BD=os.path.join(HERE,'inputs')
c=299792.458; B=0.39022; kB=0.6950348
DV=.6; G=np.exp(np.arange(np.log(3860.),np.log(7870.),DV/c)); d=.25; NU=np.arange(1e8/6800,1e8/3900,d); LAM=1e8/NU
BADA=[(3925,3942),(3960,3975),(5870,5990),(6270,6340),(6460,6605),(6860,6960)]
LO,HI=1e8/6200,1e8/4000; CH=250.
Sh=np.arange(-60,60.01,.25); 
QS=np.round(np.arange(.70,1.3001,.0025),4)

def lines(T=240.,par='even',q=1.):
    J=np.arange(0,90); w=(2*J+1)*np.exp(-B*J*(J+1)/kB/T); w=w*{'even':J%2==0,'odd':J%2==1,'all':J>=0}[par]
    st=w*1.5*(J+1)*(J+2)/((2*J+1)*(2*J+3)); an=np.where(J>1,w*1.5*J*(J-1)/((2*J+1.)*np.maximum(2*J-1,1)),0)
    p=np.r_[-B*q*(4*J+6),B*q*(4*J-2)]; v=np.r_[st,an]; m=v>0; return p[m],v[m]/v[m].sum()
def shift(R,s,dd=d):
    i=np.arange(len(R)); return np.interp(i-s/dd,i,R)
def inject(R,amp,**k):
    p,w=lines(**k); return amp*(sum(a*shift(R,s) for s,a in zip(p,w))-R)

def cov(y,R,mask=None,extra=()):
    ok=np.ones(len(NU),bool) if mask is None else mask.copy()
    for a,b in BADA: ok&=~((LAM>a)&(LAM<b))
    R1=np.gradient(R); R2=np.gradient(R1); T=np.array([shift(R,s) for s in Sh]); C=[];N=[];AC=[]
    for a in np.arange(LO,HI-CH+1,CH):
        k=np.where((NU>=a)&(NU<a+CH)&ok)[0]
        if len(k)<.6*CH/d: continue
        x=(NU[k]-a-CH/2)/(CH/2); P=np.stack([R[k]*x**j for j in range(4)]+[R1[k],R1[k]*x,R2[k],np.ones(len(k))]+[e[k] for e in extra],1)
        Q,_=np.linalg.qr(P); r=y[k]-Q@(Q.T@y[k]); s=1.4826*np.median(abs(r-np.median(r)))+1e-9; r=np.clip(r,-5*s,5*s)
        t=T[:,k]; t=t-(t@Q)@Q.T; C.append(t@r/s**2); N.append((t*t).sum(1)/s**2)
    return np.array(C),np.array(N)

def harm(Cs,q,lo=7.,hi=50.):
    """fit c(s)=smooth(3) per side + A cos + D sin at period 8Bq, phase of even J"""
    out=[]
    X=[];Y=[]
    for sg in (-1,1):
        m=(sg*Sh>=lo)&(sg*Sh<=hi); a=abs(Sh[m]); ph=2*np.pi*(a-6*B*q)/(8*B*q); u=(a-28)/22; Z=np.zeros((m.sum(),8)); o=0 if sg<0 else 3
        Z[:,o]=1;Z[:,o+1]=u;Z[:,o+2]=u*u; Z[:,6]=np.cos(ph);Z[:,7]=np.sin(ph); X.append(Z);Y.append(Cs[m])
    X=np.concatenate(X);Y=np.concatenate(Y); p,*_=np.linalg.lstsq(X,Y,rcond=None); return p[6],p[7]

def analyse(y,R,mask=None,extra=()):
    C,N=cov(y,R,mask,extra); Cs=C.sum(0)/N.sum(0); 
    A=np.array([harm(Cs,q) for q in QS]); amp=np.hypot(A[:,0],A[:,1]); j=int(amp.argmax())
    far=abs(QS-1)>.06; sd=np.sqrt(np.mean(A[far]**2)); j1=int(np.argmin(abs(QS-1)))
    # refine peak
    qf=np.arange(.97,1.0301,.0005); f=np.array([harm(Cs,q)[0] for q in qf]); 
    # jackknife over chunks for the even-phase amplitude at q=1
    n=len(C); jk=np.array([harm((C.sum(0)-C[i])/(N.sum(0)-N[i]),1.)[0] for i in range(n)]); se=np.sqrt((n-1)/n*((jk-jk.mean())**2).sum())
    return dict(q=float(QS[j]),qfine=float(qf[f.argmax()]),A1=float(A[j1,0]),D1=float(A[j1,1]),phase=float(np.degrees(np.arctan2(A[j,1],A[j,0]))),snr=float(A[j1,0]/sd),far=float(amp[far].max()),se=float(se),t=float(A[j1,0]/se),n=n)

# ---- own ESPRESSO normalisation
def contin(f,n=500):
    m=len(f)//n; e=np.sort(f[:m*n].reshape(m,n),1)[:,int(.93*n)]; e=np.array([np.sort(e[max(0,i-4):i+5])[int(.65*len(e[max(0,i-4):i+5]))] for i in range(m)])
    ker=np.exp(-.5*(np.arange(-8,9)/2.5)**2);ker/=ker.sum(); e=np.convolve(np.pad(e,8,'edge'),ker,'valid'); return np.interp(np.arange(len(f)),np.arange(m)*n+n/2,e)
def blur(x,s):
    h=int(5*s)+1; k=np.exp(-.5*(np.arange(-h,h+1)/s)**2); k/=k.sum(); return np.convolve(np.pad(x,h,'edge'),k,'valid')
def esp_venus(i,R0g,z):
    w,f=z['wave'],z['flux'][i].astype(float); ok=np.isfinite(f)&(w>3840)&(w<7890); lw=np.log(w[ok]); f=f[ok]
    g=lambda v:(lambda q:q/contin(q))(blur(np.interp(np.log(G)+v/c,lw,f),2.2/DV)); a=g(0.); s=slice(np.searchsorted(G,5400),np.searchsorted(G,5800))
    L=np.arange(-80,81); x=a[s]-a[s].mean(); cc=[np.dot(x[100:-100],(R0g[s]-R0g[s].mean())[100+l:len(x)-100+l]) for l in L]; j=int(np.argmax(cc))
    if j in(0,160): raise RuntimeError('vel')
    v=-(L[j]+.5*(cc[j-1]-cc[j+1])/(cc[j-1]-2*cc[j]+cc[j+1]))*DV
    return np.interp(LAM,G,g(v)),v

wm=lambda S,s:np.average(np.asarray(S,float),axis=0,weights=np.asarray(s,float)**2)
CX={}
def load():
    if CX: return CX
    m=np.load(BD+'/espresso_mirrors_norm.npz'); t=m['target'].astype(str); u=m['mode'].astype(str)=='SINGLEUHR'; k=np.where((t=='vesta')&u)[0]; Rg=wm(m['S'][k],m['snr'][k]); CX.update(m={x:m[x] for x in m.files},t=t,u=u,Rg=Rg,RE=np.interp(LAM,G,Rg)); CX['v']=np.load(BD+'/espresso_venus_flux.npz'); CX['vk']=[str(x) for x in CX['v']['key']]; CX['vf']=dict(wave=CX['v']['wave'],flux=CX['v']['flux'])
    h=np.load(BD+'/harps_norm.npz'); CX['h']={x:h[x] for x in h.files}
    e=np.load(BD+'/espadons_norm.npz'); CX['e']={x:e[x] for x in e.files}; f=np.load(BD+'/espadons_fresh.npz'); CX['f']={x:f[x] for x in f.files if x!='missing'}
    kv=CX['e']['kind'].astype(str)=='vesta'; CX['RP']=wm(CX['e']['S'][kv],CX['e']['snr'][kv]); return CX
SK={**json.load(open(os.path.join(HERE,'results','fresh.json')))['venus'],**json.load(open(os.path.join(HERE,'results','lines.json')))['espadons']}
def vs(a,v): return np.interp(np.log(NU)+v/c,np.log(NU),a)
def job(a):
    X=load(); s,i=a; h=X['h']
    if s=='E': y,_=esp_venus(i,X['Rg'],X['vf']); return s,X['vk'][i],analyse(y,X['RE'])
    if s=='EvsP': y,_=esp_venus(i,X['Rg'],X['vf']); return s,X['vk'][i],analyse(y,X['RP'])
    if s in('M',):
        o=[j for j in range(len(X['t'])) if X['t'][j]!='titan' and j!=i and X['u'][j]==X['u'][i]]; S=X['m']['S']; return s,X['t'][i]+str(i),analyse(np.interp(LAM,G,S[i].astype(float)),np.interp(LAM,G,wm(S[o],X['m']['snr'][o])))
    if s in('H','HvsE','Moon'):
        fb=h['fibre'].astype(str); kd=h['kind'].astype(str); r=X['RE'] if s=='HvsE' else wm(h['S'][(k:=np.where((kd=='moon')&(fb==fb[i])&(np.arange(len(fb))!=i))[0])],h['snr'][k]); return s,str(h['key'][i]),analyse(h['S'][i].astype(float),r,h['mask_lit'])
    if s=='V':
        e=X['e']; k=[j for j in range(len(e['key'])) if str(e['kind'][j])=='vesta' and j!=i]; return s,str(e['key'][i]),analyse(e['S'][i].astype(float),wm(e['S'][k],e['snr'][k]))
    e=X['e'] if s=='P' else X['f']; q=SK[str(e['key'][i])]; y=e['S'][i].astype(float); y=vs(y,-q['v']) if q['flip'] else y; return s,str(e['key'][i]),analyse(y,X['RP'],None,(vs(X['RP'],q['v']),))


def artefact(n):
    """a Vesta spectrum with a known defect and no Raman light, analysed like Venus against the other Vesta spectra"""
    X=load(); o=np.where((X['t']=='vesta')&X['u'])[0]; S=X['m']['S']; Rg=wm(S[o[1:]],X['m']['snr'][o[1:]]); R=np.interp(LAM,G,Rg); y=S[o[0]].astype(float); lg=np.log(G); rng=np.random.Generator(np.random.PCG64(1)); r=R; t=None; w=lambda a,per:np.interp(lg+a/c*np.sin(2*np.pi*G/per),lg,y); dep=lambda co:(lambda q:1-(1-y)*(1+.05*q/q.std()))(blur(rng.normal(size=len(G)),co/5000*c/DV))
    nB=1.98957; J=np.arange(60); p_=np.where(J%2==0,6,3)*(2*J+1)*np.exp(-nB*J*(J+1)/kB/280); st=p_*1.5*(J+1)*(J+2)/((2*J+1)*(2*J+3)); an=np.where(J>1,p_*1.5*J*(J-1)/((2*J+1.)*np.maximum(2*J-1,1)),0); q=[(s,a) for s,a in zip(np.r_[-nB*(4*J+6),nB*(4*J-2)],np.r_[st,an]/(st.sum()+an.sum())) if a>1e-6]; n2=lambda z:sum(a*shift(z,s) for s,a in q)
    if n=='none': pass
    elif n.startswith('Vesta blurred'): y=blur(y,float(n.split()[2])/DV)
    elif n=='reference blurred 3 km/s': r=np.interp(LAM,G,blur(Rg,3/DV))
    elif n.startswith('wavelength ripple'): y=w(*{'0.2':(.2,3.),'0.5':(.5,8.),'0.3':(.3,40.)}[n.split()[2]])
    elif n=='flux fringe 0.5 percent at 3.122 cm-1': y=y*(1+.005*np.cos(2*np.pi*(1e8/G)/(8*B)))
    elif n=='wavelength fringe 0.3 km/s at 3.122 cm-1': y=np.interp(lg+.3/c*np.cos(2*np.pi*(1e8/G)/(8*B)),lg,y)
    elif n.startswith('line depth'): y=dep(float(n.split()[-2]))
    elif n=='non linearity, power 1.05': y=np.clip(y,1e-4,None)**1.05
    elif n=='flat light 5 percent': y=.95*y+.05
    elif n=='halo of 8 percent, 60 cm-1 wide': t=.92*np.interp(LAM,G,y)+.08*blur(R,60/d)
    elif n=='N2 lines 3 percent': t=np.interp(LAM,G,y)+.03*(n2(R)-R)
    elif n=='sky 30 percent at 12 km/s with N2 lines': k=vs(R,12.); t=.7*np.interp(LAM,G,y)+.3*(.96*k+.04*n2(k))
    else: raise ValueError(n)
    a=analyse(np.interp(LAM,G,y) if t is None else t,r); return n,dict(q=a['q'],A1=a['A1'])
ART=['none','Vesta blurred 2 km/s','Vesta blurred 4 km/s','reference blurred 3 km/s','wavelength ripple 0.2 km/s, 3 A','wavelength ripple 0.5 km/s, 8 A','wavelength ripple 0.3 km/s, 40 A','flux fringe 0.5 percent at 3.122 cm-1','wavelength fringe 0.3 km/s at 3.122 cm-1','line depth 5 percent, random over 0.3 A','line depth 5 percent, random over 5 A','non linearity, power 1.05','flat light 5 percent','halo of 8 percent, 60 cm-1 wide','N2 lines 3 percent','sky 30 percent at 12 km/s with N2 lines']

def main(W=4,out=os.path.join(HERE,'results')):
    X=load(); h=X['h']; kd=h['kind'].astype(str); J=[(s,i) for s in ('E','EvsP') for i in range(34) if '58363.9812' not in X['vk'][i]]+[('M',i) for i in range(len(X['t'])) if X['t'][i]!='titan']
    ok=[i for i in range(len(kd)) if kd[i]=='venus' and h['snr'][i]>=130 and h['peak'][i]<6e4]; J+=[(s,i) for s in ('H','HvsE') for i in ok]+[('Moon',i) for i in range(len(kd)) if kd[i]=='moon' and h['snr'][i]>=60]
    for s,e in (('P',X['e']),('F',X['f'])):
        J+=[(s,i) for i in range(len(e['key'])) if str(e['kind'][i])!='vesta' and SK[str(e['key'][i])]['sky']<25 and SK[str(e['key'][i])]['snr']>=150]
    J+=[('V',i) for i in range(len(X['e']['key'])) if str(X['e']['kind'][i])=='vesta' and X['e']['snr'][i]>=150]
    if W>1:
        with Pool(W) as p: R=p.map(job,J,chunksize=1); D=p.map(artefact,ART,chunksize=1)
    else: R=list(map(job,J)); D=list(map(artefact,ART))
    # strength scale: 1 percent of CO2, odd-J and all-J lines put into a Vesta spectrum
    o=np.where((X['t']=='vesta')&X['u'])[0]; y=np.interp(LAM,G,X['m']['S'][o[0]].astype(float)); Ro=np.interp(LAM,G,wm(X['m']['S'][o[1:]],X['m']['snr'][o[1:]])); f=lambda **k:analyse(y+inject(Ro,.01,**k),Ro)['A1']; a0=analyse(y,Ro)['A1']; k=f()-a0
    N=dict(E='ESPRESSO',EvsP='ESPRESSO against ESPaDOnS Vesta',M='mirrors ESPRESSO',H='HARPS',HvsE='HARPS against ESPRESSO Vesta',Moon='mirrors Moon',P='ESPaDOnS used',F='ESPaDOnS new',V='mirrors ESPaDOnS Vesta'); S={}
    for s,n in N.items():
        q=[x[2] for x in R if x[0]==s]; A=[x['A1']/k for x in q]; S[n]=dict(n=len(q),peak_within_half_percent=int(sum(abs(x['q']-1)<=.00501 and x['A1']>0 for x in q)),peak_within_one_percent=int(sum(abs(x['q']-1)<=.01001 and x['A1']>0 for x in q)),even_percent_median=float(np.median(A)),even_percent_range=[float(min(A)),float(max(A))])
    D={n:dict(peak=a['q'],even_percent=float(a['A1']/k)) for n,a in D}; O=dict(score=S,artefacts=D,artefact_largest_percent=float(max(abs(a['even_percent']) for a in D.values())),injected_1_percent=dict(even=1.,odd=float((f(par='odd')-a0)/k),all_J=float((f(par='all')-a0)/k)),spectra={N[s]+' '+n:r for s,n,r in R}); json.dump(O,open(os.path.join(out,'second_method.json'),'w'),indent=1); return O


if __name__=='__main__':
    O=main(int(sys.argv[1]) if len(sys.argv)>1 else 4,sys.argv[2] if len(sys.argv)>2 else os.path.join(HERE,'results'))
    for n,s in O['score'].items(): print('%-34s'%n,s)
    print(O['injected_1_percent'],O['artefact_largest_percent'])
    for n,a in O['artefacts'].items(): print('   %-44s'%n,a)
