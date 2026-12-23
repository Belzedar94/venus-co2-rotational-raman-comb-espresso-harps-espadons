import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
import a22
from a22 import *
from lib import read
import glob
from scipy.ndimage import gaussian_filter1d as gf,percentile_filter
def cont(f,n=400):
    m=len(f)//n;g=f[:m*n].reshape(m,n);e=np.percentile(g,95,axis=1);x=np.arange(m)*n+n/2;e=gf(percentile_filter(e,70,9),3);return np.interp(np.arange(len(f)),x,e)
c=299792.458
def load(f,col,wc='1_WAVE'):
    d=read(f)[1][1];w=d[wc][0].astype(float).ravel() if d[wc].ndim>1 else d[wc].astype(float);v=d[col][0].astype(float).ravel() if d[col].ndim>1 else d[col].astype(float)
    return w,v
def norm(w,f):
    lw=np.log(w);ok=np.isfinite(f)&(w>3840)&(w<7890);lw,f=lw[ok],f[ok]
    on=lambda sh:gf(np.interp(np.log(G)+sh/c,lw,f),2.2/.6)
    q=on(0);n=q/np.maximum(cont(q),1e-30);s=slice(np.searchsorted(G,5400),np.searchsorted(G,5800));a=n[s]-n[s].mean();r=S[0][s]-S[0][s].mean();N=len(a);cc=np.fft.irfft(np.fft.rfft(a,2*N)*np.conj(np.fft.rfft(r,2*N)));j=np.argmax(cc);y=cc[[(j-1)%(2*N),j,(j+1)%(2*N)]];sh=((j if j<N else j-2*N)+.5*(y[0]-y[2])/(y[0]-2*y[1]+y[2]))*.6
    q=on(sh);return q/np.maximum(cont(q),1e-30),sh
RV=ref(REFV)
def flat(s,a):
    ix=np.where((G>a)&(G<a+300)&M)[0][::3];x=(G[ix]-a-150)/150;R1=np.gradient(RV);R2=np.gradient(R1);A=np.stack([RV[ix]*x**k for k in range(5)]+[R1[ix],R1[ix]*x,R2[ix],np.ones(len(ix))],1);y=s[ix];k=np.ones(len(ix),bool)
    if len(ix)<300: return np.nan,np.nan
    for _ in range(3):
        p=np.linalg.lstsq(A[k],y[k],rcond=None)[0];r=y-A@p;sg=1.4826*np.median(np.abs(r[k]));k=np.abs(r)<5*sg
    return p[-1]*100,sg*100*np.sqrt(3*np.linalg.inv(A[k].T@A[k])[-1,-1])
if __name__=='__main__':
    W=np.arange(3900,7500,300.);print('window start      ',' '.join('%6d'%a for a in W))
    for f in sorted(glob.glob('sif/raw_ab/*.fits')):
        for col in (['2_FLUX','16_FLUX_EL'] if 'SFLA' in f else ['2_FLUX_EL']):
            w,v=load(f,col);n,sh=norm(w,v);R=[flat(n,a) for a in W];print(f[14:18],f[33:41],'%-10s %+6.2f km/s'%(col[2:],sh),' '.join('%6.2f'%r[0] for r in R),'| err',' '.join('%.2f'%r[1] for r in R))
    for i in range(len(t)):
        if t[i]!='venus': R=[flat(S[i],a) for a in W];print('%-9s %.0f %-9s     '%(t[i],mjd[i],mode[i]),' '.join('%6.2f'%r[0] for r in R))
