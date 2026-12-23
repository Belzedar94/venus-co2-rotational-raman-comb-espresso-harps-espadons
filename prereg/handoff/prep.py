import sys;sys.path.insert(0,'scam');from lib import *
import glob,csv
from scipy.ndimage import gaussian_filter1d as gf,percentile_filter
c=299792.458;dl=0.6/c;GRID=np.exp(np.arange(np.log(3860.),np.log(7870.),dl));meta=[];S=[]
def cont(f,n=400):
    m=len(f)//n;g=f[:m*n].reshape(m,n);e=np.percentile(g,95,axis=1);x=np.arange(m)*n+n/2;e=gf(percentile_filter(e,70,9),3);return np.interp(np.arange(len(f)),x,e)
rows={r['dp_id'].replace(':','_'):r for r in csv.DictReader(open('sif/esp.csv'))};L=[]
for fn in sorted(glob.glob('sif/raw/*.fits')):
    k=re.split(r'[\\/]',fn)[-1][:-5];r=rows[k];O=read(fn);H=' '.join(O[0][2]);md=re.search(r"INS MODE\s*=\s*'(\w+)",H);d=O[1][1];w=d[d.dtype.names[0]][0].astype(float);f=d[d.dtype.names[1]][0].astype(float)
    if np.nanmedian(w)<1000: w=w*10
    ok=np.isfinite(f)&(w>3840)&(w<7890);L.append((r['target_name'].lower(),float(r['t_min']),float(r['snr']),md[1] if md else '?',k,w[ok],f[ok]))
L.sort(key=lambda x:(x[0]!='vesta',x[1]));ref=None
for t,mjd,snr,md,k,w,f in L:
    lw=np.log(w)
    def onto(sh):
        q=np.interp(np.log(GRID)+sh/c,lw,f);return gf(q,2.2/0.6)
    q=onto(0);n=q/np.maximum(cont(q),1e-30);seg=slice(np.searchsorted(GRID,5400),np.searchsorted(GRID,5800));a=n[seg]-n[seg].mean()
    if ref is None: ref=a;sh=0.
    else:
        N=len(a);cc=np.fft.irfft(np.fft.rfft(a,2*N)*np.conj(np.fft.rfft(ref,2*N)));j=np.argmax(cc);y=cc[[(j-1)%(2*N),j,(j+1)%(2*N)]];sh=((j if j<N else j-2*N)+.5*(y[0]-y[2])/(y[0]-2*y[1]+y[2]))*.6
    q=onto(sh);ct=cont(q);S.append((q/np.maximum(ct,1e-30)).astype('f4'));meta.append((t,mjd,snr,md,sh));print(t,'%.3f'%mjd,'snr %.0f'%snr,md,'shift %.2f km/s'%sh)
np.savez('sif/spec.npz',S=np.array(S),G=GRID,t=[m[0] for m in meta],mjd=[m[1] for m in meta],snr=[m[2] for m in meta],mode=[m[3] for m in meta])
