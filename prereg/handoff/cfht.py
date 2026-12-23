import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from comb import *
import requests,csv,os,time
from concurrent.futures import ThreadPoolExecutor
def merge(w,f,e):
    # w in nm (air or vacuum as given), pieces = orders; each order normalised to its own continuum then weighted merge on G
    cut=np.where(np.diff(w)<0)[0]+1;num=np.zeros(len(G));den=np.zeros(len(G))
    for a,b in zip(np.r_[0,cut],np.r_[cut,len(w)]):
        if b-a<800: continue
        x=np.log(w[a:b]*10);y=f[a:b];er=e[a:b];ok=np.isfinite(y)&(er>0)
        if ok.sum()<800: continue
        i0,i1=np.searchsorted(np.log(G),[x[ok][0],x[ok][-1]]);i0+=30;i1-=30
        if i1-i0<2500 or np.median(y[ok])<=0: continue
        g=gf(np.interp(np.log(G[i0:i1]),x[ok],y[ok]),2.0/.6);n=(i1-i0)//400;h=g[:n*400].reshape(n,400);p=np.percentile(h,95,axis=1);p=gf(percentile_filter(p,70,9),3);c=np.interp(np.arange(i1-i0),np.arange(n)*400+200,p)
        if (c<=0).any(): continue
        sn2=np.interp(np.log(G[i0:i1]),x[ok],gf(np.maximum(y[ok]/er[ok],0),50))**2;L=i1-i0;tp=np.minimum(1,np.minimum(np.arange(L),L-1-np.arange(L))/600.);W=sn2*tp**2+1e-9;num[i0:i1]+=W*g/c;den[i0:i1]+=W
    return np.where(den>0,num/np.maximum(den,1e-12),1.),den
def vac2air(l): s=1e4/l;n=1+2.735182e-4+131.4182/l**2+2.76249e8/l**4;return l/n
def spec(fn,air):
    h=read(fn)[0][0];b=open(fn,'rb').read();k=b.index(b'END'+b' '*77);o=(k//2880+1)*2880;n1,n2=int(float(h['NAXIS1'])),int(float(h['NAXIS2']));d=np.frombuffer(b,'>f4',n1*n2,o).reshape(n2,n1);w,f,e=[d[i].astype(float) for i in (3,4,5)];return w,f,e
def align(w,f,e,R0):
    # find shift in log lambda to match ESPRESSO grid (absorbs air/vacuum only if the grid uses the same convention)
    n,_=merge(w,f,e);s=slice(np.searchsorted(G,5150),np.searchsorted(G,5800));a=n[s]-n[s].mean();r=R0[s]-R0[s].mean();N=len(a);cc=np.fft.irfft(np.fft.rfft(a,2*N)*np.conj(np.fft.rfft(r,2*N)));j=np.argmax(cc);y=cc[[(j-1)%(2*N),j,(j+1)%(2*N)]];sh=((j if j<N else j-2*N)+.5*(y[0]-y[2])/(y[0]-2*y[1]+y[2]))*.6
    return merge(w/np.exp(sh/299792.458),f,e)[0],sh
def getf(p):
    o='sif/raw_cf/%s.fits'%p
    if os.path.exists(o): return p
    for k in range(4):
        try:
            q=requests.get('https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/cadc:CFHT/%s.fits'%p,headers={'User-Agent':'research-client/1.0'},timeout=100)
            if q.status_code==200: open(o,'wb').write(q.content);return p
        except Exception: pass
        time.sleep(2)
    return None
ALL=list(csv.DictReader(open('sif/espadons.csv')));so=lambda x:'only' in x['instrument_keywords'] and x['productID'].endswith('i')
def pick():
    V=sorted([x for x in ALL if x['target_name'].lower()=='venus' and so(x)],key=lambda x:float(x['time_bounds_lower']));o=[]
    for c in (54800,55600,56600,56700,57100,57400,60800):
        q=[x for x in V if int(float(x['time_bounds_lower']))//100*100==c];o+=[(c,q[int(len(q)*f)]) for f in(.25,.5,.75)]
    return o
VE=[x for x in ALL if x['target_name'].lower() in('vesta','4 vesta') and so(x)]
if __name__=='__main__':
    P=[x['productID'] for x in VE]+[x['productID'] for _,x in pick()]
    with ThreadPoolExecutor(3) as ex: print([p for p in ex.map(getf,P)])
