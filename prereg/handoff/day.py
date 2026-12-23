import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from cfht2_lib import *
import raman
Rr=np.load('sif/cf_ref.npz')['R'];RL=Rr;R=tog(Rr);T=temp(R)
raw=raman.shifts('n2',280);n2=tpl(R,np.c_[raw[:,0],raw[:,1]/raw[:,1].sum()])
def shv(a,v): return np.interp(np.log(nu)+v/299792.458,np.log(nu),a)   # +v : lines appear redder
def sky_terms(v): return [shv(R,v),shv(n2,v)]
def scan(y,vs=np.r_[np.arange(-30,-3.9,1),np.arange(4,30.1,1)]):
    c=[gls(chi(y,R,[one,T['co']]+sky_terms(v)))[1] for v in vs]; return vs,np.array(c)
if __name__=='__main__':
    for c,x in pick():
        p=x['productID']
        if not os.path.exists('sif/raw_cf/%s.fits'%p): continue
        n,sh,sn=get(p);y=tog(n)
        # frozen weights from no-sky model to compare
        _,c0,s,g,_=gls(chi(y,R,[one,T['co']]));vs=np.r_[np.arange(-30,-3.9,1),np.arange(4,30.1,1)]
        cc=np.array([gls(chi(y,R,[one,T['co']]+sky_terms(v)),s,g)[1] for v in vs]);j=cc.argmin();q,_,_,_,e=gls(chi(y,R,[one,T['co']]+sky_terms(vs[j])))
        h=read('sif/raw_cf/%s.fits'%p)[0][0]
        print(c,p,'shift vs Vesta frame %.1f'%sh,'UT',h.get('UTIME',h.get('UTC-OBS')),'airm',h.get('AIRMASS'),'exp',h.get('EXPTIME'),'| best sky velocity %+.0f km/s, chi2 falls %.0f of %.0f | smooth %.2f comb %.2f+-%.2f sky %.2f+-%.2f sky Raman %.2f'%(vs[j],c0-cc[j],c0,q[0]*100,q[1]*100,e[1]*100,q[2]*100,e[2]*100,q[3]*100),flush=True)
