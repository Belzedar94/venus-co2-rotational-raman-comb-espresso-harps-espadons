import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from day import *
import json
VS=np.r_[np.arange(-30,-3.9,1),np.arange(4,30.1,1)]
def bestv(y):
    c=[gls(chi(y,R,[one,T['co']]+sky_terms(v)))[1] for v in VS]
    _,_,s,g,_=gls(chi(y,R,[one,T['co']]+sky_terms(VS[int(np.argmin(c))])));c=[gls(chi(y,R,[one,T['co']]+sky_terms(v)),s,g)[1] for v in VS];return float(VS[int(np.argmin(c))])
def test2(y):
    v=bestv(y);K=sky_terms(v);full=[T['co'],T['env'],T['odd'],one]+K;_,_,s,g,_=gls(chi(y,R,full))
    f=lambda k:gls(chi(y,R,[k,one]+K),s,g);c=np.array([f(k)[1] for k in T['sc']]);m=f(T['co']);e=f(T['env']);o=f(T['odd'])
    return dict(v=v,best=float(sc[c.argmin()]),next=float(np.sort(c)[1]-c.min()),env=float(e[1]-m[1]),odd=float(o[1]-m[1]),comb=float(m[0][0]*100),ecomb=float(m[4][0]*100),smooth=float(m[0][1]*100),sky=float(m[0][2]*100),skyN2=float(m[0][3]*100),near=[float(x-c.min()) for x in c[5:10]])
def show(n,r): print('%-16s spacing %.2f (next +%.0f) | comb beats envelope by %.0f, odd by %.0f | comb %.2f+-%.2f smooth %.2f sky %.1f%% at %+.0f'%(n,r['best'],r['next'],r['env'],r['odd'],r['comb'],r['ecomb'],r['smooth'],r['sky'],r['v']),flush=True)
if __name__=='__main__':
    res={}
    for c,x in pick():
        p=x['productID']
        if not os.path.exists('sif/raw_cf/%s.fits'%p): continue
        n,sh,sn=get(p);r=test2(tog(n));h=read('sif/raw_cf/%s.fits'%p)[0][0];res[p]=r;show('%d %s'%(c,p),r);print('        ',h.get('DATE-OBS',h.get('DATE')),h.get('UTC-OBS',h.get('UTIME')),h.get('RA'),h.get('DEC'),'snr %.0f'%sn,flush=True)
    json.dump(res,open('sif/day2.json','w'))
