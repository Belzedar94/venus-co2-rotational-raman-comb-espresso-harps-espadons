import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from day2 import *
from eph import info
def pick2():
    V=sorted([x for x in ALL if x['target_name'].lower()=='venus' and so(x)],key=lambda x:float(x['time_bounds_lower']));o=[]
    for c in (54800,55600,56600,56700,57100,57400):
        q=[x for x in V if int(float(x['time_bounds_lower']))//100*100==c];o+=[(c,q[int(len(q)*f)]) for f in(.1,.4,.6,.9)]
    return o
if __name__=='__main__':
    P=pick2()
    with ThreadPoolExecutor(3) as ex: print([p for p in ex.map(getf,[x['productID'] for _,x in P])])
    fo='sif/r6b.json';res=json.load(open(fo)) if os.path.exists(fo) else {}
    for c,x in P:
        p=x['productID']
        if p in res or not os.path.exists('sif/raw_cf/%s.fits'%p): continue
        I=info(float(x['time_bounds_lower']));n,sh,sn=get(p);y=tog(n);r=test2(y);fl=0
        if np.sign(r['v'])!=np.sign(I['delta']) and abs(r['v']+I['delta'])<4:
            y=np.interp(np.log(nu)+r['v']/299792.458*1.0,np.log(nu),y) if 0 else shv(y,-r['v']);r=test2(y);fl=1
        r.update(c=c,mjd=float(x['time_bounds_lower']),snr=sn,phase=I['phase'],delta=I['delta'],flip=fl);res[p]=r;json.dump(res,open(fo,'w'));print('phase %.0f expect sky %+.1f snr %.0f flip %d'%(I['phase'],I['delta'],sn,fl),end=' ');show('%d %s'%(c,p),r)
