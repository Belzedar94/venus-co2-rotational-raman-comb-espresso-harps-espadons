import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from cfht import *
from conf import temp,test,line
import json
def nair(l): s=1e4/l;return 1+2.735182e-4+131.4182e0/l**2+2.76249e8/l**4
def nair(l): return 1+2.735182e-4+131.4182/l**2+2.76249e8/l**4
R0=S[REFV[0]]
def get(p):
    w,f,e=spec('sif/raw_cf/%s.fits'%p,1);w=w*nair(w*10);n,sh=align(w,f,e,R0);den=merge(w,f,e)[1];k=(G>5000)&(G<5800);return n,sh,np.sqrt(np.median(den[k]))
V={}
for x in VE:
    p=x['productID'];n,sh,sn=get(p);V[p]=(n,sn,float(x['time_bounds_lower']));print('vesta',p,x['time_bounds_lower'],'shift %.1f km/s snr %.0f'%(sh,sn))
def rf(ks): w=np.array([V[k][1]**2 for k in ks]);return (np.array([V[k][0] for k in ks])*w[:,None]).sum(0)/w.sum()
res={}
G1=[k for k in V if V[k][2]<54500];G2=[k for k in V if 55000<V[k][2]<56000]
for a,b,n in ((G2,G1+[k for k in V if V[k][2]>56000],'vesta 2011 vs rest'),(G1,G2,'vesta 2006 vs 2011')):
    R=tog(rf(b));r=test(tog(rf(a)),R,temp(R));line(n,r);res[n]=r
R=tog(rf(list(V)));T=temp(R);np.savez('sif/cf_ref.npz',R=rf(list(V)))
for c,x in pick():
    p=x['productID']
    if not os.path.exists('sif/raw_cf/%s.fits'%p): continue
    n,sh,sn=get(p);r=test(tog(n),R,T);k='%d %s'%(c,p);r['snr']=sn;r['mjd']=float(x['time_bounds_lower']);res[k]=r;line(k+' s%.0f'%sn,r)
json.dump(res,open('sif/conf_cfht.json','w'),indent=1)
