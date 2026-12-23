import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
from comb import *
import glob,json
one=np.ones(len(nu));B0=.39022;sc=np.round(np.arange(.86,1.145,.02),2)
def temp(R):
    d={'co':tpl(R,sh_(B0,240)),'env':tpl(R,sh_(B0,240),2.),'odd':tpl(R,sh_(B0,240,False)),'one':one};d['sc']=[tpl(R,sh_(B0*q,240/q)) for q in sc];return d
def test(y,R,T):
    c=[]
    for k in T['sc']: c.append(compare(y,R,{'m':[k,one],'e':[T['env'],one]})['m'][0])
    c=np.array(c);o=compare(y,R,{'m':[T['co'],one],'e':[T['env'],one]});q=compare(y,R,{'m':[T['co'],one],'e':[T['odd'],one]})
    f=[]
    for a,b in((3900,4400),(4700,5300)):
        p,_,_,_,e=gls(chi(y,R,[T['co'],one],(1e8/b,1e8/a+1),300.));f+=[p[0]*100,e[0]*100]
    s=gls(chi(y,R,[one]));p=o['m'][1]*100
    return dict(best=float(sc[c.argmin()]),next=float(np.sort(c)[1]-c.min()),env=float(o['e'][0]-o['m'][0]),odd=float(q['e'][0]-q['m'][0]),comb=float(p[0]),smooth=float(p[1]),fill=float(s[0][0]*100),blue=f[:2],red=f[2:])
def line(n,r): print('%-16s best spacing %.2f (next +%.0f) | even comb beats envelope by %.0f, odd comb by %.0f | comb %.2f%% smooth %.2f%% fill %.2f%% | comb blue %.2f+-%.2f red %.2f+-%.2f'%(n,r['best'],r['next'],r['env'],r['odd'],r['comb'],r['smooth'],r['fill'],*r['blue'],*r['red']),flush=True)
if __name__=='__main__':
    res={}
    if sys.argv[1]=='mirrors':
        MI=[i for i in range(len(t)) if t[i] in('vesta','ceres','ganymede')]
        for i in MI:
            R=tog(ref([j for j in MI if j!=i and UH[j]==UH[i]]));res['%s_%.3f'%(t[i],mjd[i])]=r=test(tog(S[i]),R,temp(R));line('%s_%.3f'%(t[i],mjd[i]),r)
    else:
        R=tog(ref(REFV));T=temp(R)
        for f in sorted(glob.glob('sif/npz/*.npz')):
            if '58363.9812' in f: continue
            z=np.load(f);n,sh=norm(z['w'],z['f'].astype(float));k=f[8:-4].strip('\\/');res[k]=r=test(tog(n),R,T);line(k,r)
    json.dump(res,open('sif/conf_%s.json'%sys.argv[1],'w'),indent=1)
