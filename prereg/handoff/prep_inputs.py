# freeze compact inputs: ESPRESSO raw fibre fluxes (common wavelength grid) and mirrors; everything downstream is replayable offline
import sys;sys.path.insert(0,'bundle_p2/code')
from core import *
import glob,json,csv
f=sorted(glob.glob('work/in/esp_npz/*.npz'));w=None;F=[];K=[];N=[]
for x in f:
    q=np.load(x)
    if w is None: w=q['w']
    assert np.array_equal(w,q['w']); F.append(q['f'].astype('f4'));K.append(x[-16:-4].strip('\\/'));N.append(str(q['n']))
np.savez_compressed('bundle_p2/inputs/espresso_venus_flux.npz',wave=w,flux=np.array(F),key=np.array(K),eso_file=np.array(N))
z=np.load('work/in/spec.npz');k=[i for i in range(len(z['t'])) if z['t'][i]!='venus'];S=z['S'][k]
np.savez_compressed('bundle_p2/inputs/espresso_mirrors_norm.npz',S=S.astype('f4'),target=z['t'][k],mjd=z['mjd'][k],snr=z['snr'][k],mode=z['mode'][k])
assert np.allclose(z['G'],G,rtol=1e-13,atol=0),np.abs(z['G']-G).max()
print(len(K),[ (a,b) for a,b in zip(z['t'][k],np.round(z['mjd'][k],3))])
