import sys;sys.path.insert(0,'sif');sys.path.insert(0,'scam')
import requests,csv,io,os,time
s=requests.Session();s.headers['User-Agent']='research-client/1.0';os.makedirs('sif/npz',exist_ok=True)
from lib import read
import numpy as np
rows=[l for l in csv.DictReader(open('sif/esp.csv')) if l['target_name']=='Venus'];t0=time.time()
lf='sif/links.csv';L={}
if os.path.exists(lf): L={r[0]:r[1:] for r in csv.reader(open(lf))}
for w in rows:
    d=w['dp_id']
    if d not in L:
        for k in range(3):
            try:
                r=s.post('https://archive.eso.org/tap_obs/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY="select archive_id,original_filename from phase3v2.product_files where product_id='%s'"%d),timeout=100);rr=list(csv.DictReader(io.StringIO(r.text)))
                if rr and 'original_filename' in rr[0]:
                    f=sorted((x['original_filename'],x['archive_id']) for x in rr if x['original_filename'][:7] in('ES_SFLA','ES_SFLB','ES_S1DA','ES_SFLC') and x['original_filename'].endswith('.fits'));A=[x for x in f if 'SFLA' in x[0]];B=[x for x in f if 'SFLB' in x[0]];L[d]=[A[0][0] if A else rr[0]['original_filename'],A[0][1] if A else d,B[0][0] if B else '',B[0][1] if B else ''];csv.writer(open(lf,'a',newline='')).writerow([d]+L[d]);break
            except Exception as e: print(d,type(e).__name__)
            time.sleep(3)
    if d not in L: continue
    for n,a,col in ((L[d][0],L[d][1],'16_FLUX_EL'),(L[d][2],L[d][3],'2_FLUX_EL')):
        if not n: continue
        o='sif/npz/%.4f_%s.npz'%(float(w['t_min']),'A' if 'SFLB' not in n else 'B')
        if os.path.exists(o): continue
        for k in range(5):
            if time.time()-t0>545: sys.exit('time, %d done'%len(os.listdir('sif/npz')))
            try:
                q=s.get('https://dataportal.eso.org/dataPortal/file/'+a,timeout=100)
                if q.status_code==200:
                    open('sif/raw_ab/tmp.fits','wb').write(q.content);D=read('sif/raw_ab/tmp.fits')[1][1];np.savez_compressed(o,w=D['1_WAVE'].astype(float).ravel(),f=D[col].astype('f4').ravel(),n=n);os.remove('sif/raw_ab/tmp.fits');print(o,n,'%.0f s'%(time.time()-t0),flush=True);break
            except Exception as e: print(n[:40],type(e).__name__,str(e)[:60])
            time.sleep(3)
print('all',len(os.listdir('sif/npz')))
