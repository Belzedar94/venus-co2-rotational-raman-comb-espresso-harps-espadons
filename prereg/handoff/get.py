import csv,requests,os,time,hashlib,json,concurrent.futures as cf
S=requests.Session();S.headers['User-Agent']='research-client/1.0';t0=time.time();R=list(csv.DictReader(open('sif/esp.csv')))
def go(r):
    o='sif/raw/%s.fits'%r['dp_id'].replace(':','_')
    if os.path.exists(o): return 'have'
    if time.time()-t0>430: return 'late'
    q=S.get('https://dataportal.eso.org/dataPortal/file/'+r['dp_id'],timeout=120)
    if q.status_code!=200: return str(q.status_code)
    open(o+'.p','wb').write(q.content);os.replace(o+'.p',o);return r['target_name']+' %d'%(len(q.content)//1000000)
with cf.ThreadPoolExecutor(2) as ex: print(list(ex.map(go,R)),'%.0f s'%(time.time()-t0))
