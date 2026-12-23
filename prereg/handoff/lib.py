import numpy as np,re
def cards(b,o):
    H=[]
    while 1:
        blk=b[o:o+2880];o+=2880
        for i in range(0,2880,80):
            c=blk[i:i+80].decode('latin1');H.append(c)
            if c.startswith('END     '): return H,o
        if len(blk)<2880: raise ValueError('eof')
def val(c):
    v=c[10:].split(' /')[0].strip();return v.strip("' ") if v.startswith("'") else v
def read(fn):
    b=open(fn,'rb').read();o=0;out=[]
    while o<len(b):
        H,o=cards(b,o);D={c[:8].strip():val(c) for c in H if c[8]=='='}
        n=int(D.get('NAXIS',0));sz=abs(int(D['BITPIX']))//8
        for k in range(1,n+1): sz*=int(D['NAXIS%d'%k])
        if n==0: sz=0
        sz+=int(D.get('PCOUNT',0));d=b[o:o+sz]
        if D.get('XTENSION','').startswith('BINTABLE'):
            T=[];
            for k in range(1,int(D['TFIELDS'])+1):
                m=re.match(r'(\d*)([A-Z])',D['TFORM%d'%k]);r=int(m[1] or 1);t={'D':'>f8','E':'>f4','J':'>i4','I':'>i2','K':'>i8','B':'u1','L':'S1','A':'S%d'%r,'X':'u1'}[m[2]]
                T.append((str(k)+'_'+D.get('TTYPE%d'%k,'c'),t,() if m[2]=='A' or r==1 else (r,)))
            d=np.frombuffer(d,dtype=T,count=int(D['NAXIS2']))
        out.append((D,d,H));o+=(sz+2879)//2880*2880
    return out
