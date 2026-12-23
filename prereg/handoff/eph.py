# low precision Keplerian positions (Standish mean elements), enough for 0.1 km/s and 0.5 deg
import numpy as np
EL={'venus':((.72333566,.00677672,3.39467605,181.97909950,131.60246718,76.67984255),(.0000039,-.00004107,-.0007889,58517.81538729,.00268329,-.27769418)),'earth':((1.00000261,.01671123,-.00001531,100.46457166,102.93768193,0.),(.00000562,-.00004392,-.01294668,35999.37244981,.32327364,0.))}
def pos(b,mjd):
    T=(mjd-51544.5)/36525;a,e,i,L,w,O=[x+y*T for x,y in zip(*EL[b])];M=np.radians((L-w+180)%360-180);E=M
    for _ in range(30): E=M+e*np.sin(E)
    x=a*(np.cos(E)-e);y=a*np.sqrt(1-e*e)*np.sin(E);w_,O,i=np.radians([w-O,O,i]);c,s=np.cos,np.sin
    return np.array([(c(w_)*c(O)-s(w_)*s(O)*c(i))*x+(-s(w_)*c(O)-c(w_)*s(O)*c(i))*y,(c(w_)*s(O)+s(w_)*c(O)*c(i))*x+(-s(w_)*s(O)+c(w_)*c(O)*c(i))*y,s(w_)*s(i)*x+c(w_)*s(i)*y])
def info(m):
    d=.02;AU=1.495978707e8/86400;f=lambda t:(np.linalg.norm(pos('venus',t)),np.linalg.norm(pos('venus',t)-pos('earth',t)),np.linalg.norm(pos('earth',t)));a,b=f(m-d),f(m+d);r=[(y-x)/(2*d)*AU for x,y in zip(a,b)];R,D,E=f(m);ph=np.degrees(np.arccos((R*R+D*D-E*E)/(2*R*D)))
    return dict(phase=ph,vven=r[0]+r[1],vsky=r[2],delta=r[2]-r[0]-r[1],diam=16.9/D)
if __name__=='__main__':
    for m in (58363.98,54877.9,55611.8,56696.7,56764.7,57108.8,57407.8): print(m,{k:round(float(v),1) for k,v in info(m).items()})
