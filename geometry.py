"""Surface projection and local re-fit from the Yunbing Mountain experiment.

The equations below come from projectyb.py, finalizegeo.py, shado.py, shfit.py
and shadowline.py. Data loading is adapted to the reduced regional windows.
The longitude/latitude in the old regional fit are not a global search seed.
"""
from pathlib import Path
import numpy as np
from math import cos, sin, sqrt, atan2
from scipy.ndimage import map_coordinates as interp, gaussian_filter, gaussian_filter1d
from scipy.optimize import least_squares
from PIL import Image

ROOT=Path(__file__).resolve().parent
inputs=np.load(ROOT/'terrain.npz',allow_pickle=False)
with Image.open(ROOT/'screenshot.png') as screenshot:
    if screenshot.size != (1279,951):
        raise ValueError("Use the original 1279 x 951 PNG")
    rawim=np.asarray(screenshot.convert('RGB'),dtype=float)
# Restore only the slices used by the historic pixel-to-terrain equations.
# Out-of-coverage samples must fail, not extrapolate into a different location.
big=np.full((3600,7200),np.nan,np.float32)
big[2030:3240,2890:4650]=inputs['ridge_dem']
cp=big[:,3600:]
sr=np.full((3601,3601),np.nan)
sr[2670:3140,560:1060]=inputs['local_srtm']
D=np.pi/180
cen=[642.,477.]
x0=112.22385
y0=25.19345
ex=100805
ny=110790
P=inputs['near_sites']
T=np.column_stack([np.arange(8),inputs['near_pixels']])
C=inputs['recorded_camera']
def xy(lon,lat,z):
 import math
 n=2**z
 return (lon+180)/360*n,(1-math.asinh(math.tan(math.radians(lat)))/math.pi)*n/2

def toxy(lon,lat,z,w,h,lx,ly):
 xc,yc=xy(lon,lat,z);xp,yp=xy(lx,ly,z)
 return xp*256-round(xc*256-w/2),yp*256-round(yc*256-h/2)

def height(lo,la,grid=cp):
 a,b=np.broadcast_arrays(lo,la)
 return interp(grid,np.array([(26.-b.flatten())*3600,(a.flatten()-112.)*3600]),order=1,mode='nearest').reshape(a.shape)

def geo(x,y):
 return x0+x/ex,y0+y/ny

def coord(lon,lat):
 return (lon-x0)*ex,(lat-y0)*ny

def ecef(lon,lat,alt):
 a=6378137.;e2=6.69437999014e-3
 t=lat*D;l=lon*D
 r=a/np.sqrt(1.-e2*np.sin(t)**2)
 return (r+alt)*np.cos(t)*np.cos(l),(r+alt)*np.cos(t)*np.sin(l),(r*(1-e2)+alt)*np.sin(t)

def enu(lon,lat,alt,cam):
 a,b=geo(cam[0],cam[1]);z=cam[2]
 x,y,w=ecef(lon,lat,alt);x1,y1,w1=ecef(a,b,z)
 dx=x-x1;dy=y-y1;dz=w-w1
 e=-sin(a*D)*dx+cos(a*D)*dy
 n=-cos(a*D)*sin(b*D)*dx-sin(a*D)*sin(b*D)*dy+cos(b*D)*dz
 t=cos(a*D)*cos(b*D)*dx+sin(a*D)*cos(b*D)*dy+sin(b*D)*dz
 return e,n,t+.13*(e*e+n*n)/12742000

def proj(lon,lat,alt,c):
 x,y,z=enu(lon,lat,alt,c)
 az,el,roll=np.array(c[3:6])*D;f=c[6]
 right=cos(az)*x-sin(az)*y
 forward=sin(az)*x+cos(az)*y
 depth=forward*cos(el)+z*sin(el)
 up=-forward*sin(el)+z*cos(el)
 u=cen[0]+f*(right*cos(roll)+up*sin(roll))/depth
 v=cen[1]+f*(right*sin(roll)-up*cos(roll))/depth
 return np.asarray([u,v,depth]).T

def ray(u,v,c):
 az,el,roll=np.array(c[3:6])*D;f=c[6]
 x=u-cen[0];y=v-cen[1]
 right=x*cos(roll)+y*sin(roll)
 up=x*sin(roll)-y*cos(roll)
 forward=f*cos(el)-up*sin(el)
 z=f*sin(el)+up*cos(el)
 return (az+np.arctan2(right,forward))/D,np.arctan2(z,np.hypot(right,forward))/D

def demq(lon,lat,bgrid=big):
 return interp(bgrid,[(26-lat)*3600,(lon-111)*3600],order=1,mode='nearest')

def profile(c,azi,dist,grid=big):
 x,y=geo(*c[:2]);z=c[2]
 h=azi[:,None]*D
 # solve geodesic to order 2 observer (m) and recover tangent height
 dx=np.sin(h)*dist;dy=np.cos(h)*dist
 at=y*D;R=6378137;ee=.00669438;N=R/sqrt(1-ee*sin(at)**2);M=N*(1-ee)/(1-ee*sin(at)**2)
 x1=x+dx/((N+z)*D*cos(at))*(1.+np.tan(at)*dy/N)
 y1=y+(dy-(dx**2)*np.tan(at)/(2*N))/((M+z)*D)
 v=demq(x1,y1,grid)
 ang=(v-z)/dist-.87*dist/(2*N)
 k=np.argmax(ang,axis=1)
 ix=(np.arange(len(k)),k)
 return np.column_stack((x1[ix],y1[ix],v[ix],dist[k],ang[ix]))

def getsky(c,mode=0,n=1,grid=big):
 if mode==0:
  return profile(c,np.arange(270.,304.,.017*n),np.arange(5500.,36000.,17.*n),grid)
 if mode==1:
  return profile(c,np.arange(295.,335.,.024*n),np.arange(650.,3600.,8.*n),grid)
 if mode==2:
  return profile(c,np.arange(266.,340.,.04*n),np.arange(200.,3000.,6.*n),grid)

def wrap(sky,c):
 u,v=proj(*sky[:,:3].T,c)[:,:2].T
 return u,v

def yof(sky,c,xx):
 u,v=wrap(sky,c)
 return np.interp(xx,u,v)

def camera_pose(t=T,pp=P,b0=None,spec=True,more=False,n=1,lp=0.,manual=False):
 if b0 is None:b0=np.array([88.53,-62.77,1128.,301.978,-1.48,-.618,1047.9,80.,95.])
 lo,la,zcp,zsr=pp.T
 near=(np.arange(len(lo))<8)
 heights=np.where(near,.7*zcp+.3*zsr,.55*zcp+.45*zsr)
 xs=np.arange(85,593,6)
 ys=gaussian_filter1d(inputs['image_peaks'],.95)[xs]
 for i in range(n):
  if spec:
   sky=getsky(b0,n=1.3);sky1=getsky(b0,mode=1,n=1.4)
  def fun(c,report=False):
   h=np.where(near,c[7],c[8])
   b=proj(lo,la,heights,c);a=proj(lo,la,heights+h,c)
   dx=(a[:,0]+b[:,0])*.5-t[:,1];dy=b[:,1]-t[:,2];dt=a[:,1]-t[:,3]
   ht=(b[:,1]-a[:,1]-(t[:,2]-t[:,3]))
   sxm=np.where(near,4.5,14.)
   sxm[6]=13.
   xsig=np.sqrt((sxm*c[6]/b[:,2])**2+.85**2)
   vx=dx/xsig
   ysig=np.sqrt((c[6]*9./b[:,2])**2+1.5**2)
   vy=dy/ysig
   vy[t[:,2]==0]=0.
   vh=ht/np.where(near,2.8,1.7)
   vh[t[:,2]==0]=dt[t[:,2]==0]/7.
   vh[2]=min(1.2,vh[2])
   zz=np.r_[vx,vy,vh]
   x,y=geo(*c[:2]);z0=(height(x,y)+height(x,y,sr))/2.
   rollPrior=(c[4]*.36+.07)
   reg=np.array([(c[2]-z0-1.)/11.,(c[7]-80.)/4.,(c[8]-95.)/10.,(c[5]-rollPrior)/.29,(c[6]-1038)/40.,(c[4]+1.8)/.75])
   # weak location prior from the curve of the road
   xx,yy=toxy(112.22455,25.19333,18,1150,1050,x,y)
   rx=np.interp(yy,[530,550,570,595,625,655,690,717,743,752],[730,666,647,637,622,616,616,605,584,565])
   dxb=(xx-rx)*.54
   reg=np.r_[reg,dxb/9.,(yy-642.)/150.]
   if spec:
    dv=yof(sky,c,xs)-ys
    reg=np.r_[reg,dv[::2]/2.35]
    un=np.array([495,529,565,594,623,658,682,708,750,768,798,813,848,872,901,954,973,1014,1053,1103,1154,1174])
    vn=np.array([498,475,470,455,447,431,423,415,402,397,385,376,355,361,355,351,356,376,382,386,391,402])
    d1=yof(sky1,c,un)-vn
    reg=np.r_[reg,d1/10.]
   if report:
    print('pose',np.round(c,4),'loc',round(x,7),round(y,7),'ground',z0,'roadshift',round(dxb,2),'moon',np.round(ray(246.6,207.4,c),2))
    if spec:print('far sky rmse',round(float(np.mean(dv*dv)**.5),2),'mean',round(float(np.mean(dv)),2),'near',np.round(d1,1))
    print('predicted x y base y hub, diffs, real distance')
    print(np.round(np.column_stack([t[:,1],b[:,0],b[:,1],a[:,1],dx,dy,dt,b[:,2]]),1))
   return np.r_[zz,reg]
  sol=least_squares(fun,b0,loss='soft_l1',f_scale=1.5,x_scale='jac')
  b0=sol.x
 if more:fun(b0,True)
 return b0

def skyobs():
 # shadow edge from local luminance
 G=gaussian_filter(rawim[:,:,1],2)
 seed=np.array([[10,574],[50,562],[120,559],[165,567],[210,581],[235,594],[307,595],[340,620],[405,623],[488,626],[532,633],[562,637],[617,668],[660,674],[710,682],[780,695],[834,708],[920,758],[1015,775],[1060,786],[1120,813],[1260,850]])
 x=np.arange(15.,1275,5.)
 y0=np.interp(x,*seed.T)
 y=np.arange(537,871)
 u=G[np.ix_(y,x.astype(int))]
 v=gaussian_filter(u,(1.6,1.0))
 cut=y[(v-np.mean(np.vstack([v[0],v[-1]]),axis=0)<0).argmax(axis=0)]
 # find strongest drop within 27px of expected edge
 sc=-(v[6:]-v[:-6])-.038*(y[3:-3,None]-y0[None,:])**2
 peak=np.argmax(sc,axis=0)
 yf=y[peak]+3
 return x,yf

class Surface:
 def __init__(self,gamma=.65,smooth=2):
  lon0,lat0=geo(0,0)
  gx=np.arange(int((lon0-112.)*3600)-85,int((lon0-112.)*3600)+85)
  gy=np.arange(int((26-lat0)*3600)-85,int((26-lat0)*3600)+85)
  self.grid=gamma*cp[np.ix_(gy,gx)]+(1.-gamma)*sr[np.ix_(gy,gx)]
  self.x0,self.y0=coord(112.+gx[0]/3600,26.-gy[0]/3600)
  self.dx=ex/3600
  self.dy=-ny/3600
  self.smooth=smooth
  if smooth>1:
   import scipy.ndimage as ndi
   self.grid=ndi.spline_filter(self.grid,order=smooth)
 def __call__(self,x,y):
  X,Y=np.broadcast_arrays(x,y)
  return interp(self.grid,np.stack(((Y-self.y0)/self.dy,(X-self.x0)/self.dx)),order=self.smooth,prefilter=False,mode='nearest')

def hit(x,y,c,fn,ds=None):
 if ds is None:ds=np.arange(80.,680.,3.)
 hd,el=ray(x,y,c);ca=np.cos(hd*D);sa=np.sin(hd*D)
 e=c[0]+sa[:,None]*ds;n=c[1]+ca[:,None]*ds
 z=fn(e,n)
 los=c[2]+np.tan(D*el)[:,None]*ds
 diff=los-z
 nearest=diff.argmin(axis=1)
 exists=diff.min(axis=1)<0
 j=np.where(exists,(diff<=0).argmax(axis=1),nearest)
 idx=np.arange(len(x))
 step=diff[idx,j]/np.maximum(.02,diff[idx,np.maximum(j-1,0)]-diff[idx,j])
 d=np.where(exists,ds[j]+np.clip(step,-1.,0.)*(ds[1]-ds[0]),ds[j])
 return np.array([c[0]+d*sa,c[1]+d*ca,c[2]+np.tan(el*D)*d,d,exists,diff.min(axis=1)]).T

def sunrise(pts,az,fn,step=5,minimum=50,maximum=1150):
 dd=np.arange(minimum,maximum,step,dtype=float)
 u=pts[:,0,None]+dd*np.sin(az*D);v=pts[:,1,None]+dd*np.cos(az*D)
 zz=fn(u,v)
 me=(zz-pts[:,2,None])/dd
 j=me.argmax(axis=1)
 return np.degrees(np.arctan(me.max(axis=1))),dd[j]

def shadowangles(c,g,smooth=3,st=.25,ds=3):
 x,y=skyobs();gfn=Surface(g,smooth);p=hit(x,y,c,gfn)
 azs=np.arange(85.,158.,st);sub=np.arange(0,len(x),ds)
 # field around x350-600 can be obscured by small road cutting, but retained for robustness
 v=np.array([sunrise(p[sub],az,gfn,step=6)[0] for az in azs])
 alt=np.median(v,axis=1);mad=np.median(abs(v-alt[:,None]),axis=1)
 sd=np.std(v,axis=1)
 hm=np.mean(v,axis=1)
 k=sd.argmin()
 return (azs,alt,sd,mad,hm,v)

def projectSun(aa,hh,c=C):
 a=aa*D;h=hh*D;az,el,roll=c[3:6]*D
 def projunit(x,y,z):
  rv=cos(az)*x-sin(az)*y
  t=sin(az)*x+cos(az)*y
  d=t*cos(el)+z*sin(el)
  u=z*cos(el)-t*sin(el)
  px=cen[0]+c[6]*(rv*cos(roll)+u*sin(roll))/d
  py=cen[1]+c[6]*(rv*sin(roll)-u*cos(roll))/d
  return px,py
 return projunit(np.sin(a)*np.cos(h),np.cos(a)*np.cos(h),np.sin(h))
