"""From atime.py. The original sky calculations are preserved. Only imports, kernel location, and writing of intermediates have been adapted."""
import numpy as np
import datetime
from skyfield.api import load, load_file, wgs84

def prepare(kernel_file):
 global ker, observer, sun, moon
 ker=load_file(str(kernel_file))
 site=wgs84.latlon(25.19282,112.22475,elevation_m=1130.)
 observer=ker['earth']+site
 sun=ker['sun']
 moon=ker['moon']

ts=load.timescale(builtin=True)
tz=datetime.timezone(datetime.timedelta(hours=8))
tref=datetime.datetime(2015,1,1,tzinfo=tz)
t0=ts.from_datetime(tref)
def dtsec(s):return tref+datetime.timedelta(seconds=float(s))
def secs(d):
 if type(d) is str:d=datetime.datetime.fromisoformat(d)
 if d.tzinfo is None:d=d.replace(tzinfo=tz)
 return (d-tref).total_seconds()
def azh(a,temp=4.,pressure=887.):
 alt,az,di=a.altaz(temperature_C=temp,pressure_mbar=pressure)
 return az.degrees,alt.degrees,di.km
def skytime(s):
 s=np.asarray(s)
 # Elapsed UT seconds from the civil clock omit two leap seconds in 2015-2026.
 drift=(s>=secs("2015-07-01T08:00")).astype(float)+(s>=secs("2017-01-01T08:00")).astype(float)
 return t0+(s+drift)/86400.
def obs(s,temp=4.,pressure=887.,full=True):
 t=skytime(s)
 pos=observer.at(t)
 m=pos.observe(moon).apparent()
 ma,mh,di=azh(m,temp,pressure)
 if not full:return ma,mh
 su=pos.observe(sun).apparent();sa,sh,sdi=azh(su,temp,pressure)
 phase=m.fraction_illuminated(sun)
 size=2*np.degrees(np.arcsin(1737.4/di))*3600.
 da=np.radians(sa-ma);hs=np.radians(sh);hm=np.radians(mh)
 pa=np.degrees(np.arctan2(np.cos(hs)*np.sin(da),np.sin(hs)*np.cos(hm)-np.cos(hs)*np.sin(hm)*np.cos(da)))
 return ma,mh,sa,sh,phase,size,pa
def moonpass(s,tgt=12.43):
 t=np.asarray(s,dtype=float).copy()
 for _ in range(4):
  ma,mh=obs(t,full=False)
  k=(mh-tgt)/.00357;t+=k
 return t
def scan():
 # 30-minute samples, all 24 hours, then refine descending crossings
 tend=secs('2026-12-15T20:00')
 sec=np.arange(0,tend,1800.)
 amd=[];hmd=[]
 for i in range(0,len(sec),4500):
  a,h=obs(sec[i:i+4500],full=False)
  amd.append(a);hmd.append(h)
 ma=np.concatenate(amd);mh=np.concatenate(hmd)
 ix=np.where((mh[:-1]>=12.43)&(mh[1:]<12.43))[0]
 sclose=sec[ix]+1800.*(mh[ix]-12.43)/(mh[ix]-mh[ix+1])
 sh=moonpass(sclose)
 a=np.column_stack((sh,*obs(sh)))
 print('count',len(a),'daylight',sum(a[:,4]>0),'Max residual',np.max(np.abs(a[:,2]-12.43)))
 return a
