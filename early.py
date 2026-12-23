"""定位阶段用过的粗查。只选了部分月份，不能据此确定拍摄日。"""
import ephem, datetime, math
D=math.degrees
def candidates(y0=2015,y1=2027,alt=12.47):
 ob=ephem.Observer();ob.lat='25.19288';ob.lon='112.22475';ob.elevation=1130;ob.pressure=890;ob.horizon=str(alt)
 m=ephem.Moon();s=ephem.Sun();out=[]
 d=datetime.date(y0,1,1)
 while d<datetime.date(y1,1,1):
  if d.month not in (4,5,6,7,8,9):
   ob.date=d.isoformat().replace('-','/')+' 04:00'
   ob.date=ob.previous_setting(m,use_center=True)
   s.compute(ob);m.compute(ob)
   az=D(float(m.az));sa=D(float(s.az));sh=D(float(s.alt))
   if 270.<az<292 and 3<sh<33:
    t=ob.date.datetime()+datetime.timedelta(hours=8)
    out.append([str(t.date()),str(t.time())[:8],az,m.phase,m.size,sa,sh])
  d+=datetime.timedelta(days=1)
 return out
if __name__=='__main__':
 for row in sorted(candidates(),key=lambda r:abs(r[2]-281.54))[:25]: print('%s %s %.2f %.1f size=%4d sun=%.1f alt=%.1f'%tuple(row))
