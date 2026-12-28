#!/usr/bin/env python3
"""Read-only temporal check: NDFD MinT WMO records around an overnight update."""
from datetime import datetime,timezone,timedelta
import tempfile, os
from pathlib import Path
from eccodes import codes_grib_new_from_file,codes_get,codes_release
import grib2io
from build_history import s3,NDFD_BUCKET,ndfd_grib_before,iso,GEOMETRY
import json

def inspect(day, stamp):
 key=f"wmo/mint/{day[:4]}/{day[4:6]}/{day[6:8]}/YHUZ98_KWBN_{stamp}"
 try:
  obj=s3.get_object(Bucket=NDFD_BUCKET,Key=key)
  raw=obj['Body'].read()
 except Exception as e:
  print("FETCH_ERROR",stamp,str(e),flush=True);return
 fd,path=tempfile.mkstemp(suffix=".grib2");os.close(fd);Path(path).write_bytes(raw)
 try:
  fields=[]
  with open(path,'rb') as fh,grib2io.open(path) as messages:
   for idx,msg in enumerate(messages):
    gid=codes_grib_new_from_file(fh)
    if gid is None:break
    try:
     m={}
     for k in ('shortName','name','stepRange','dataDate','dataTime','validityDate','validityTime','startStep','endStep','stepType'):
      try:m[k]=str(codes_get(gid,k))
      except Exception:pass
     fields.append(m)
    finally:codes_release(gid)
  print("ARCHIVED",stamp,"messages",len(fields),"first",fields[:6],flush=True)
  matching=[(i,m) for i,m in enumerate(fields) if m.get('validityDate')==day and m.get('validityTime') in ('1200','1200.0','12','1200')]
  print("SAME_DAY_VALID_12Z",stamp,"count",len(matching),"examples",matching[:5],flush=True)
 except Exception as e:print("INSPECT_ERROR",stamp,repr(e),flush=True)
 finally:Path(path).unlink(missing_ok=True)

for day in ('20261227','20261115'):
 for stamp in (day+'0546',day+'0606',day+'0646',day+'0716',day+'0846'):
  inspect(day,stamp)
 previous=(datetime.strptime(day,'%Y%m%d')-timedelta(days=1)).strftime('%Y%m%d')
 inspect(previous,previous+'2346')

# Verify the production selector retrieves the true 05:46Z field,
# not the older 23:46Z product for a -6h MinT snapshot.
from build_history import decode_grib_file
for day in ('20261227','20261115'):
 valid=datetime.strptime(day+'1200','%Y%m%d%H%M').replace(tzinfo=timezone.utc)
 cutoff=valid-timedelta(hours=6)
 key=f"wmo/mint/{day[:4]}/{day[4:6]}/{day[6:8]}/YHUZ98_KWBN_{day}0546"
 raw=s3.get_object(Bucket=NDFD_BUCKET,Key=key)['Body'].read()
 selected=decode_grib_file(raw,valid,'tmin')
 print('ACCEPTED_POST_FIX',day,len(selected),
       [(x[3].get('validityTime'),x[3].get('stepRange'),
         x[3].get('ndfdReferenceWindowMismatch')) for x in selected],flush=True)
 assert selected, 'Valid 05:46Z NDFD MinT was incorrectly rejected'
 assert selected[0][3].get('ndfdReferenceWindowMismatch')

# Spatially compare the actual successive published same-morning grids.
# Results are real decoded NOAA values, not manipulated temperatures.
from build_history import grid_values
spots=[
 {"name":"KMOB","lat":30.691417,"lon":-88.242833},
 {"name":"Evergreen","lat":31.4335,"lon":-86.9569},
 {"name":"Butler","lat":32.0896,"lon":-88.2217},
 {"name":"Pensacola","lat":30.4213,"lon":-87.2169},
]
for day in ("20261227","20261115"):
 valid=datetime.strptime(day+"1200","%Y%m%d%H%M").replace(tzinfo=timezone.utc)
 previous=(valid-timedelta(days=1)).strftime("%Y%m%d")
 stamp_list=[previous+"2346",day+"0546",day+"0606",day+"0646",day+"0716",day+"0846"]
 print("PUBLISH_TIMELINE",day,"same-valid MinT 12Z",flush=True)
 old=None
 for stamp in stamp_list:
  key=f"wmo/mint/{stamp[:4]}/{stamp[4:6]}/{stamp[6:8]}/YHUZ98_KWBN_{stamp}"
  try:raw=s3.get_object(Bucket=NDFD_BUCKET,Key=key)["Body"].read()
  except Exception as e:
   print("PUBLISH_MISSING",stamp,repr(e),flush=True);continue
  selected=decode_grib_file(raw,valid,"tmin")
  if not selected:
   print("PUBLISH_REJECTED",stamp,flush=True);continue
  grid=selected[0]
  temps=grid_values(grid,spots,max_nearest_distance=.065)
  fmt={p["name"]:v for p,v in zip(spots,temps)}
  delta={p["name"]:(round(v-old[i],1) if old is not None and v is not None and old[i] is not None else None) for i,(p,v) in enumerate(zip(spots,temps))}
  issued=datetime.strptime(stamp,"%Y%m%d%H%M").replace(tzinfo=timezone.utc)
  print("PUBLISH_GRIDS",stamp,"hours_before_valid",round((valid-issued).total_seconds()/3600,2),
        "temperatures",fmt,"change_vs_prior",delta,
        "gribCycle",grid[3].get("dataTime"),flush=True)
  old=temps
