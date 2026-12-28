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
