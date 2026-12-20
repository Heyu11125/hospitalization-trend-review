"""Optional project check: recover official adjusted values from 303 dated RKI ZIPs."""
from pathlib import Path
import zipfile,json,hashlib,pandas as pd,io,csv,sys
from datetime import timedelta,date
from collections import defaultdict
root=Path(__file__).resolve().parents[1]
source=Path(sys.argv[1]).resolve()/'outputs'
read=lambda p:pd.read_csv(p,dtype={'region':str})
q=read(source/'IDM_S13_S20/S14/rki_asof.csv')
z=source/'Supplements/S8'
idx=pd.read_csv(z/'sources/downloads.csv').set_index('id')
assert len(q)==6208 and q.archive.nunique()==303
log=[]
for tag,g in q.groupby('archive'):
    path=z/'archives'/(tag+'.zip')
    checksum=hashlib.sha256(path.read_bytes()).hexdigest()
    assert checksum==idx.at[tag,'zip_sha256']
    targets={t for t in g.week_end}
    targets|={(date.fromisoformat(t)-timedelta(days=7)).isoformat() for t in targets}
    estimates={}
    with zipfile.ZipFile(path) as f:
        name=next(n for n in f.namelist() if n.endswith('adjustierte-COVID-19-Hospitalisierungen.csv'))
        with f.open(name) as b, io.TextIOWrapper(b,encoding='utf-8-sig') as stream:
            reader=csv.reader(stream)
            head=next(reader)
            col=head.index('PS_adjustierte_7T_Hospitalisierung_Faelle')
            for r in reader:
                # Dates restart for each state in the adjusted file.
                if r[0] in targets and r[3]=='00+' and int(r[2])>0:
                    key=(r[2].zfill(2),r[0]);assert key not in estimates
                    estimates[key]=float(r[col]) if r[col] not in ['','NA','NaN'] else None
    for a in g.itertuples():
        for dt,v in [(a.week_end,a.officialX),((date.fromisoformat(a.week_end)-timedelta(days=7)).isoformat(),a.officialZ)]:
            key=(a.region,dt)
            value=estimates.get(key)
            if value is None:assert pd.isna(v),(tag,key,v)
            else:assert v==value,(tag,key,v,value)
    log.append(dict(archive=tag,url=idx.at[tag,'url'],sha256=checksum,member=name,rows=len(g)))
folder=root/'data/external'
q.to_csv(folder/'official.csv',index=False,lineterminator='\n')
pd.DataFrame(log).to_csv(folder/'official_versions.csv',index=False,lineterminator='\n')
print('Official inputs re-read',len(q),'pairs in',len(log),'archives.')
