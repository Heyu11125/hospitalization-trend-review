"""Optional read-only extraction from local version archives. Writes derived inputs only.
Run with PROJECT and optional CACHE as described in REPRODUCE.md. No network.
"""
import numpy as np, pandas as pd
import sys, csv, io, hashlib, gzip, json, zipfile, re
from pathlib import Path
from bisect import bisect_right
from datetime import date, timedelta
from functools import lru_cache
from collections import defaultdict
HERE=Path(__file__).resolve().parents[1]
P=Path(sys.argv[1]).resolve()
CACHE=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else P/'tmp/nature_work/source'
D=HERE/'data'
V=D/'revision'
V.mkdir(parents=True,exist_ok=True)
O=P/'outputs'
old=O/'IDM_v2_1'
s8=O/'Supplements/S8'
reg=[]
def read(p):
    return pd.read_csv(p,dtype={'region':str},low_memory=False)
def put(df,n):
    df.to_csv(V/(n+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
    print(n,len(df),flush=True)
def register(kind,id,content,url='',h=None):
    b=hashlib.sha256(content).hexdigest()
    assert not h or b==h,(kind,id)
    reg.append(dict(source=kind,version=id,sha256=b,bytes=len(content),url=url))
def tab(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
@lru_cache(maxsize=None)
def day(t,k):
    return (date.fromisoformat(t)+timedelta(days=int(k))).isoformat()
panel=read(D/'panel.csv').sort_values(['sample','week_end','region']).reset_index(drop=True)
ags=(60,90,120,180)
DE=['seen','unseen','later_seen','later_unseen']
def dev():
    path=P/'data/DE/labels.csv'
    register('training','labels40',path.read_bytes())
    g=read(D/'refit/inputs.csv').query("sample=='train'")
    y=read(path).query('D==40')[['week_end','region','X_ref','Z_ref','available_on']]
    t=g.merge(y,on=['week_end','region'],validate='one_to_one').rename(columns={'X_ref':'XR','Z_ref':'ZR'})
    assert len(t)==1068 and t.notna().all().all() and not set(t.region)&{'02','06','09','15'}
    assert t.available_on.max()<read(D/'external/validation.csv').first_release.min()
    put(t.sort_values(['week_end','region']),'de_fit')
    A=O/'E4_E5/US'
    for file in ['observed','releases']:
        k=A/(file+'.csv')
        register('FluSight',file,k.read_bytes(), 'https://github.com/cdcepi/FluSight-forecast-hub')
        src=read(k)
        if file=='releases':
            src=src.loc[src.use_daily.eq(1),['commit','public_day_ET','evidence','url','sha256']]
        put(src,'weekly_'+file)
def heads():
    # Make one dated table per source. Keep the comparison count at the same age as its partner.
    subs=[]
    for r in panel.itertuples():
        q=dict(sample=r.sample,week_end=r.week_end,region=r.region)
        for k in ags:
            for j,side in enumerate(('X','Z')):
                t=day(r.week_end,-7*j)
                q[side+str(k)]=get(r.sample,r.region,t,day(t,k))
        snap='2026-12-17' if r.sample in DE else '2023-02-03' if r.sample=='HHS2022' else '2022-02-25'
        q['snapshot']=snap
        for j,side in enumerate(('X','Z')):
            q[side+'last']=get(r.sample,r.region,day(r.week_end,-7*j),snap)
        subs.append(q)
    pp=pd.DataFrame(subs)
    for side in ['X60','Z60']:
        ok=panel[side].notna()
        assert np.array_equal(pp.loc[ok,side],panel.loc[ok,side]),side
    assert pp[['Xlast','Zlast']].notna().all().all()
    put(pp,'later_readings')
def de_setup():
    de=P/'data/DE'
    a={v['version_date']:v for v in tab(de/'versions.csv') if v['use_in_replay']=='1'}
    b={v['id']:v for v in tab(s8/'sources/downloads.csv')}
    first={v['date']:v['end_of_day_version'] for v in tab(de/'e0/publication_calendar.csv')}
    last={v['date']:v['archive'] for v in tab(s8/'publication_calendar.csv')}
    keys=defaultdict(set)
    def key(cut):
        return ('KIT',first[cut]) if cut in first else ('RKI',last[cut]) if cut in last else None
    for t in sorted(panel.loc[panel['sample'].isin(DE),'week_end'].unique()):
        for s in (t,day(t,-7)):
            for cut in [day(s,v) for v in ags]+['2026-12-17']:
                if key(cut):keys[key(cut)].add(s)
    names={'DE-'+w:f'{i:02d}' for i,w in enumerate('SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH'.split(),1)}
    lookup={}
    for ix,((kind,k),dates) in enumerate(keys.items()):
        if kind=='KIT':
            meta=a[k]
            raw=(de/'rolling-sum'/meta['filename']).read_bytes()
            register(kind,k,raw,meta['url'],meta['checksum'])
        else:
            meta=b[k]
            rawzip=(s8/'archives'/(k+'.zip')).read_bytes()
            assert hashlib.sha256(rawzip).hexdigest()==meta['zip_sha256']
            with zipfile.ZipFile(io.BytesIO(rawzip)) as z:raw=z.read(meta['member'])
            register(kind,k,raw,meta['url'],meta['csv_sha256'])
        for t in dates:
            i=raw.find(b'\n'+t.encode()+b',')
            if i<0:i=raw.find(b'\n"'+t.encode()+b'",')
            assert i>=0,(kind,k,t)
            for line in raw[i+1:i+20000].replace(b'"',b'').splitlines():
                if not line.startswith(t.encode()+b','):break
                if b',00+,' not in line:continue
                v=line.decode().strip().split(',')
                if kind=='KIT':
                    st=names.get(v[1]);count=v[3]
                    if not st:continue
                else:
                    st=v[2];count=v[4]
                    if st=='00':continue
                assert float(count).is_integer() and float(count)>=0
                lookup[(kind,k),st,t]=int(float(count))
            assert all(((kind,k),s,t) in lookup for s in names.values()),(kind,k,t)
        if ix%100==0:print(kind,ix,len(keys),flush=True)
    return lambda s,t,c:lookup.get((key(c),s,t))
def swiss_setup():
    root=old/'sources/CH'
    group=panel.loc[panel['sample']=='CH21all']
    states=sorted(group.region.unique())
    times=tab(old/'inputs/CH21all/versions.csv')
    ages=[1,2,3,4,5,6,7,10,14,21,28,40]
    ds=sorted(set(day(t,-j) for t in group.week_end.unique() for j in range(7)))
    frames={}
    for entry in times+[None]:
        if entry:
            cut=entry['published_on']
            if entry['source_kind']=='daily':
                raw=gzip.decompress((root/'daily'/(entry['distributor']+'.csv.gz')).read_bytes())
            else:
                assert cut=='2021-03-05'
                with zipfile.ZipFile(io.BytesIO(gzip.decompress((root/'2021-03-05_zipcsv.gz').read_bytes()))) as z:
                    raw=z.read('data/COVID19Hosp_geoRegion.csv')
            register('FOPH',cut,raw,entry['url'],entry['sha256'])
        else:
            cut='2022-02-25'
            m=json.loads((root/(cut+'_csv.meta.json')).read_bytes())
            raw=gzip.decompress((root/(cut+'_csv.gz')).read_bytes())
            register('FOPH',cut,raw,m['url'],m['sha256'])
        f=pd.read_csv(io.BytesIO(raw),usecols=['geoRegion','datum','entries','sum7d'])
        m=f[f.geoRegion.isin(states)&f.datum.ge('2020-12-21')]
        v=m.pivot(index='datum',columns='geoRegion',values='entries').reindex(columns=states)
        assert v.index.max()<=cut
        if not len(v):
            frames[cut]=({},{});continue
        v=v.reindex(pd.date_range(v.index.min(),v.index.max()).strftime('%Y-%m-%d'))
        u=v.rolling(7,min_periods=7).sum()
        vv=m.pivot(index='datum',columns='geoRegion',values='sum7d').reindex_like(u)
        common=u.notna()&vv.notna()
        assert np.nansum(abs(u[common]-vv[common]).values)==0
        frames[cut]=({t:row for t,row in zip(v.index,v.to_numpy()) if day(cut,-49)<=t},
                     {t:row for t,row in zip(u.index,u.to_numpy()) if date.fromisoformat(t).weekday()==6})
    dt=sorted(frames)
    def fetch(st,t,cut,weekly=True):
        i=bisect_right(dt,cut)
        if not i or cut>dt[-1] or day(dt[i-1],7)<cut:return None
        if '2022-01-21'<cut<'2022-02-25':return None
        vals=frames[dt[i-1]][int(weekly)].get(t)
        if vals is None or not np.isfinite(vals[states.index(st)]):return None
        return int(vals[states.index(st)])
    collect_daily('CH21all',ds,states,lambda s,t,k:fetch(s,t,day(t,k),False),ages)
    return fetch
daily=[]
def collect_daily(tag,ds,states,fun,ages):
    for t in ds:
        for state in states:
            v={'sample':tag,'region':state,'date':t}
            for k in ages:v['a'+str(k)]=fun(state,t,k)
            daily.append(v)
def hhs_setup(flu=False):
    kind='HHS_flu_2022' if flu else 'HHS2022'
    U=O/'IDM_S13_S20/S20/HHS'
    Q=tab(D/'external/flu_queries.csv' if flu else U/'queries.csv')
    obs=defaultdict(dict)
    for item in Q:
        st=item['query']
        if len(st)!=2:continue
        raw=(CACHE/'HHS_flu'/(st+'.json')).read_bytes() if flu else gzip.decompress((U/(st+'.json.gz')).read_bytes())
        register(kind,st,raw,item['url'],item['sha256' if flu else 'sha256_uncompressed'])
        for val in json.loads(raw)['epidata']:
            assert val['geo_value']==st
            t,cut=[date.fromisoformat(str(val[name])).isoformat() for name in ['time_value','issue']]
            assert cut>=t and cut not in obs[st,t]
            obs[st,t][cut]=None if val['value'] is None else int(val['value'])
    issues={ix:sorted(v) for ix,v in obs.items()}
    def cell(s,t,cut):
        seq=issues.get((s,t),[])
        i=bisect_right(seq,cut)
        return obs[s,t][seq[i-1]] if i and cut<='2023-02-03' else None
    @lru_cache(maxsize=None)
    def count(s,t,cut):
        v=[cell(s,day(t,-j),cut) for j in range(7)]
        return None if None in v else sum(v)
    a=panel[panel['sample']=='HHS2022']
    states=sorted(a.region.unique())
    ds=sorted(set(day(t,-j) for t in a.week_end.unique() for j in range(7)))
    collect_daily(kind,ds,states,lambda s,t,k:cell(s,t,day(t,k)),[1,2,3,4,5,6,7,10,14,21,28,40])
    z=[]
    for t in pd.date_range('2022-01-02','2022-12-25').strftime('%Y-%m-%d'):
        wd=date.fromisoformat(t).weekday()
        for s in states:
            def pair(k):return count(s,t,k),count(s,day(t,-7),k)
            cut=next(day(t,k) for k in range(8) if None not in pair(day(t,k)))
            d=dict(region=s,end=t,wd=wd,week_end=day(t,6-wd),first_release=cut,XR=count(s,t,day(t,40)),ZR=count(s,day(t,-7),day(t,33)))
            for k in (range(8) if wd==6 else [0,3]):
                d['X'+str(k)],d['Z'+str(k)]=pair(day(cut,k))
            z.append(d)
    g=pd.DataFrame(z)
    base=read(D/'external/flu_panel.csv') if flu else a
    base=base.sort_values(['week_end','region'])
    v=g[g.wd==6]
    for name in base.columns:
        if name in g:assert np.array_equal(v[name],base[name]),(name,kind)
    if flu:
        put(v.drop(columns=['end','wd']),'flu_daily')
        put(g.loc[g.end.gt('2022-01-02'),['region','end','wd','week_end','first_release','X0','Z0','X3','Z3','XR','ZR']],'flu_endings')
    else:
        w=read(D/'week_endings.csv').query("sample=='HHS2022'").sort_values(['end','region'])
        for col,nm in zip(['end','region','first_release','week_end','x','z','xb','zb','xr','zr'],['end','region','first_release','week_end','X0','Z0','X3','Z3','XR','ZR']):
            assert np.array_equal(w[col],g.iloc[50:][nm]),col
    return count
def get(k,s,t,c):
    return (de if k in DE else us if k=='HHS2022' else ch)(s,t,c)
if __name__=='__main__':
    dev()
    us=hhs_setup()
    hhs_setup(True)
    de=de_setup()
    ch=swiss_setup()
    heads()
    put(pd.DataFrame(daily),'admission_dates')
    put(pd.DataFrame(reg),'revision_sources')
