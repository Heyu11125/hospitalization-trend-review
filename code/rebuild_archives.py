"""Optional. Reconstruct the analysis panel from the project's local, dated archives.
Usage: python code/rebuild_archives.py PATH_TO_ORIGINAL_PROJECT
No network calls. Original archives, calendars and comparison targets are read only.
"""
from pathlib import Path
from collections import defaultdict
from bisect import bisect_right
from datetime import date, timedelta
import csv, gzip, hashlib, io, json, sys, zipfile, re
from functools import lru_cache
import pandas as pd
import numpy as np

assert __debug__
BASE = Path(__file__).resolve().parents[1]
ROOT = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else BASE.parents[1]
A = ROOT/'outputs/IDM_v2_1'
B = ROOT/'outputs/IDM_S13_S20'
C = ROOT/'outputs/Supplements/S8'
D = ROOT/'data/DE'
OUT = BASE/'data'
OUT.mkdir(exist_ok=True)
def tab(p):
    with open(p,encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def write(p, rows):
    with open(p,'w',encoding='utf8',newline='') as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def sha(b): return hashlib.sha256(b).hexdigest()
@lru_cache(maxsize=None)
def day(t,i=0):return (date.fromisoformat(t)+timedelta(days=i)).isoformat()
def ymd(k):
    k=str(k)
    return k[:4]+'-'+k[4:6]+'-'+k[6:]
meta=[]
def verify(origin,key,url,raw,digest,asof=''):
    assert sha(raw)==digest, (origin,key)
    meta.append(dict(archive=origin,id=key,release=asof,url=url,sha256=digest,bytes=len(raw)))

# Daily values by date of admission and date of issue in the US mirror.
def us():
    u=B/'S20/HHS'
    rows=defaultdict(dict)
    n=0
    for rec in tab(u/'queries.csv'):
        state=rec['query']
        if len(state)!=2:continue
        raw=gzip.decompress((u/(state+'.json.gz')).read_bytes())
        verify('HHS',state,rec['url'],raw,rec['sha256_uncompressed'])
        for item in json.loads(raw)['epidata']:
            assert item['source']=='hhs' and item['signal']=='confirmed_admissions_covid_1d'
            assert item['geo_value']==state
            t,q=ymd(item['time_value']),ymd(item['issue'])
            assert q>=t and q not in rows[state,t]
            v=item['value']
            assert v is None or int(v)==v>=0
            rows[state,t][q]=None if v is None else int(v)
            n+=1
    assert n==73203
    its={k:sorted(v) for k,v in rows.items()}
    def one(s,t,cut):
        seq=its[s,t]
        i=bisect_right(seq,cut)
        return rows[s,t][seq[i-1]] if i else None
    def read(s,t,cut):
        if cut>'2023-02-03':return None
        ar=[one(s,day(t,-j),cut) for j in range(7)]
        return None if None in ar else sum(ar)
    print('HHS issued observations',n,flush=True)
    return read

def swiss():
    root=A/'sources/CH'
    frames={}
    tested=0
    for rec in tab(A/'inputs/CH21all/versions.csv'):
        key=rec['distributor']
        cut=rec['published_on']
        if rec['source_kind']=='daily':
            raw=gzip.decompress((root/'daily'/(key+'.csv.gz')).read_bytes())
        else:
            assert cut=='2021-03-05'
            comp=gzip.decompress((root/'2021-03-05_zipcsv.gz').read_bytes())
            with zipfile.ZipFile(io.BytesIO(comp)) as arch:raw=arch.read('data/COVID19Hosp_geoRegion.csv')
        verify('FOPH',key,rec['url'],raw,rec['sha256'],cut)
        table=pd.read_csv(io.BytesIO(raw),usecols=['geoRegion','datum','entries','sum7d','type','datum_unit'],
                          dtype={'geoRegion':str,'datum':str})
        assert table.type.eq('COVID19Hosp').all() and table.datum_unit.eq('day').all()
        cols=table.loc[table.datum.ge(day(cut,-68)) & table.geoRegion.isin(ch_states)]
        assert not cols.duplicated(['geoRegion','datum']).any()
        x=cols.pivot(index='datum',columns='geoRegion',values='entries').sort_index()
        assert x.index[-1]<=cut and x.shape[1]==26
        x=x.reindex(pd.date_range(x.index[0],x.index[-1]).strftime('%Y-%m-%d')).rolling(7,min_periods=7).sum()
        y=cols.pivot(index='datum',columns='geoRegion',values='sum7d').reindex_like(x)
        chk=x.notna()&y.notna()
        assert (x[chk]-y[chk]).abs().sum().sum()==0
        tested+=int(chk.sum().sum())
        frames[cut]=x.to_dict('index')
    dates=sorted(frames)
    assert tested==477672 and len(dates)==292,(tested,len(dates))
    print('Swiss files, comparable seven-day sums',len(dates),tested,flush=True)
    def read(s,t,cut):
        if cut>dates[-1]:return None
        at=bisect_right(dates,cut)
        if at==0 or day(dates[at-1],7)<cut:return None
        v=frames[dates[at-1]].get(t,{}).get(s,np.nan)
        return None if pd.isna(v) else int(v)
    return read

def germany():
    old={r['version_date']:r for r in tab(D/'versions.csv') if r['use_in_replay']=='1'}
    new={r['id']:r for r in tab(C/'sources/downloads.csv')}
    c0={r['date']:(r['end_of_day_version'],r['end_of_day_release']) for r in tab(D/'e0/publication_calendar.csv')}
    c1={r['date']:(r['archive'],r['published_on']) for r in tab(C/'publication_calendar.csv')}
    names={'DE-'+x:f'{i:02d}' for i,x in enumerate('SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH'.split(),1)}
    @lru_cache(maxsize=None)
    def extract(early,key,pub):
        dates={}
        if early:
            row=old[key]
            raw=(D/'rolling-sum'/row['filename']).read_bytes()
            verify('KIT',key,row['url'],raw,row['checksum'],pub)
            header=raw.split(b'\n',1)[0].strip().replace(b'"',b'')
            assert b'age_group' in header
        else:
            row=new[key]
            block=(C/'archives'/(key+'.zip')).read_bytes()
            assert sha(block)==row['zip_sha256']
            with zipfile.ZipFile(io.BytesIO(block)) as z:raw=z.read(row['member'])
            verify('RKI',key,row['url'],raw,row['csv_sha256'],pub)
            assert b'7T_Hospitalisierung_Faelle' in raw.split(b'\n',1)[0]
        # Source files run from the most recent report downwards. The cutoff
        # below retains every week needed, including a lag of 60 days.
        low=day(pub,-72).encode()
        j=raw.find(b'\n'+low)
        if j<0:j=raw.find(b'\n"'+low)
        buf=raw[:j if j>0 else None].replace(b'"',b'')
        for line in buf.splitlines():
            if b',00+,' not in line:continue
            v=line.decode().strip().split(',')
            if early:
                t,st,_,val=v
                if st not in names:continue
                st=names[st]
            else:
                t,_,st,_,val=v[:5]
                if st=='00':continue
            if date.fromisoformat(t).weekday()!=6:continue
            assert (st,t) not in dates and int(float(val))==float(val)>=0
            dates[st,t]=int(float(val))
        assert dates and max(t for s,t in dates)<=pub,(pub,key)
        return dates
    def read(s,t,cut):
        early=t<'2024-12-01'
        cal=c0 if early else c1
        if cut not in cal:return None
        key,pub=cal[cut]
        assert pub<=cut
        return extract(early,key,pub).get((s,t))
    return read

order=['seen','unseen','later_seen','later_unseen','HHS2022','CH21all']
codes={'02','06','09','15'}
panel=tab(A/'offline/panel.csv')
ch_states={r['region'] for r in panel if r['sample']=='CH21all'}
us_states={r['region'] for r in panel if r['sample']=='HHS2022'}
assert len(ch_states)==26 and len(us_states)==50
de_states={f'{i:02d}' for i in range(1,17)}
assert len(panel)==5932
spec=[('2024-04-21',30,de_states-codes),('2024-04-21',30,codes),
      ('2025-01-05',97,de_states-codes),('2025-01-05',97,codes),
      ('2022-01-02',52,us_states),('2021-01-03',50,ch_states)]
def build():
    readDE=germany()
    checks=[]
    generated=[]
    for i,(tag,(first,count,regions)) in enumerate(zip(order,spec)):
        read=readDE if i<4 else us() if i==4 else swiss()
        present={(r['week_end'],r['region']):r for r in panel if r['sample']==tag}
        assert len(present)==count*len(regions)
        values_checked=0
        for j in range(count):
            t=day(first,7*j)
            prev=day(t,-7)
            for s in sorted(regions):
                saved=present[t,s]
                def pair(cut):return read(s,t,cut),read(s,prev,cut)
                f=next(day(t,k) for k in range(8) if None not in pair(day(t,k)))
                assert f==saved['first_release'],(t,s,f,saved['first_release'])
                row=dict(sample=tag,week_end=t,region=s,first_release=f)
                for k in range(8):
                    row[f'X{k}'],row[f'Z{k}']=pair(day(f,k))
                    assert None not in (row[f'X{k}'],row[f'Z{k}']),(s,t,k)
                for k in [2,5]:
                    row[f'X_t{k}'],row[f'Z_t{k}']=pair(day(t,k)) if f<=day(t,2) else (None,None)
                for age in (28,40,60):
                    suff='R' if age==40 else str(age)
                    x,z=read(s,t,day(t,age)),read(s,prev,day(prev,age))
                    if x is None or z is None:
                        assert age==60
                        x=z=None
                    row['X'+suff],row['Z'+suff]=x,z
                row['Zsame']=read(s,prev,day(t,40))
                assert row['Zsame'] is not None
                for col in saved.keys()-{'sample','week_end','region','first_release'}:
                    v=saved[col]
                    assert row[col]==(int(float(v)) if v else None),(tag,s,t,col,row[col],v)
                    values_checked+=bool(v)
                generated.append(row)
        checks.append(dict(sample=tag,records=len(present),first_dates_matched=len(present),count_fields_matched=values_checked,
                           unavailable_tuesday=sum(not r['X_t2'] for r in present.values()),mismatches=0))
        print(tag,checks[-1],flush=True)
    dd=pd.DataFrame(generated)
    assert [dd.loc[dd['sample']==t,'X60'].notna().sum() for t in order]==[324,108,1128,376,2450,1222]
    write(OUT/'panel.csv',generated)
    write(OUT/'release_manifest.csv',sorted(meta,key=lambda x:(x['archive'],x['id'])))
    write(OUT/'archive_checks.csv',checks)
    print('Archive groups',pd.DataFrame(meta).groupby('archive').size().to_dict())
    # Keep the original resampling calendars so the old and new contrasts stay paired.
    calendars={}
    for tag in order:
        for L in [2,4,8]:
            c=pd.read_csv(A/f'audit/weights/{tag}_{L}.csv')
            assert list(c.columns)==sorted(dd.loc[dd['sample']==tag,'week_end'].unique())
            assert (c.sum(axis=1)==len(c.columns)).all() and len(c)==2000
            calendars[f'{tag}_{L}']=c.to_numpy(dtype=np.uint8)
    for t in ('seen','later_seen'):
        assert np.array_equal(calendars[t+'_4'],calendars[t.replace('seen','unseen')+'_4'])
    np.savez_compressed(OUT/'blocks.npz',**calendars)
    # Export the point estimates from the archived model fits, without the labels.
    z=pd.read_csv(B/'S14/package_predictions.csv',dtype={'region':str})
    z=z[z['sample'].isin(order[:4])]
    keys=['sample','region','week_end','k']
    h=z.pivot(index=keys,columns='side',values=['base','delphi'])
    h.columns=['_'.join(c) for c in h.columns]
    a=pd.read_csv(A/'S14a/decisions.csv',dtype={'region':str})
    a=a[a.spatial=='shrink'].rename(columns={'read_day':'k'})
    for v in ['X','Z']:
        a[v]=a['raw'+v]*a[v+'_num']/a[v+'_den']
        assert (a[v+'_last_mature']<a.information_day).all()
    r=a.pivot(index=keys,columns='window',values=['X','Z'])
    r.columns=[b+'_'+a for a,b in r.columns]
    h=h.join(r,how='inner',validate='one_to_one').reset_index()
    assert len(h)==4064 and not h.isna().any().any()
    h.to_csv(OUT/'estimates.csv',index=False,lineterminator='\n')
    print('Frozen prediction pairs',len(h))
if __name__=='__main__':build()
