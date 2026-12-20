"""S30. Inspect coverage first, without scoring any candidate decision."""
from collect_external import *
from collections import defaultdict,Counter
from bisect import bisect_right
from statistics import median
from datetime import date,timedelta
from urllib.parse import parse_qs,urlparse
import pandas as pd
import numpy as np
from itertools import groupby
P=ROOT/'data/external'
def day(t,k):return (date.fromisoformat(t)+timedelta(days=k)).isoformat()
def iso(n):
    s=str(n)
    return s[:4]+'-'+s[4:6]+'-'+s[6:]
def consecutive(weeks):
    runs=[]
    for t in weeks:
        if not runs or day(runs[-1][-1],7)!=t:runs.append([])
        runs[-1].append(t)
    return runs
def frozen(p,body):
    if p.exists():assert p.read_bytes()==body
    else:p.write_bytes(body)
def save(rows,name):
    frozen(P/(name+'.csv'),pd.DataFrame(rows).to_csv(index=False,lineterminator='\n').encode('utf8'))
def check_flu():
    files=sorted(FOLDER.glob('??.json'))
    assert len(files)==50
    expected=set(pd.read_csv(ROOT/'data/panel.csv',dtype={'region':str}).query('sample=="HHS2022"').region)
    assert set(f.stem for f in files)==expected
    series=defaultdict(dict)
    meta=[]
    updates=set()
    def payload(path):
        m=read(path.with_name(path.name+'.source.json'))
        assert sha(path.read_bytes())==m['sha256']
        meta.append(dict(query=path.stem,**m))
        return read(path)['epidata']
    for p in files:
        for e in payload(p):
            assert e['geo_value']==p.stem and e['signal']=='confirmed_admissions_influenza_1d' and e['source']=='hhs'
            t,s=iso(e['time_value']),iso(e['issue'])
            assert day(t,e['lag'])==s and s>=t
            if e['lag']<=10:updates.add(s)
            assert s not in series[p.stem,t]
            z=e['value']
            assert z is None or (z>=0 and int(z)==z)
            series[p.stem,t][s]=None if z is None else int(z)
    dates={key:sorted(q) for key,q in series.items()}
    def at(st,t,s):
        idx=dates.get((st,t),[])
        j=bisect_right(idx,s)
        return (None,None) if not j else (idx[j-1],series[st,t][idx[j-1]])
    def count(st,t,s):
        vals=[at(st,day(t,-i),s)[1] for i in range(7)]
        return None if None in vals else sum(vals)
    compare=[]
    for p in sorted(FOLDER.glob('asof_????????.json')):
        ref=iso(p.stem[-8:])
        chk={(v['geo_value'],iso(v['time_value'])):(iso(v['issue']),v['value']) for v in payload(p) if v['geo_value'] in expected}
        x,y=map(iso,parse_qs(urlparse(meta[-1]['url']).query)['time_values'][0].split('-'))
        diff=missing=0
        ix=pd.date_range(x,y).strftime('%Y-%m-%d')
        for t in ix:
            for v in expected:
                raw=at(v,t,ref)
                diff+=int(chk.get((v,t),(None,None))!=raw)
                missing+=int(raw==(None,None))
        compare.append(dict(asof=ref,nkeys=len(ix)*50,both_absent=missing,discrepancy=diff))
    save(compare,'flu_asof')
    save(meta,'flu_queries')
    assert len(compare)==4 and sum(z['discrepancy'] for z in compare)==0,compare
    byweek=defaultdict(list)
    summary=[]
    for t in pd.date_range('2022-01-02','2022-12-25',freq='W-SUN').strftime('%Y-%m-%d'):
        for st in sorted(expected):
            def pair(cut):return count(st,t,cut),count(st,day(t,-7),cut)
            f=next((day(t,i) for i in range(8) if None not in pair(day(t,i))),None)
            if not f:continue
            row=dict(sample='HHS_flu_2022',region=st,week_end=t,first_release=f)
            for i in (0,1,3,7):row[f'X{i}'],row[f'Z{i}']=pair(day(f,i))
            row['XR'],row['ZR']=count(st,t,day(t,40)),count(st,day(t,-7),day(t,33))
            if None not in row.values():byweek[t].append(row)
        summary.append(dict(week_end=t,available=len(byweek[t]),updates=sum(day(t,i) in updates for i in range(1,8))))
    full=[q['week_end'] for q in summary if q['available']==50]
    runs=consecutive(full)
    upd={r['week_end']:r['updates'] for r in summary}
    use=[t for run in runs if len(run)>=26 and median([upd[w] for w in run])>=4 for t in run]
    select=[row for t in use for row in byweek[t]]
    x=sum(r['X0']!=r['X3'] for r in select)
    z=sum(r['Z0']!=r['Z3'] for r in select)
    ok=bool(len(use)>=26 and x and z)
    for i in summary:i['retained']=int(ok and i['week_end'] in use)
    save(summary,'flu_coverage')
    if ok:
        save(select,'flu_panel')
        counts=[]
        for row in select:
            d={'week_end':row['week_end'],'region':row['region']}
            for i in (0,1,3,7,'R'):
                d['d'+str(i)]=int(row['Z'+str(i)]>0 and 10*row['X'+str(i)]<=9*row['Z'+str(i)])
            counts.append(d)
        save(counts,'flu_classifications')
    return dict(archive='HHS_flu_2022',total_weeks=52,complete=len(full),longest_run=max(map(len,runs),default=0),
             median_updates=median([upd[t] for t in use]) if use else None,updated_x=x,updated_z=z,retained_weeks=len(use) if ok else 0,
             keys_checked=sum(r['nkeys'] for r in compare),missing_asof=sum(r['both_absent'] for r in compare),admitted=ok)
def check_ch():
    project=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else ROOT.parents[1]
    raw=project/'outputs/IDM_v2_1/sources/CH/history.gz'
    payload=gzip.decompress(raw.read_bytes())
    ds=sorted(set(v['date'] for v in json.loads(payload)['dataContexts']))
    r=[]
    for t in pd.date_range('2022-01-02','2022-12-25',freq='W-SUN').strftime('%Y-%m-%d'):
        r.append(dict(week_end=t,publication_dates=sum(t<q<=day(t,7) for q in ds)))
    save(r,'swiss_2022_frequency')
    w=[x['publication_dates'] for x in r]
    best=max(median(w[i:i+j]) for j in range(26,53) for i in range(53-j))
    assert best<4
    return dict(archive='FOPH_2022',median_publication_days=median(w),max_median_over_26_or_more_weeks=best,
              high_frequency=sum(v>=4 for v in w),history_sha256=sha(payload),admitted=False)
if __name__=='__main__':
    info=[check_flu(),check_ch()]
    locks={q.name:sha(q.read_bytes()) for q in [*P.glob('flu_*.csv'),P/'swiss_2022_frequency.csv',ROOT/'protocol/S21-S31.md']}
    dest=ROOT/'protocol/S30_admission.json'
    if dest.exists():assert read(dest)['sha256']==locks
    else:dest.write_text(json.dumps(dict(utc=now(),sources=info,sha256=locks),indent=2)+'\n')
    print(info)
