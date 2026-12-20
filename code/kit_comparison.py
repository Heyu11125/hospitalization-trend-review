"""S25. Inspect and extract the earlier KIT median ensemble using dated Git commits."""
from collect_external import *
from collections import defaultdict
import pandas as pd
import numpy as np
import io,datetime as dt,subprocess
from zoneinfo import ZoneInfo
name='NowcastHub-MedianEnsemble'
out=ROOT/'data/external'
cache=WORK/'KIT'
cache.mkdir(exist_ok=True)
project=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else ROOT.parents[1]
if __name__=='__main__':
    entries={}
    repo=WORK.parent/'hub_history'
    if not repo.is_dir():
        subprocess.run(['git','clone','--filter=blob:none','--single-branch','--no-checkout','https://github.com/KITmetricslab/hospitalization-nowcast-hub.git',str(repo)],check=True)
    def git(*args):
        return subprocess.check_output(['git','-C',str(repo),'-c','core.autocrlf=false',*args])
    suffix='data-processed/'+name+'/'
    records=git('log','--raw','--no-abbrev','--format=COMMIT %H %cI',TAG,'--',suffix).decode('utf8')
    for line in records.splitlines():
        if line.startswith('COMMIT '):
            _,rev,stamp=line.split()
            local=dt.datetime.fromisoformat(stamp).astimezone(ZoneInfo('Europe/Berlin')).date().isoformat()
        if line.startswith(':') and line.endswith('.csv'):
            hash_id=line.split()[3]
            file=line.split('\t')[-1]
            if file.split('/')[-1][:10]==local:
                entries.setdefault(local,[]).append((rev,stamp,hash_id))
    print('Dated ensemble commits',len(entries),flush=True)
    files={}
    for line in git('ls-tree',TAG+':'+suffix.rstrip('/')).decode().splitlines():
        if line.endswith('.csv'):
            k=line.split('\t')[-1]
            files[k[:10]]=dict(path=k,sha=line.split()[2])
    raw=pd.read_csv(project/'data/DE/paired_weeks.csv',dtype={'region':str})
    raw=raw[(raw.k==0)&(raw.missing_flag==0)]
    dates=dict(zip(raw.week_end,raw.first_release))
    days=sorted(t for t in dates if min(files)<=t<=max(files))
    cube=np.load(project/'outputs/IDM_S13_S20/S14/history.npz')
    matrix=cube['v']
    inx={v:i for i,v in enumerate(cube['dates'])}
    locs={'DE-'+s:i for i,s in enumerate('SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH'.split())}
    def add(t,k):return (dt.date.fromisoformat(t)+dt.timedelta(days=k)).isoformat()
    def get(t):
        f=dates[t]
        reasons=[]
        for lag in range(4):
            q=add(f,lag)
            if q not in files:reasons.append('no_file');continue
            if q not in entries:reasons.append('no_same_day_commit');continue
            src=files[q]
            for rev,stamp,hash_id in entries[q]:
                url=f'https://raw.githubusercontent.com/KITmetricslab/hospitalization-nowcast-hub/{rev}/data-processed/{name}/'+src['path']
                if hash_id!=src['sha']:reasons.append('not_at_commit');continue
                rawout=load(url,cache/f'{q}_{rev[:10]}.csv')
                check=hashlib.sha1(b'blob '+str(len(rawout)).encode()+b'\0'+rawout).hexdigest()
                if check!=src['sha']:reasons.append('different_blob');continue
                h=pd.read_csv(io.BytesIO(rawout))
                if h.forecast_date.nunique()!=1 or h.forecast_date.iloc[0]!=q:reasons.append('origin_mismatch');continue
                j=h[(h.age_group=='00+')&(h['type']=='quantile')&(h['quantile']==.5)&h.location.isin(locs)&h.target_end_date.isin([t,add(t,-7)])]
                if len(j)!=32 or j.value.isna().any() or j.duplicated(['location','target_end_date']).any():reasons.append('incomplete_state_targets');continue
                vals=j.set_index(['location','target_end_date']).value.to_dict()
                attach=[]
                for state,i in locs.items():
                    def s(at,age):return int(matrix[inx[at],age,i])
                    def row(at):return s(t,inx[at]-inx[t]),s(add(t,-7),inx[at]-inx[t]+7)
                    x0,z0=row(f)
                    x3,z3=row(add(f,3))
                    x,z=row(q)
                    xr,zr=s(t,40),s(add(t,-7),40)
                    if min(x,z,xr,zr,x0,z0,x3,z3)<0:break
                    attach.append(dict(week_end=t,first_release=f,origin=q,wait=lag,region=f'{i+1:02d}',X0=x0,Z0=z0,X3=x3,Z3=z3,XR=xr,ZR=zr,
                        rawX=x,rawZ=z,kitX=vals[state,t],kitZ=vals[state,add(t,-7)]))
                if len(attach)!=16:reasons.append('incomplete_raw');continue
                return dict(week_end=t,first_release=f,matched=1,origin=q,wait=lag,commit_utc=dt.datetime.fromisoformat(stamp).astimezone(dt.timezone.utc).isoformat(),commit=rev,blob=check,sha256=sha(rawout),url=url),attach
        return dict(week_end=t,first_release=f,matched=0,reason='|'.join(reasons)),[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        panels=list(pool.map(get,days))
    a=pd.DataFrame([item[0] for item in panels])
    b=pd.DataFrame([q for x in panels for q in x[1]])
    a.to_csv(out/'kit_availability.csv',index=False,lineterminator='\n')
    b.to_csv(out/'kit_panel.csv',index=False,lineterminator='\n')
    print('Candidates',len(a),'matched',a.matched.sum(),'distribution',a.wait.value_counts() if 'wait' in a else a.reason.value_counts())
    if 'reason' in a:print(a.reason.value_counts().head())
