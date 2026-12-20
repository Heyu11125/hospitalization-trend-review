"""Post hoc review analyses on the frozen panels. Run after analyse.py.
The event definition, sampled calendars and all original estimates are unchanged.
"""
from analyse import Calendar, df, order, weights, gen, indicator, within, allocate, D, T
import hashlib
import numpy as np
import pandas as pd

def save(rows, name):
    pd.DataFrame(rows).to_csv(T/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')

def group(tag):
    return df[df['sample']==tag].sort_values(['week_end','region']).reset_index(drop=True)

def check_panel(tag,f,cal,window):
    y,a,b=[indicator(f['X'+k],f['Z'+k]) for k in ('R','0','3')]
    e0,e3,g=within(y,a,b)
    low=f.Z0.to_numpy()<10
    for label, mask in [('all',np.ones(len(f),bool)),('below10',low),('at_least10',~low)]:
        r=dict(sample=tag,window=window,stratum=label,n=int(mask.sum()),weeks=f.week_end[mask].nunique(),
               regions=f.region[mask].nunique(),median_Z0=float(f.Z0[mask].median()),day0=int(e0[mask].sum()),
               day3=int(e3[mask].sum()),net=int(g[mask].sum()))
        if mask.any():cal.add(r,'gain',g,mask)
        rows.append(r)
    # Stratification uses day-0 data exclusively. Recompute denominators under each resample.
    return (cal.ratio(low,np.ones(len(f))),100*cal.ratio(g*low,low),
            100*cal.ratio(g*(~low),~low),100*cal.ratio(g,np.ones(len(f))))

def counts():
    for tag in order:
        f=group(tag)
        check_panel(tag,f,Calendar(f,weights[tag+'_4']),'full')
    blocks={}
    for year in (2024,2025,2026):
        tag='seen' if year==2024 else 'later_seen'
        f=group(tag)
        date=pd.to_datetime(f.week_end)
        f=f[(date.dt.year==year)&date.dt.isocalendar().week.between(16,45)]
        assert len(f)==360
        seed=int(hashlib.sha256(f.week_end.min().encode()).hexdigest()[:8],16)
        w=weights['seen_4'] if year==2024 else gen(30,4,[20261219,4,seed,30])
        blocks[year]=check_panel(tag,f,Calendar(f,w),str(year))
    save(rows,'count_strata')
    # Symmetric decomposition of first minus last observed gain. Independent draws by year.
    p,l,h,g=blocks[2024];q,m,j,k=blocks[2026]
    mix=(p-q)*(l+m-h-j)/2
    change=(p+q)*(l-m)/2+(2-p-q)*(h-j)/2
    assert np.allclose((mix+change)[np.isfinite(change)],(g-k)[np.isfinite(change)])
    out=[]
    for term,arr in [('total',g-k),('composition',mix),('within_strata',change),('at_least10',h-j)]:
        valid=arr[1:][np.isfinite(arr[1:])]
        lo,hi=np.percentile(valid,[2.5,97.5])
        out.append(dict(term=term,pp=arr[0],lo=lo,hi=hi,draws=len(valid)))
    save(out,'count_composition')
    f=group('HHS2022')
    y,a,b=[indicator(f['X'+k],f['Z'+k]) for k in ('R','0','3')]
    f=f[(a==0)&(y==1)&(b==1)]
    switched=pd.DataFrame({'latest_alone':indicator(f.X3,f.Z0),'previous_alone':indicator(f.X0,f.Z3)})
    assert (f.X3<f.X0).all()
    save(switched.value_counts().rename('n').reset_index(),'us_recovered')

def annual():
    # Each historical cutoff is December 31 of the preceding year.
    pred=pd.read_csv(D/'refit/annual_predictions.csv',dtype={'region':str})
    idx=['sample','region','week_end']
    assert len(pred)==3104 and pred.k.eq(3).all() and pred.year.eq(pd.to_datetime(pred.week_end).dt.year).all()
    assert not pred.duplicated(idx+['side']).any()
    # Independently reconstruct the annual multiplier without using fitted package outputs.
    h=np.load(D/'external/DEhistory.npz')
    dates=pd.to_datetime(h['dates'])
    dev=[i for i in range(16) if i+1 not in (2,6,9,15)]
    for year,ann in pred.groupby('year'):
        win=np.where((dates.weekday==6)&(dates+pd.Timedelta(days=40)<pd.Timestamp(year,1,1)))[0][-52:]
        train=h['v'][win][:,:,dev]
        train=train[train.min(axis=(1,2))>=0]
        assert len(train)=={2025:44,2026:47}[year]
        for row in ann.itertuples():
            z=int(row.region)-1
            def pooled(age):
                x=train[:,age]
                return (x[:,dev.index(z)].sum() if z in dev else 0)+26*x.mean()
            assert abs(row.ratio-row.value*pooled(40)/pooled(row.age))<1e-7
    surf=pred.pivot(index=idx,columns='side',values=['value','base','delphi','ratio'])
    surf.columns=[m+side for m,side in surf.columns]
    off=pd.read_csv(D/'external/official.csv',dtype={'region':str})
    out=[]
    for tag in order[2:4]:
        f=group(tag).merge(surf.reset_index(),on=idx,validate='one_to_one')
        f=f.merge(off[off.k==3][['region','week_end','valid']],on=['region','week_end'],validate='one_to_one')
        assert len(f)==len(group(tag))
        assert (f.valueX==f.X3).all() and (f.valueZ==f.Z3).all()
        assert np.isfinite(f[['baseX','baseZ','delphiX','delphiZ','ratioX','ratioZ']]).all().all()
        cal=Calendar(f,weights[tag+'_4'])
        y=indicator(f.XR,f.ZR)
        scores={k:indicator(f[k+'X'],f[k+'Z'])for k in ['value','base','delphi','ratio']}
        for sample,mask in [('all',np.ones(len(f),bool)),('matched',f.valid.eq(1).to_numpy())]:
            for k,a in scores.items():
                err=(a!=y).astype(int)
                r=dict(sample=tag,subset=sample,method=k,n=int(mask.sum()),errors=int(err[mask].sum()),
                       fp=int((mask&(y==0)&(a==1)).sum()),fn=int((mask&(y==1)&(a==0)).sum()))
                cal.add(r,'risk',err,mask)
                for name,b in scores.items():cal.add(r,'vs_'+name,err-(b!=y).astype(int),mask)
                out.append(r)
    save(out,'annual_models')

def transfer():
    # Later blocks never inform the choice. A decision label matures after both weeks reach age 40.
    tr=pd.read_csv(T/'transitions.csv',dtype={'region':str})
    out=[]
    for index,tag in enumerate(['HHS2022','later_seen','later_unseen','CH21all','HHS_flu_2022']):
        if tag=='HHS_flu_2022':
            f=pd.read_csv(D/'revision/flu_daily.csv',dtype={'region':str}).sort_values(['week_end','region']).reset_index(drop=True)
            keys=['week_end','region','first_release']
            assert f[keys].equals(group('HHS2022')[keys])
            y,a,b=[indicator(f['X'+k],f['Z'+k]) for k in ('R','0','3')]
            err0,err3,_=within(y,a,b)
            _,selection,_=allocate(f,f.X0.to_numpy(),f.Z0.to_numpy(),a,b,err0,err3)
            f['pflag']=selection[1]
            f['pnear']=selection[3]
            index=0  # Same evaluation dates and bootstrap blocks as US COVID-19.
        else:
            f=group(tag).merge(tr[['sample','region','week_end','pnear','pflag']],on=['sample','week_end','region'],validate='one_to_one')
        dates=pd.to_datetime(f.week_end)
        start=sorted(f.week_end.unique())[26 if tag in ('HHS2022','HHS_flu_2022') else (52 if tag.startswith('later') else 25)]
        ev=f.week_end>=start
        day=pd.to_datetime(f.first_release[ev]).min()
        old=(~ev)&(dates+pd.Timedelta(days=40)<day)
        y,a,b=[indicator(f['X'+k],f['Z'+k])for k in ('R','0','3')]
        e0,e3,g=within(y,a,b)
        assert np.array_equal(f.pflag,a)
        assert (abs(f.groupby(['first_release','week_end'])[['pflag','pnear']].sum().diff(axis=1).pnear)<1e-7).all()
        lossD=e0-f.pflag*g
        lossC=e0-f.pnear*g
        choice='C' if lossC[old].sum()<lossD[old].sum()-1e-8 else 'D'
        n=f[ev].week_end.nunique()
        cal=Calendar(f[ev],gen(n,4,[41,2026,index,n]))
        row=dict(sample=tag,selection_last=f.week_end[old].max(),n_train=int(old.sum()),train_weeks=f.week_end[old].nunique(),
                 D_train=lossD[old].sum(),C_train=lossC[old].sum(),chosen=choice,first_test=start,first_day0=str(day.date()),
                 n=int(ev.sum()),weeks=n,slots=f.pflag[ev].sum(),D=lossD[ev].sum(),C=lossC[ev].sum())
        cal.add(row,'C_minus_D',(lossC-lossD)[ev])
        out.append(row)
    save(out,'time_split')

def refreshed():
    p=pd.read_csv(D/'refit/refreshed_predictions.csv',dtype={'region':str})
    p['region']=p['region'].str.zfill(2)
    keys=['sample','region','week_end']
    assert len(p)==3104 and p.k.eq(3).all()
    wide=p.pivot(index=keys,columns='side',values=['value','base','ratio'])
    wide.columns=[k+t for k,t in wide.columns]
    off=pd.read_csv(D/'external/official.csv',dtype={'region':str})
    out=[]
    for tag in order[2:4]:
        f=group(tag).merge(wide.reset_index(),on=keys,validate='one_to_one')
        f=f.merge(off.query('k==3')[['region','week_end','valid']],on=['region','week_end'],validate='one_to_one')
        assert len(f)==len(group(tag)) and (f.valueX==f.X3).all() and (f.valueZ==f.Z3).all()
        cal=Calendar(f,weights[tag+'_4'])
        y=indicator(f.XR,f.ZR)
        scores={k:indicator(f[k+'X'],f[k+'Z']) for k in ['value','base','ratio']}
        for sample,mask in [('all',np.ones(len(f),bool)),('matched',f.valid.eq(1).to_numpy())]:
            for k,a in scores.items():
                err=(a!=y).astype(int)
                r=dict(sample=tag,subset=sample,method=k,n=int(mask.sum()),errors=int(err[mask].sum()),
                       fp=int((mask&(y==0)&(a==1)).sum()),fn=int((mask&(y==1)&(a==0)).sum()))
                cal.add(r,'risk',err,mask)
                for name,b in scores.items():cal.add(r,'vs_'+name,err-(b!=y).astype(int),mask)
                out.append(r)
    save(out,'refresh_models')

if __name__=='__main__':
    rows=[]
    counts()
    annual()
    transfer()
    refreshed()
