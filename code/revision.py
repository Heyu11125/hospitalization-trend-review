"""Exploratory checks S32--S34 and S36--S39. Run offline on the frozen panels."""
from followup import *
from pathlib import Path
import sys, hashlib
V=D/'revision'
FLU='HHS_flu_2022'
ALL=order+[FLU]
def prereq():
    verifyplan()
    meta=json.loads((ROOT/'protocol/revision_record.json').read_text(encoding='utf8'))
    for name,h in meta['sha256'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
def rd(path):
    return pd.read_csv(path,dtype={'region':str},low_memory=False)
def panel(tag):
    return take(tag) if tag!=FLU else rd(V/'flu_daily.csv').sort_values(['week_end','region']).reset_index(drop=True)
def calendar(tag,f,L=4):
    return Calendar(f,weights[('HHS2022' if tag==FLU else tag)+'_'+str(L)])
def pct(q,n,v,m=100):
    record(q,n,v[0]*m,v[1:]*m)
def streams():
    c,h=map(panel,['HHS2022',FLU])
    keys=['week_end','region','first_release']
    assert h[keys].equals(c[keys])
    orig=rd(D/'week_endings.csv').query('sample=="HHS2022"').rename(columns=dict(x='X0',z='Z0',xb='X3',zb='Z3',xr='XR',zr='ZR'))
    fl=rd(V/'flu_endings.csv')
    name='Mon Tue Wed Thu Fri Sat Sun'.split()
    for boundary in range(7):
        pair=[g[g.wd.eq(boundary)].sort_values(keys).reset_index(drop=True) for g in [orig,fl]]
        assert len(pair[0])==2550 and pair[0][keys+['end']].equals(pair[1][keys+['end']])
        assert pair[0][keys[:2]].equals(c.iloc[50:][keys[:2]].reset_index(drop=True))
        for L in (4,2,8):
            w=weights['HHS2022_'+str(L)][:,1:]
            for mode in ['original','direct51']:
                wt=w if mode=='original' else gen(51,L,[20261219,32,L])
                def ratio(num,den):
                    x=np.asarray(num).reshape(51,50).sum(axis=1)
                    y=np.asarray(den).reshape(51,50).sum(axis=1)
                    return np.r_[div(x.sum(),y.sum()),div(wt@x,wt@y)]
                for threshold in [5,10,15]:
                    q=dict(weekday=name[boundary],h=threshold,L=L,draws=mode,n=len(pair[0]))
                    m=[]
                    for lab,p in zip(['covid','flu'],pair):
                        y,a,b=[indicator(p['X'+k],p['Z'+k],threshold) for k in ['R','0','3']]
                        ea,eb,v=within(y,a,b)
                        fixed=asint(v==1)
                        miss=fixed*y
                        q.update({lab+'_'+k:z for k,z in metrics(y,a,b).items()})
                        measures={'net':ratio(v,np.ones(len(v))),'share':ratio(miss,fixed),'initial_mix':ratio(ea*y,ea)}
                        for k,z in measures.items():pct(q,lab+'_'+k,z)
                        m.append(measures)
                    for k in m[0]:pct(q,'gap_'+k,m[0][k]-m[1][k])
                    results['S32_endings'].append(q)
    for L in [4,2,8]:
        cal=calendar('HHS2022',c,L)
        for tag,z in zip(['HHS2022',FLU],[c,h]):
            y,a,b=calls(z)
            for start in range(5):
                x,u=[indicator(z['X'+str(j)],z['Z'+str(j)]) for j in (start,start+3)]
                ea,eb,r=within(y,x,u)
                if start==0:base=r.copy()
                q=dict(sample=tag,L=L,start=start,end=start+3,**metrics(y,x,u))
                cal.add(q,'net',r)
                cal.add(q,'loss_of_gain',base-r)
                cal.add(q,'share',y,r==1)
                results['S32_shift'].append(q)
def later(tag,f,cal):
    y,a,b=calls(f)
    ea,eb,g=within(y,a,b)
    k=['sample','week_end','region']
    z=f[k].merge(rd(V/'later_readings.csv'),on=k,validate='one_to_one',how='left')
    assert len(z)==len(f) and z.snapshot.nunique()==1
    for cutoff in ['60','90','120','180','last']:
        x,p=z['X'+cutoff],z['Z'+cutoff]
        ok=(x.notna()&p.notna()).to_numpy()
        new=indicator(x,p)
        if ok.sum()==0:continue
        e1,e2,d=within(new,a,b)
        r=dict(sample=tag,reference=cutoff,snapshot=z.snapshot.iloc[0] if cutoff=='last' else '',
               weeks=f.week_end[ok].nunique(),excluded=(~ok).sum(),changed=((y!=new)&ok).sum(),
               main0=ea[ok].sum(),main3=eb[ok].sum(),**metrics(new[ok],a[ok],b[ok]))
        for key,v in [('net',d),('paired40',g),('difference',d-g)]:cal.add(r,key,v,ok)
        cal.add(r,'recovered',asint(d==1),ok&(e1==1))
        for lab,sel in [('all',np.ones(len(ok),bool)),('false',y==0),('miss',y==1)]:
            old=ok&(g==1)&sel
            r['base_'+lab]=old.sum()
            r['kept_'+lab]=sum(old&(d==1))
            cal.add(r,'retention_'+lab,asint(d==1),old)
        assert r['kept_all']==r['kept_false']+r['kept_miss']
        results['S33_references'].append(r)
def profiles(tag,f,cal,daily):
    y,a,b=calls(f)
    ea,eb,g=within(y,a,b)
    for k in range(8):
        v=f['X'+str(k)].to_numpy()
        z=f['Z'+str(k)].to_numpy()
        e=abs(indicator(v,z)-y)
        q=dict(sample=tag,k=k,n=len(f),errors=int(e.sum()),fp=int(e@(1-y)),fn=int(e@y))
        cal.add(q,'risk',e)
        cal.add(q,'net',ea-e)
        for name,diff,ref in [('current',v-f.XR.to_numpy(),f.XR.to_numpy()),('previous',z-f.ZR.to_numpy(),f.ZR.to_numpy())]:
            pct(q,name,cal.ratio(diff,ref))
            q['lower_'+name]=sum(diff<0)
            q['higher_'+name]=sum(diff>0)
        results['S33_daily'].append(q)
    if tag in ['HHS2022',FLU,'CH21all']:
        s=daily[daily['sample'].eq(tag)]
        # Cross-section at each age. Also show the same dates observed from age 3 onward.
        for support in ['available','complete3']:
            eligible=s.a40.notna()
            if support=='complete3':eligible=eligible&s.loc[:,['a'+str(k) for k in [3,4,5,6,7,10,14,21,28,40]]].notna().all(axis=1)
            for k in [1,2,3,4,5,6,7,10,14,21,28,40]:
                v=s[eligible&s['a'+str(k)].notna()]
                d=v['a'+str(k)]-v.a40
                results['S34_profile'].append(dict(sample=tag,age=k,support=support,n=len(v),total=len(s),at_age=v['a'+str(k)].sum(),
                    at_40=v.a40.sum(),above=(d>0).sum(),below=(d<0).sum(),same=(d==0).sum(),
                    offset=100*d.sum()/v.a40.sum() if v.a40.sum() else np.nan))
    # The operational distance is measured at the initial release, for all records.
    x,z=asint(f.X0),asint(f.Z0)
    den=10*x+9*z
    dist=np.divide(abs(10*x-9*z),den,out=np.ones(len(x)),where=den>0)
    refzero=f.ZR.to_numpy()==0
    band=(~refzero)&(20*f.XR.to_numpy()>=17*f.ZR.to_numpy())&(20*f.XR.to_numpy()<=19*f.ZR.to_numpy())
    valid=(f[['X'+i for i in 'R0137']+['Z'+i for i in 'R0137']]>0).all(axis=1).to_numpy()
    out=~band&~refzero
    r=dict(sample=tag,n=len(f),positive=sum(valid),outside=sum(out),unknown=sum(refzero),inside=sum(band),
           intersection=sum(valid&out),near_withdrawn=sum(band&(g==1)&(y==0)),withdrawn=sum((g==1)&(y==0)),
           current_up=sum(f.X3>f.X0),current_down=sum(f.X3<f.X0),unchanged=sum(f.X3==f.X0))
    results['S34_denominators'].append(r)
    for lab,sel in [('all',a>=0),('decline',a==1),('other',a==0)]:
        for i,(low,hi) in enumerate([(0,.05),(.05,.15),(.15,1)]):
            which=sel&(dist<=hi)&((dist>low)|(i==0))
            q=dict(sample=tag,group=lab,lower=low,upper=hi,n=sum(which),corrected=sum(which&(g==1)),
                   introduced=sum(which&(g==-1)),net=int(g[which].sum()))
            cal.add(q,'yield_pp',g,which)
            results['S34_initial_distance'].append(q)
    K,p,err=allocate(f,x,z,a,b,ea,eb)
    for key,v in [('both',a*p[3]),('in',(1-a)*p[3]),('out',a*(1-p[3])),('neither',(1-a)*(1-p[3]))]:
        q=dict(sample=tag,group=key,budget=K,n=sum(v),net=v@g,benefit=v@(g==1),harm=v@(g==-1),
               corrected_false=v@((g==1)&(y==0)),corrected_miss=v@((g==1)&(y==1)))
        pct(q,'yield_pp',cal.ratio(g*v,v))
        results['S34_swaps'].append(q)
def common_nowcasts(tag,f,cal):
    official=rd(EXT/'official.csv')
    key=['region','week_end']
    m=f[key].merge(official[official.k==3],on=key,validate='one_to_one')
    ok=m.valid.eq(1).to_numpy()
    assert len(m)==len(f) and m.rawX.eq(f.X3).all() and m.rawZ.eq(f.Z3).all()
    y,a,b=calls(f)
    for day in [0,3]:
        p=f[key].merge(pred[pred.k==day],on=key,validate='one_to_one')
        assert len(p)==len(f)
        methods={'raw':a if day==0 else b}
        for lab in ['base','delphi','rolling']:
            assert p[[lab+'_X',lab+'_Z']].notna().all().all()
            methods[lab]=indicator(p[lab+'_X'],p[lab+'_Z'])
        if day==3:methods['official']=indicator(m.officialX,m.officialZ)
        for lab,z in methods.items():
            e=abs(y-z)
            q=dict(sample=tag,method=lab,k=day,n=sum(ok),weeks=f.week_end[ok].nunique(),errors=sum(e[ok]),
                   fp=e[ok]@(1-y[ok]),fn=e[ok]@y[ok])
            cal.add(q,'risk',e,ok)
            cal.add(q,'loss',e+.02*day,ok,factor=1)
            cal.add(q,'minus_day3',e-abs(y-b),ok)
            cal.add(q,'loss_minus_day3',e-abs(y-b)+.02*(day-3),ok,factor=1)
            results['S36_common'].append(q)
def secondary():
    for r in rd(T/'S21_anchors.csv').itertuples(index=False,name=None):
        names=rd(T/'S21_anchors.csv').columns
        row=dict(zip(names,r))
        for age in ['0','3','ref']:
            n=row['n']; k=row['positive'];t=row['true_positive_'+age];p=row['declared_'+age]
            fp=p-t;fn=k-t;tn=n-k-fp;correct=t+tn
            assert correct==row['agree_count_'+age]
            exp=(p*k+(n-p)*(n-k))/n
            q=dict(sample=row['sample'],endpoint=row['endpoint'],k=age,n=n,tp=t,fp=fp,tn=tn,fn=fn,
                   prevalence=k/n,accuracy=correct/n,hard_squared_error=(fp+fn)/n,
                   sensitivity=div(t,k).item(),specificity=div(tn,n-k).item(),ppv=div(t,p).item(),npv=div(tn,n-p).item(),
                   kappa=div(correct-exp,n-exp).item(),mcc=div(t*tn-fp*fn,math.sqrt(p*(n-p)*k*(n-k))).item())
            results['S37_diagnostic'].append(q)
def stability(tag,f,grid):
    y,a,b=calls(f)
    ea,eb,g=within(y,a,b)
    fac=rd(T/'S29_factors.csv')
    u=f[['week_end','region']].merge(fac[fac['sample']==tag],on=['week_end','region'],validate='one_to_one')
    assert len(f)==len(u)
    ok=u.eligible_week.eq(1).to_numpy()
    caldates=pd.to_datetime(f.week_end).dt.to_period('Q').astype(str).to_numpy()
    regions=f.region.to_numpy()
    _,pr,err=allocate(f,asint(f.X0),asint(f.Z0),a,b,ea,eb)
    values={'now':ea,'day3':eb+.06,'day7':abs(indicator(f.X7,f.Z7)-y)+.14,
            'declines':err[1]+.06*a,'ratio0':abs(u.rolling0.to_numpy()-y),
            'ratio3':abs(u.rolling3.to_numpy()-y)+.06,'closest':err[3]+.06*pr[3]}
    for group,m,sel in [('reported',4,ea>=0),('ratios',6,ok),('plus_closest',7,ok)]:
        z=grid[(grid['sample']==tag)&(grid.menu==group)]
        assert len(z)==6561
        rules=list(values)[:m]
        v=np.column_stack(list(values.values())[:m])
        assert np.isfinite(v[sel]).all()
        base=v[sel].mean(0)
        assert np.isclose(min(base),z.query('miss_cost==1 and day_cost==0.02').loss.item())
        def collect(kind,x):
            finite=np.isfinite(x).all(axis=1)
            xx=x[finite].round(13)
            wins=xx==np.min(xx,axis=1)[:,None]
            rates=(wins/wins.sum(1)[:,None]).mean(0)
            assert abs(sum(rates)-1)<1e-9
            for i,r in enumerate(rules):
                results['S38_stability'].append(dict(sample=tag,menu=group,n=sel.sum(),rule=r,method=kind,
                    valid=len(xx),ties=sum(wins.sum(1)>1),mean_loss=base[i],share=rates[i],grid_best=int((z.best==r).sum()),
                    grid_ties=z.tie.sum(),grid_unique=int(((z.best==r)&(z.tie==0)).sum())))
        collect('point',base[None,:])
        for L in (2,4,8):
            cal=calendar(tag,f,L)
            boot=np.column_stack([cal.ratio(np.where(sel,col,0.),sel)[1:] for col in v.T])
            collect('L'+str(L),boot)
        for lab,ids in [('region',regions),('quarter',caldates)]:
            hold=[]
            for id in sorted(set(ids[sel])):
                use=sel&(ids!=id)
                if not sum(use):continue
                x=v[use].mean(axis=0)
                hold.append(x)
                best=[r for r,w in zip(rules,x) if round(w,13)==round(min(x),13)]
                results['S38_omissions'].append(dict(sample=tag,menu=group,unit=lab,omitted=id,n=use.sum(),winner='/'.join(best),loss=min(x)))
            if hold:collect(lab,np.array(hold))
    if tag in order[2:4]:
        cal=calendar(tag,f)
        weekly=cal.week(g)/cal.week(np.ones(len(f)))
        for n in (20,30):
            w=gen(n,4,[20261219,38,n])
            for idx in range(n,len(weekly)+1):
                v=weekly[idx-n:idx]
                q=dict(sample=tag,window=n,start=cal.dates[idx-n],end=cal.dates[idx-1])
                record(q,'gain',100*v.mean(),100*(w@v)/n)
                results['S38_windows'].append(q)
def weekly():
    obs=rd(V/'weekly_observed.csv')
    assert not obs.duplicated(['region','week_end','rank']).any()
    y=indicator(obs.X_ref,obs.Z_ref)
    assert np.array_equal(abs(y-indicator(obs.X,obs.Z)),obs.E) and np.array_equal(y,obs.Y)
    rel=rd(V/'weekly_releases.csv')
    assert len(rel)==120 and (rel.evidence=='merged_sha').sum()==47
    for lab,v in [('all',obs),('merge_only',obs[obs.all_A==1])]:
        frame=v.pivot(index=['region','week_end'],columns='rank',values='E')
        assert frame.notna().all().all() and frame.index.get_level_values('region').nunique()==50
        dates=pd.to_datetime(sorted(v.week_end.unique()))
        block=np.r_[False,np.diff(dates).astype('timedelta64[D]').astype(int)>7].cumsum()
        ranges=' / '.join(f'{min(dates[block==j]).date()} to {max(dates[block==j]).date()}' for j in np.unique(block))
        for k in [0,1,2]:
            w=v.loc[v['rank']==k,'days']
            results['S39_rounds'].append(dict(sample=lab,periods=ranges,rank=k,n=len(frame),weeks=len(dates),errors=frame[k].sum(),
                corrected=(frame[0]-frame[k]==1).sum(),added=(frame[0]-frame[k]==-1).sum(),minimum=w.min(),maximum=w.max(),mean=w.mean()))
if __name__=='__main__':
    prereq()
    streams()
    weekly()
    secondary()
    grid=rd(T/'S24_maps.csv.gz')
    daily=rd(V/'admission_dates.csv')
    for tag in ALL:
        f=panel(tag)
        cal=calendar(tag,f)
        profiles(tag,f,cal,daily)
        if tag!=FLU:
            later(tag,f,cal)
            stability(tag,f,grid)
        if tag in order[2:4]:common_nowcasts(tag,f,cal)
    write_tables(results)
    for name,rows in results.items():print(name,len(rows))
