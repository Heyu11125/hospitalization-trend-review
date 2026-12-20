"""Additional endpoints and sensitivity analyses S21, S22, S23, S25, S26 and S30.
Results use archived calendars, shared over regions. No new fitting or network access.
"""
from analyse import *
from datetime import date,timedelta
from math import comb
EXT=D/'external'
def verifyplan():
    p=ROOT/'protocol/design_lock.json'
    for name,h in json.loads(p.read_text('utf8'))['sha256'].items():
        # Old internal team documents are intentionally excluded from the anonymous archive.
        if name.startswith('editorial/before/') and not (ROOT/name).exists():continue
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
def write_tables(data):
    for name,entries in data.items():
        pd.DataFrame(entries).to_csv(T/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
def take(tag):
    return df[df['sample']==tag].sort_values(['week_end','region']).reset_index(drop=True)
def calls(f):
    return [indicator(f['X'+k],f['Z'+k]) for k in ['R','0','3']]
def frame(tag,f):return Calendar(f,weights[tag+'_4'])
def prospective(tag,f,cal):
    # The next-week outcome shares a count with the original reference.
    # Both counts in the two-weeks-ahead contrast are from different weeks.
    prev=f.groupby('region').XR
    y,a,b=calls(f)
    for lead in [1,2,0]:
        if lead:
            x,z=prev.shift(-lead),prev.shift(1-lead)
            valid=x.notna().to_numpy() & z.notna().to_numpy()
            dt=pd.to_datetime(f.groupby('region').week_end.shift(-lead))-pd.to_datetime(f.week_end)
            assert dt.dt.days[valid].eq(7*lead).all()
            if lead==1:
                assert np.array_equal(z[valid],f.loc[valid,'XR'])
                assert np.array_equal(f.groupby('region').ZR.shift(-1)[valid],f.loc[valid,'XR'])
            endpoint='next_week' if lead==1 else 'disjoint_week'
        else:
            if tag not in order[:4]:continue
            extra=pd.read_csv(EXT/'icu.csv',dtype={'region':str})
            m=f.merge(extra,on=['sample','region','week_end'],validate='one_to_one')
            assert len(m)==len(f) and np.array_equal(m.week_end,f.week_end)
            x,z=m.icuX,m.icuZ
            valid=x.notna().to_numpy() & z.notna().to_numpy()
            endpoint='adult_ICU_census'
        yy=indicator(x,z)
        q=dict(sample=tag,endpoint=endpoint,n=sum(valid),weeks=len(np.unique(cal.ix[valid])),positive=int(yy[valid].sum()),
               always_negative_agree=int((1-yy)[valid].sum()))
        acc=[];ppvs=[]
        for d,v in [('0',a),('3',b),('ref',y)]:
            ans=(v==yy)
            q['agree_count_'+d]=ans[valid].sum()
            q['declared_'+d]=v[valid].sum()
            q['true_positive_'+d]=sum((v*yy)[valid])
            cal.add(q,'agreement_'+d,ans,valid)
            cal.add(q,'ppv_'+d,yy,valid&(v==1))
            acc.append(100*cal.ratio(ans*valid,valid))
            ppvs.append(100*cal.ratio(yy*v*valid,v*valid))
        for name,arr in [('agreement_change',acc),('ppv_change',ppvs)]:
            r=arr[1]-arr[0]
            record(q,name,r[0],r[1:])
        results['S21_anchors'].append(q)
def byweek(tag,f,cal):
    y,a,b=calls(f)
    e,d,v=within(y,a,b)
    totals=cal.week(v)
    nstates=f.region.nunique()
    means=totals/nstates
    n=len(totals)
    plus,minus=sum(totals>0),sum(totals<0)
    nn=int(plus+minus)
    sign=min(1,2*sum(comb(nn,i) for i in range(min(plus,minus)+1))/2**nn) if nn else 1
    de=means-means.mean()
    # Balanced design: the intercept of sum-to-zero state effects gives the average.
    # The cluster influence for that intercept is the centered weekly mean / T.
    cr1=n/(n-1)*(len(f)-1)/(len(f)-nstates)
    cluster=100*np.sqrt(cr1*(de@de))/n
    omega=de@de+2*sum((1-lag/4)*(de[lag:]@de[:-lag]) for lag in range(1,4))
    hac=100*np.sqrt(omega)/n
    q=dict(sample=tag,weeks=n,n=len(f),states=nstates,four_week_units=n//4,improved=plus,worsened=minus,
           unchanged=n-nn,with_correction=sum(cal.week(v==1)>0),with_new=sum(cal.week(v==-1)>0),sign_two_sided=sign,
           coefficient_pp=100*means.mean(),week_cluster_se_pp=cluster,bartlett_lag3_se_pp=hac)
    quarter=pd.to_datetime(f.week_end).dt.to_period('Q').astype(str)
    for key,group in [('region',f.region),('quarter',quarter)]:
        values=[]
        for which in sorted(group.unique()):
            mask=group.to_numpy()!=which
            res=dict(sample=tag,unit=key,omitted=which,n=mask.sum(),gain=v[mask].mean()*100)
            results['S22_leaveout'].append(res)
            values.append(res['gain'])
        q['low_without_'+key]=min(values)
        q['high_without_'+key]=max(values)
    results['S22_weeks'].append(q)
    for j,t in enumerate(cal.dates):
        mask=cal.ix==j
        raw=f.loc[mask]
        results['S22_series'].append(dict(sample=tag,week_end=t,net=int(totals[j]),gain=100*means[j],
              corrected=int((v[mask]==1).sum()),new_errors=int((v[mask]==-1).sum()),
              relative_change=100*np.mean(np.abs(raw.X3-raw.X0)/np.maximum(1,raw.X0)),
              unchanged=100*((raw.X0==raw.X3)&(raw.Z0==raw.Z3)).mean(),small=100*(raw.Z0<10).mean()))
def wmedian(vals,idx,cal):
    # Integer frequency weights. For even samples take the mean of the middle pair.
    ix=np.argsort(vals)
    v=np.asarray(vals)[ix]
    w=np.asarray(cal.w,dtype=np.int32)
    z=np.full(len(w),np.nan)
    for off in range(0,len(w),125):
        c=w[off:off+125,idx[ix]].cumsum(axis=1,dtype=np.int32)
        n=c[:,-1]
        low=((c<(n[:,None]+1)//2).sum(1))
        high=((c<(n[:,None]+2)//2).sum(1))
        z[off:off+len(c)]=np.where(n>0,(v[low]+v[high])/2,np.nan)
    return np.r_[np.median(vals),z]
def continuous(tag,f,cal):
    y,a,b=calls(f)
    valid=np.array([(f['X'+d].to_numpy()>0)&(f['Z'+d].to_numpy()>0) for d in ['R','0','1','3','7']]).all(0)
    ref=(f.XR[valid]/f.ZR[valid]).to_numpy()
    for k in [0,1,3,7]:
        m=np.abs(np.log((f['X'+str(k)][valid]/f['Z'+str(k)][valid]).to_numpy()/ref))
        q=dict(sample=tag,day=k,n=sum(valid),excluded=len(f)-sum(valid),weeks=len(np.unique(cal.ix[valid])))
        vals=np.zeros(len(f))
        vals[valid]=m
        mean=cal.ratio(vals,valid)
        med=wmedian(m,cal.ix[valid],cal)
        if k==0:v0,d0=mean,med
        for name,vec in [('mean',mean),('median',med),('mean_change',mean-v0),('median_change',med-d0)]:
            record(q,name,vec[0],vec[1:])
        results['S23_log_ratio'].append(q)
        for ix,value in zip(np.flatnonzero(valid),m):
            results['S23_absolute'].append(dict(sample=tag,region=f.region.iat[ix],week_end=f.week_end.iat[ix],day=k,abs_error=value))
    xr,zr=asint(f.XR),asint(f.ZR)
    have=zr>0
    band=(np.abs(20*xr-18*zr)<=zr)&have
    corrected=(a==1)&(b==0)&(y==0)
    idx=corrected & have
    dist=xr[idx]/zr[idx]-.90
    q=dict(sample=tag,corrected_fp=corrected.sum(),ratio_known=sum(idx),reference_zero=sum(corrected&~have),near=sum(corrected&band),
           near_pct=100*sum(corrected&band)/sum(idx),q25=np.quantile(dist,.25),median=np.median(dist),q75=np.quantile(dist,.75))
    cal.add(q,'near_pct',band,idx)
    q['eligible_outside']=sum(have&~band)
    cal.add(q,'gain_outside',within(y,a,b)[2],have&~band)
    results['S23_boundary'].append(q)
    for ix,value in zip(np.flatnonzero(idx),dist):
        results['S23_distances'].append(dict(sample=tag,region=f.region.iat[ix],week_end=f.week_end.iat[ix],distance=value))
def breaks():
    a=pd.DataFrame(results['S22_series'])
    z=a[a['sample']=='later_seen']
    for label in ['gain','relative_change','unchanged','small']:
        x=z[label].values
        assert len(x)==97
        for m in (12,20):
            def sse(y):return ((y-y.mean())**2).sum()
            cuts=range(m,len(x)-m+1)
            k=min(cuts,key=lambda j:sse(x[:j])+sse(x[j:]))
            results['S26_split'].append(dict(metric=label,minimum=m,first_after=z.week_end.iat[k],n_pre=k,n_post=len(x)-k,
                            early=x[:k].mean(),late=x[k:].mean(),sse_fraction=1-(sse(x[:k])+sse(x[k:]))/sse(x)))
def earlier_hub():
    f=pd.read_csv(EXT/'kit_panel.csv',dtype={'region':str})
    available=pd.read_csv(EXT/'kit_availability.csv')
    assert available.week_end.nunique()==len(available) and len(f)==available.matched.sum()*16
    ix=available.week_end.to_numpy(dtype=str)
    assert np.all(np.diff(ix.astype('datetime64[D]')).astype(int)==7)
    rand=gen(len(ix),4,[20261219,25,4])
    for label,sub in [('all',f),('day0',f.query('wait==0'))]:
        h=sub.week_end.unique()
        c=Calendar(available,rand)
        y=indicator(sub.XR,sub.ZR)
        error={}
        methods={'first':('X0','Z0'),'same_day':('rawX','rawZ'),'third':('X3','Z3'),'ensemble':('kitX','kitZ')}
        for name,(cx,cz) in methods.items():
            a=indicator(sub[cx],sub[cz])
            error[name]=np.abs(y-a)
        for name,e in error.items():
            delay=sub.wait.mean() if name in ('ensemble','same_day') else int(name=='third')*3
            r=dict(subset=label,method=name,n=len(sub),weeks=len(h),delay=delay,errors=e.sum(),fp=e@(1-y),fn=e@y)
            for key,v in [('risk',e),('vs_raw_origin',e-error['same_day']),('vs_third',e-error['third'])]:
                values=pd.Series(v,index=sub.week_end).groupby(level=0).mean().reindex(ix)
                c.add(r,key,values.fillna(0),values.notna())
            results['S25_hub'].append(r)
def flu():
    rec=json.loads((ROOT/'protocol/S30_admission.json').read_text())
    for k,h in rec['sha256'].items():
        assert hashlib.sha256(((EXT if k.endswith('.csv') else ROOT/'protocol')/k).read_bytes()).hexdigest()==h
    assert rec['sources'][0]['admitted']
    f=pd.read_csv(EXT/'flu_panel.csv')
    z=pd.read_csv(EXT/'flu_classifications.csv')
    assert (z[['region','week_end']]==f[['region','week_end']]).all().all()
    y,a,b=calls(f)
    assert np.array_equal(a,z.d0) and np.array_equal(y,z.dR) and np.array_equal(b,z.d3)
    ea,eb,g=within(y,a,b)
    slots,pr,err=allocate(f,asint(f.X0),asint(f.Z0),a,b,ea,eb)
    for L in (4,2,8):
        cal=Calendar(f,weights[f'HHS2022_{L}'])
        r=dict(sample='HHS_flu_2022',L=L,**metrics(y,a,b),slots=slots,flag=err[1].sum(),near=err[3].sum(),random=err[0].sum())
        for k,val in [('gain',g),('flag_random',err[1]-err[0]),('near_flag',err[3]-err[1]),('near_random',err[3]-err[0])]:
            cal.add(r,k,val)
        results['S30_flu'].append(r)
        if L==4:
            for d in [0,1,3,7]:
                call=indicator(f['X'+str(d)],f['Z'+str(d)])
                e=asint(call!=y)
                v=dict(sample='HHS_flu_2022',k=d,errors=e.sum(),n=len(e),fp=e@(1-y),fn=e@y)
                cal.add(v,'risk',e)
                results['S30_days'].append(v)
if __name__=='__main__':
    verifyplan()
    for tag in order:
        f=take(tag)
        c=frame(tag,f)
        prospective(tag,f,c)
        byweek(tag,f,c)
        continuous(tag,f,c)
    breaks()
    earlier_hub()
    flu()
    write_tables(results)
    print('Supplementary tables',list(results))
