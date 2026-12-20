"""S29: exact-ratio calculation and paired evaluation without any refitting of weights."""
from followup import *
from functools import lru_cache

def factors(tag,f):
    de=tag in order[:4]
    ar=np.load(EXT/('DEhistory.npz' if de else tag+'_history.npz'))
    cube=ar['v'].astype(np.int64)
    regions=[f'{j:02d}' for j in range(1,17)] if de else list(ar['region'])
    dev=[i for i,k in enumerate(regions) if not de or k not in ('02','06','09','15')]
    origin=date.fromisoformat(ar['dates'][0])
    to_ix=lambda t:(date.fromisoformat(t)-origin).days
    stamp=lambda i:(origin+timedelta(days=int(i))).isoformat()
    fixed=to_ix('2024-04-21') if de else 222
    @lru_cache(maxsize=None)
    def history(info,age):
        if info<222:return None
        hist=np.array([d for d in range(info-222,info-40) if (origin+timedelta(days=d)).weekday()!=6])
        assert len(hist)==156 and max(hist)+40<info and min(hist)>=0
        a=cube[hist,age][:,dev]
        b=cube[hist,40][:,dev]
        valid=(a.min(axis=1)>=0)&(b.min(axis=1)>=0)
        if not valid.any():return None
        aa,bb=a[valid].sum(0).tolist(),b[valid].sum(0).tolist()
        n=int(valid.sum())
        pairs=[(sum(bb),sum(aa)) for j in regions]
        if not sum(aa):return None
        M=n*len(dev)
        for j,i in enumerate(dev):
            pairs[i]=(bb[j]*M+26*sum(bb),aa[j]*M+26*sum(aa))
        return n,pairs,stamp(hist[valid][0]),stamp(hist[valid][-1]+40)
    rows=[]
    for r in f.itertuples():
        pos=regions.index(r.region)
        lag=to_ix(r.first_release)-to_ix(r.week_end)
        m=dict(sample=tag,week_end=r.week_end,region=r.region,first_release=r.first_release,fixed_day=stamp(fixed))
        supported=True
        for k in [0,3]:
            asof=to_ix(r.first_release)+k
            for mode,info in [('fixed',fixed),('rolling',asof)]:
                if info>asof or asof<222:supported=False;continue
                x,z=getattr(r,'X'+str(k)),getattr(r,'Z'+str(k))
                j=mode+str(k)
                hx,hz=history(info,lag+k),history(info,lag+7+k)
                if hx is None or hz is None:supported=False;continue
                for lab,b in [('x',hx),('z',hz)]:
                    m[j+'_'+lab+'_days']=b[0]
                    m[j+'_'+lab+'_first']=b[2]
                    m[j+'_'+lab+'_mature']=b[3]
                    assert b[3]<stamp(info)
                u,v=hx[1][pos]
                a,b=hz[1][pos]
                assert v>0 and b>0
                m[j+'_X']=x*u/v
                m[j+'_Z']=z*a/b
                m[j]=int(z*a>0 and 10*x*u*b<=9*z*a*v)
        m['eligible']=int(supported)
        m['min_dates']=min(v for k,v in m.items() if k.endswith('_days')) if supported else 0
        rows.append(m)
    q=pd.DataFrame(rows)
    # Retain complete regional batches. All incomplete warm-up batches are reported.
    complete=q.groupby('week_end').eligible.transform('min').astype(bool)
    q['eligible_week']=complete.astype(int)
    assert q.loc[complete,'eligible'].eq(1).all()
    if de:
        assert complete.all()
        for k in (0,3):
            part=f[['sample','week_end','region']].merge(pred[pred.k==k],on=['sample','week_end','region'],validate='one_to_one')
            for mode in ['fixed','rolling']:
                for side in ['X','Z']:
                    assert np.allclose(q[mode+str(k)+'_'+side],part[mode+'_'+side],rtol=1e-10,atol=1e-10)
    return q

def evaluate(tag,f,q):
    y,a,b=calls(f)
    cal=frame(tag,f)
    m=q.eligible_week.eq(1).to_numpy()
    visits={'matched':m, 'at_least_26':m & (q.groupby('week_end').min_dates.transform('min').to_numpy()>=26)}
    for subset,valid in visits.items():
        assert valid.any(),tag
        gt=q[valid]
        meta=dict(sample=tag,subset=subset,n=valid.sum(),weeks=gt.week_end.nunique(),excluded=len(f)-valid.sum(),
                  first=gt.week_end.min(),last=gt.week_end.max(),fixed_day=gt.fixed_day.iat[0],min_support=gt.min_dates.min())
        for k,base in [(0,a),(3,b)]:
            e0=asint(base!=y)
            ef=asint(q['fixed'+str(k)].fillna(0).to_numpy()!=y)
            for name,d in [('raw',base),('fixed',q['fixed'+str(k)].fillna(0).to_numpy()),('rolling',q['rolling'+str(k)].fillna(0).to_numpy())]:
                e=asint(d!=y)
                r=dict(**meta,k=k,method=name,fp=e[valid]@(1-y[valid]),fn=e[valid]@y[valid],errors=e[valid].sum(),
                       fp_change=(e[valid]-e0[valid])@(1-y[valid]),fn_change=(e[valid]-e0[valid])@y[valid])
                cal.add(r,'error_pct',e,valid)
                cal.add(r,'vs_raw',e-e0,valid)
                cal.add(r,'vs_fixed',e-ef,valid)
                cal.add(r,'vs_day3',e-asint(b!=y),valid)
                results['S29_results'].append(r)
if __name__=='__main__':
    verifyplan()
    recs=[]
    for tag in order:
        f=take(tag)
        q=factors(tag,f)
        recs.append(q)
        evaluate(tag,f,q)
    pd.concat(recs,ignore_index=True).to_csv(T/'S29_factors.csv',index=False,lineterminator='\n',float_format='%.15g')
    write_tables(results)
    v=pd.DataFrame(results['S29_results'])
    print(v.query('subset=="matched" and sample in ["later_seen","later_unseen","HHS2022","CH21all"] and method=="rolling"')[['sample','k','n','weeks','first','min_support','fp','fn','fp_change','fn_change','vs_raw','vs_raw_lo','vs_raw_hi']].round(3).to_string(index=False))
