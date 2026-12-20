"""Historical secondary comparison. The original RKI results were already known.
Keep the original eligibility mask for the archive's adjusted series, not a future value.
Add the paired rolling estimate on the day 3 common sample.
"""
from followup import *
verifyplan()
src=pd.read_csv(EXT/'official.csv',dtype={'region':str})
assert src.shape[0]==6208 and (src.published<=src['asof']).all()
assert np.array_equal(src.valid,src[['officialX','officialZ']].notna().all(axis=1).astype(int))
factors=pd.read_csv(T/'S29_factors.csv',dtype={'region':str})
for tag in order[2:4]:
    f=take(tag)
    cal=frame(tag,f)
    y,a,b=calls(f)
    rolling=f[['region','week_end']].merge(factors[factors['sample']==tag],on=['region','week_end'],validate='one_to_one')
    for k in [0,1,3,7]:
        x=f[['region','week_end','first_release']].merge(src[src.k==k],on=['region','week_end'],validate='one_to_one')
        assert len(x)==len(f) and np.array_equal(x.rawX,f['X'+str(k)]) and np.array_equal(x.rawZ,f['Z'+str(k)])
        assert (pd.to_datetime(x['asof'])-pd.to_datetime(x.first_release)).dt.days.eq(k).all()
        use=x.valid.eq(1).to_numpy()
        raw=indicator(x.rawX,x.rawZ)
        official=indicator(x.officialX,x.officialZ)
        for method,score in [('raw',raw),('official',official)]+([('rolling',asint(rolling['rolling3']))] if k==3 else []):
            e=asint(y!=score)
            r=dict(sample=tag,day=k,method=method,all=len(f),n=sum(use),weeks=x[use].week_end.nunique(),
                   fp=sum(e[use]*(1-y[use])),fn=sum(e[use]*y[use]),errors=sum(e[use]))
            if r['weeks']>=8:
                for name,v in [('risk',e),('vs_raw',e-asint(y!=raw)),('vs_official',e-asint(y!=official))]:cal.add(r,name,v,use)
            results['official_matched'].append(r)
write_tables(results)
g=pd.DataFrame(results['official_matched'])
print(g.query('day==3')[['sample','method','n','fp','fn','errors','vs_raw','vs_raw_lo','vs_raw_hi','vs_official','vs_official_lo','vs_official_hi']].round(4).to_string(index=False))
