"""Post hoc week-boundary experiment. Run without arguments on the included panel.
Rebuild with --reconstruct as a second argument after the original project path.
"""
import sys
from analyse import *
from datetime import date
def reconstruct():
    import rebuild_archives as ra
    lookup=np.load(ra.B/'S14/history.npz')
    calendar=lookup['v']
    idx={d:i for i,d in enumerate(lookup['dates'])}
    def germany(s,t,cut):
        k=idx[cut]-idx[t]
        assert 0<=k<=40
        v=calendar[idx[t],k,int(s)-1]
        return int(v) if v>=0 else None
    panels=[]
    for j,tag in enumerate(order):
        read=germany if j<4 else ra.us() if j==4 else ra.swiss()
        g=df.loc[df['sample']==tag].sort_values(['week_end','region'])
        for rec in g.itertuples():
            if rec.week_end==g.week_end.iloc[0]:continue
            for w in range(7):
                t=ra.day(rec.week_end,w-6)
                prev=ra.day(t,-7)
                assert date.fromisoformat(t).weekday()==w
                def pair(k):
                    cut=ra.day(t,k)
                    return read(rec.region,t,cut),read(rec.region,prev,cut)
                lag=next((k for k in range(8) if None not in pair(k)),None)
                x,z=pair(lag) if lag is not None else (None,None)
                xb,zb=pair(lag+3) if lag is not None else (None,None)
                u,v=read(rec.region,t,ra.day(t,40)),read(rec.region,prev,ra.day(prev,40))
                f=ra.day(t,lag) if lag is not None else ''
                if w==6:assert (x,z,xb,zb,u,v,f)==(rec.X0,rec.Z0,rec.X3,rec.Z3,rec.XR,rec.ZR,rec.first_release)
                panels.append(dict(sample=tag,week_end=rec.week_end,region=rec.region,end=t,wd=w,first_release=f,
                                  x=x,z=z,xb=xb,zb=zb,xr=u,zr=v))
        print('Reconstructed',tag,flush=True)
    ra.write(D/'week_endings.csv',panels)
def calculate():
    a=pd.read_csv(D/'week_endings.csv',dtype={'region':str})
    assert not a.duplicated(['sample','week_end','region','wd']).any()
    for tag in order:
        g=df[df['sample']==tag].sort_values(['week_end','region']).reset_index(drop=True)
        c=Calendar(g,weights[tag+'_4'])
        p=a[a['sample']==tag].copy()
        validcols=['x','z','xb','zb','xr','zr','first_release']
        nregions=g.region.nunique()
        use=p[validcols].notna().all(axis=1).groupby(p.week_end).sum()
        common=use.index[use==7*nregions]
        valid=g.week_end.isin(common).to_numpy()
        subset=p[p.week_end.isin(common)]
        assert valid.sum()>0
        rows=[]
        for w in range(7):
            z=subset[subset.wd==w].sort_values(['week_end','region']).reset_index(drop=True)
            assert z.week_end.tolist()==g.week_end[valid].tolist() and z.region.tolist()==g.region[valid].tolist()
            x0,z0,x3,z3,xr,zr=[asint(z[col]) for col in validcols[:6]]
            y,a0,a3=indicator(xr,zr),indicator(x0,z0),indicator(x3,z3)
            ea,eb,e=within(y,a0,a3)
            slots,pr,vals=allocate(z,x0,z0,a0,a3,ea,eb)
            q=dict(sample=tag,weekday='Mon Tue Wed Thu Fri Sat Sun'.split()[w],anchors=len(common),
                   removed_first=1,removed_incomplete=len(use)-len(common),slots=slots,**metrics(y,a0,a3))
            for nm,s in [('gain',e),('near_flag',vals[3]-vals[1]),('flag_random',vals[1]-vals[0])]:
                v=np.zeros(len(g))
                v[valid]=s
                c.add(q,nm,v,valid)
            rows.append((q,e,vals[3]-vals[1]))
        for q,e,t in rows:
            for key,val in [('gain_vs_sunday',e-rows[6][1]),('allocation_vs_sunday',t-rows[6][2])]:
                v=np.zeros(len(g))
                v[valid]=val
                c.add(q,key,v,valid)
            results['week_endings'].append(q)
    res=pd.DataFrame(results['week_endings'])
    res.to_csv(T/'week_endings.csv',index=False,float_format='%.12g',lineterminator='\n')
    print(res[['sample','weekday','n','gain','correct_fp','correct_fn','near_flag']].round(3).to_string(index=False))
if __name__=='__main__':
    if '--reconstruct' in sys.argv:reconstruct()
    calculate()
