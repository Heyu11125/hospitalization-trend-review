"""S30 extension after flu results. Same 50 states, weeks AND first-release dates.
Compare conditional composition and total yield while keeping the outcomes separate."""
from followup import *
if __name__=='__main__':
    verifyplan()
    u=take('HHS2022')
    h=pd.read_csv(EXT/'flu_panel.csv').sort_values(['week_end','region']).reset_index(drop=True)
    for name in ['region','week_end','first_release']:assert np.array_equal(u[name],h[name])
    cal=frame('HHS2022',u)
    series=[]
    for label,g in [('covid',u),('influenza',h)]:
        y,a,b=calls(g)
        ea,eb,r=within(y,a,b)
        resolved=(r==1)
        c=resolved*y
        x=(g.X3-g.X0).to_numpy()
        q=dict(stream=label,n=len(y),current_lower=sum(x<0),corrected=sum(resolved),fixed_miss=sum(c),
               lower_when_miss=sum(c*(x<0)),total_misses=sum(ea*y),total_false=sum(ea*(1-y)),
               weeks_corrected=np.unique(cal.ix[resolved]).size,weeks_missed=np.unique(cal.ix[c==1]).size)
        for t in range(cal.n):
            m=cal.ix==t
            results['S30_weekly'].append(dict(stream=label,week_end=cal.dates[t],first_release=g.first_release[m].iat[0],
                      fixed_misses=int(c[m].sum()),withdrawn=int(sum(resolved[m])-sum(c[m])),new=int(sum(r[m]==-1)),net=int(r[m].sum())))
        obs={'gain':cal.ratio(r,np.ones(len(g))),'misses_among_corrections':cal.ratio(c,resolved),
             'misses_among_initial_errors':cal.ratio(ea*y,ea),'fraction_misses_fixed':cal.ratio(c,ea*y),
             'fraction_false_fixed':cal.ratio(resolved*(1-y),ea*(1-y)),'current_down':cal.ratio((x<0).astype(int),np.ones(len(g)))}
        for k,v in obs.items():record(q,k,v[0]*100,v[1:]*100)
        series.append(obs)
        results['S30_paired'].append(q)
    diff=dict(stream='covid_minus_influenza',n=len(u))
    for key in series[0]:
        z=100*(series[0][key]-series[1][key])
        record(diff,key,z[0],z[1:])
    results['S30_paired'].append(diff)
    write_tables(results)
    print(pd.DataFrame(results['S30_paired']).round(3).T.to_string())
