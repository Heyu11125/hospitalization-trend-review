"""Descriptive HHS decomposition. Both indicators and their scores were known."""
from followup import *
def share(p,uv):
    u,v=uv
    return div(p*u,p*u+(1.-p)*v)
def quantities(g,cal):
    y,a,b=calls(g)
    wrong=(a!=y)
    fixed=wrong&(b==y)
    p=cal.ratio(wrong*y,wrong)
    u=cal.ratio(fixed*y,wrong*y)
    v=cal.ratio(fixed*(1-y),wrong*(1-y))
    simple=cal.ratio(fixed*y,fixed)
    total=share(p,(u,v))
    ok=np.isfinite(total)
    assert ok[0] and np.allclose(simple[ok],total[ok])
    return p,(u,v)
if __name__=='__main__':
    verifyplan()
    c=take('HHS2022')
    f=pd.read_csv(EXT/'flu_panel.csv').sort_values(['week_end','region']).reset_index(drop=True)
    assert c[['week_end','region','first_release']].equals(f[['week_end','region','first_release']])
    for L in (2,4,8):
        cal=Calendar(c,weights['HHS2022_'+str(L)])
        pc,rc=quantities(c,cal)
        pf,rf=quantities(f,cal)
        a,b=share(pc,rc),share(pf,rf)
        x,y=share(pc,rf),share(pf,rc)
        mix=.5*((a-y)+(x-b))
        rates=.5*((a-x)+(y-b))
        assert np.allclose(a-b,mix+rates,equal_nan=True)
        z=dict(observed_gap=a-b,mix_contribution=mix,rate_contribution=rates,
               balanced_covid=share(.5,rc),balanced_flu=share(.5,rf),
               balanced_gap=share(.5,rc)-share(.5,rf))
        for key,val in z.items():
            out=dict(L=L,metric=key)
            record(out,'percent',float(100*val[0]),100*val[1:])
            results['S30_composition'].append(out)
    write_tables(results)
    print(pd.DataFrame(results['S30_composition']).round(3).to_string(index=False))
