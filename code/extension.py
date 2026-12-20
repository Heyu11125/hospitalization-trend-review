"""Explicit sensitivity experiments for the revision. All ranks are computed from the first reading."""
from analyse import *
from datetime import date
import gzip

def review_curve(tag,f):
    x,z,x3,z3,xr,zr=[f[c].to_numpy() for c in ('X0','Z0','X3','Z3','XR','ZR')]
    y,a,b=indicator(xr,zr),indicator(x,z),indicator(x3,z3)
    ea,eb,g=within(y,a,b)
    cal=Calendar(f,weights[f'{tag}_4'])
    for budget in range(0,101,5):
        slots,pr,err=allocate(f,x,z,a,b,ea,eb,budget)
        rand,positive,negative,near=err
        q=dict(sample=tag,capacity=budget,slots=slots,n=len(f))
        for name,ev in zip(('random','flag','other','near'),err):
            q[name+'_fp']=ev@(1-y)
            q[name+'_fn']=ev@y
            cal.add(q,name,ev)
        cal.add(q,'near_flag',near-positive)
        cal.add(q,'near_random',near-rand)
        cal.add(q,'flag_random',positive-rand)
        results['capacity'].append(q)
    slots,pr,err=allocate(f,x,z,a,b,ea,eb,'observed')
    for w in (0.25,.5,1,2,3,4,5):
        q=dict(sample=tag,fp_cost=w,slots=slots,n=len(f))
        price=w*(1-y)+y
        for name,ev in zip(('random','flag','other','near'),err):cal.add(q,name,ev*price)
        cal.add(q,'near_flag',(err[3]-err[1])*price)
        cal.add(q,'flag_random',(err[1]-err[0])*price)
        results['cost'].append(q)
    for k in range(len(f)):
        s=f.iloc[k]
        q=dict(sample=tag,week_end=s.week_end,region=s.region,x0=x[k],z0=z[k],x3=x3[k],z3=z3[k],
               initial=a[k],day3=b[k],ref=y[k],gain=g[k],pflag=pr[1,k],prandom=pr[0,k],pnear=pr[3,k],
               margin0=10*x[k]-9*z[k],margin3=10*x3[k]-9*z3[k],iso_week=date.fromisoformat(s.week_end).isocalendar().week)
        for j in ['0','3']:
            den=10*q['x'+j]+9*q['z'+j]
            q['relative'+j]=q['margin'+j]/den if den else np.nan
        q['transition']=('stable_correct' if ea[k]==0 else ('stable_fp' if y[k]==0 else 'stable_fn')) if g[k]==0 else (
             ('correct_fp' if y[k]==0 else 'correct_fn') if g[k]==1 else ('new_fp' if y[k]==0 else 'new_fn'))
        results['transitions'].append(q)
    # Robustness of the relative cutoff-based priority to alternative event definitions.
    valid=f.X60.notna().to_numpy()
    for threshold in [5,10,15]:
        a2,b2=indicator(x,z,threshold),indicator(x3,z3,threshold)
        # Hold the reference sample fixed across ages. All regions in a retained week are included.
        assert all((valid[h].all() or (~valid[h]).all()) for h in f.groupby('week_end').indices.values())
        sel=np.zeros(len(f))
        rnd=np.zeros(len(f))
        for ids in f.groupby(['week_end','first_release']).indices.values():
            k=sum(a2[ids])
            ls=[]
            for u,v in zip(x[ids],z[ids]):
                numerator=abs(100*int(u)-(100-threshold)*int(v))
                denominator=100*int(u)+(100-threshold)*int(v)
                ls.append(Fraction(numerator,denominator) if denominator else Fraction(1))
            sel[ids]=prob(ls,k)
            rnd[ids]=k/len(ids)
        if threshold==10:assert np.allclose(sel,pr[3])
        for age in ['28','R','60']:
            test=indicator(f['X'+age],f['Z'+age],threshold)
            v=within(test,a2,b2)[2]
            data=dict(sample=tag,threshold=threshold,age=40 if age=='R' else int(age),n=valid.sum(),slots=a2[valid].sum())
            cal.add(data,'near_flag',(a2-sel)*v,valid)
            cal.add(data,'flag_random',(rnd-a2)*v,valid)
            cal.add(data,'near_random',(rnd-sel)*v,valid)
            results['policy_grid'].append(data)
    # All user-defined cohorts are kept. No method was trained on these observations.
    for name,m in [('first_half',cal.ix<cal.n//2),('second_half',cal.ix>=cal.n//2),
                   ('Z_ge10',z>=10),('Z_positive',z>0),('X_and_Z_positive',(x>0)&(z>0))]:
        q=dict(sample=tag,subset=name,n=m.sum(),slots_if_flag=a[m].sum(),slots_if_near=pr[3,m].sum())
        # Preserve equal capacity within each filtered release batch for a new subcohort comparison.
        slots2,pr2,err2=allocate(f[m].reset_index(drop=True),x[m],z[m],a[m],b[m],ea[m],eb[m],'observed')
        q['slots_reallocated']=slots2
        for key,qval in [('near_flag',err2[3]-err2[1]),('near_random',err2[3]-err2[0]),('flag_random',err2[1]-err2[0])]:
            u=np.zeros(len(f))
            u[m]=qval
            cal.add(q,key,u,m)
        results['subsets'].append(q)
    # Alternative, scale-free rankings. No calibration and no tuning of their weights.
    variants={'absolute':lambda u,v:abs(10*u-9*v),
              'relative_previous':lambda u,v:Fraction(abs(10*u-9*v),v) if v else math.inf,
              'relative_symmetric':lambda u,v:Fraction(abs(10*u-9*v),10*u+9*v) if u+v else 1}
    for method,fn in variants.items():
        pp=np.zeros(len(f))
        for ids in f.groupby(['week_end','first_release']).indices.values():
            pp[ids]=prob([fn(int(x[j]),int(z[j])) for j in ids],int(sum(a[ids])))
        q=dict(sample=tag,method=method,slots=slots,n=len(f),errors=float((ea-pp*g).sum()))
        cal.add(q,'minus_flag',(a-pp)*g)
        cal.add(q,'minus_random',(pr[0]-pp)*g)
        results['other_rankings'].append(q)
    # A simple accounting of why the margin comparison has its sign.
    for kind,vec in [('gained_reviews',np.maximum(pr[3]-a,0)),('lost_reviews',np.maximum(a-pr[3],0)),('common_reviews',np.minimum(pr[3],a))]:
        q=dict(sample=tag,kind=kind,slots=vec.sum(),fixed_fp=(vec*(g==1))@(1-y),fixed_fn=(vec*(g==1))@y,
               introduced_fp=(vec*(g==-1))@(1-y),introduced_fn=(vec*(g==-1))@y,net=vec@g)
        results['exchange'].append(q)

if __name__=='__main__':
    for tag in order:
        f=df[df['sample']==tag].sort_values(['week_end','region']).reset_index(drop=True)
        review_curve(tag,f)
    for name,rows in results.items():
        pd.DataFrame(rows).to_csv(T/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
    print(len(results['capacity']),'capacity scenarios and',len(results['policy_grid']),'sensitivity contrasts')
    print(pd.DataFrame(results['exchange']).query('sample=="HHS2022"').to_string(index=False))
