"""Recalculate the article results from the portable data, with calendar-level resampling.
Only numpy and pandas are needed. Run with assertions enabled, using Python 3.11+.
"""
from pathlib import Path
import json, hashlib, math
import numpy as np
import pandas as pd
from collections import defaultdict
from fractions import Fraction
assert __debug__
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'data'
T=ROOT/'tables'
T.mkdir(exist_ok=True)
df=pd.read_csv(D/'panel.csv',dtype={'region':str})
pred=pd.read_csv(D/'estimates.csv',dtype={'region':str})
weights=np.load(D/'blocks.npz')
results=defaultdict(list)
order=['seen','unseen','later_seen','later_unseen','HHS2022','CH21all']
assert len(df)==5932 and not df.duplicated(['sample','region','week_end']).any()
def asint(x):return np.asarray(x,dtype=int)
def indicator(x,z,h=10):
    x,z=map(np.asarray,(x,z))
    return ((z>0) & (100*x <= (100-h)*z + (1e-10 if x.dtype.kind=='f' else 0))).astype(int)
def within(y,a,b):
    ea=(a!=y).astype(int)
    eb=(b!=y).astype(int)
    return ea,eb,ea-eb
def metrics(y,a,b):
    ea,eb,g=within(y,a,b)
    u=(1-ea)*eb
    c=ea*(1-eb)
    r=dict(n=len(y),declines=int(y.sum()),flagged=int(a.sum()),day0=int(ea.sum()),day3=int(eb.sum()),
           fp0=int(ea@(1-y)),fn0=int(ea@y),fp3=int(eb@(1-y)),fn3=int(eb@y),correct_fp=int(c@(1-y)),correct_fn=int(c@y),
           new_fp=int(u@(1-y)),new_fn=int(u@y),net=int(g.sum()),gain=100*g.mean())
    assert r['day0']-r['day3']==r['correct_fp']+r['correct_fn']-r['new_fp']-r['new_fn']==r['net']
    return r
def div(x,y):
    a,b=np.broadcast_arrays(x,y)
    return np.divide(a,b,out=np.full(a.shape,np.nan),where=b>0)
def record(row,name,val,boots):
    good=np.asarray(boots)[np.isfinite(boots)]
    ci=np.quantile(good,[.025,.975]) if len(good) else [np.nan,np.nan]
    row.update({name:val,name+'_lo':ci[0],name+'_hi':ci[1],name+'_B':len(good)})
def gen(n,L,seed):
    start=np.random.default_rng(seed).integers(0,n-L+1,size=(2000,math.ceil(n/L)))
    a=(start[:,:,None]+np.arange(L)).reshape(2000,-1)[:,:n]
    m=np.zeros((2000,n))
    np.add.at(m,(np.arange(2000)[:,None],a),1)
    return m
class Calendar:
    def __init__(self,f,w):
        self.dates,self.ix=np.unique(f.week_end.to_numpy(),return_inverse=True)
        self.n=len(self.dates)
        assert np.all(np.diff(np.array(self.dates,dtype='datetime64[D]')).astype(int)==7)
        self.w=np.asarray(w,dtype=float)
        assert self.w.shape==(2000,self.n) and (self.w.sum(1)==self.n).all()
    def week(self,x):return np.bincount(self.ix,weights=np.asarray(x,float),minlength=self.n)
    def ratio(self,u,v):
        x,y=self.week(u),self.week(v)
        return np.r_[div(x.sum(),y.sum()),div(self.w@x,self.w@y)]
    def add(self,r,name,x,mask=None,factor=100):
        if mask is None:mask=np.ones(len(self.ix))
        z=factor*self.ratio(np.where(mask,x,0),mask)
        record(r,name,z[0],z[1:])
    def loo(self,x):
        each=self.week(x)
        om=np.convolve(each,np.ones(4),mode='valid')
        return 100*(each.sum()-om)/(len(x)*(self.n-4)/self.n)
def dates(f):
    return (pd.to_datetime(f.first_release)-pd.to_datetime(f.week_end)).dt.days.to_numpy()
def prob(score,k):
    # Exact tie handling. Scores can be integers or exact rational numbers.
    n=len(score)
    if not k or k==n:return np.repeat(float(k==n),n)
    cut=sorted(score)[k-1]
    below=np.array([v<cut for v in score])
    same=np.array([v==cut for v in score])
    return below.astype(float)+same*(k-below.sum())/same.sum()
def allocate(f,x,z,a,b,ea,eb,budget='observed',aligned=False):
    n=len(f)
    blocks=['week_end'] if aligned else ['week_end','first_release']
    selection=np.zeros((4,n))
    spent=prior=0
    for _,indices in f.groupby(blocks,sort=True).indices.items():
        m=len(indices)
        ai=a[indices]
        prior+=m
        k=ai.sum() if budget=='observed' else (prior*int(budget)+50)//100-spent
        spent+=k
        vals=[Fraction(abs(10*int(u)-9*int(v)),10*int(u)+9*int(v)) if u+v else Fraction(1)
              for u,v in zip(x[indices],z[indices])]
        selection[:,indices]=np.array([np.repeat(k/m,m),prob(1-ai,k),prob(ai,k),prob(vals,k)])
        assert np.allclose(selection[:,indices].sum(axis=1),k)
        if budget=='observed':
            assert (selection[1,indices]==ai).all()
            if 0<k<m:
                gi=(ea-eb)[indices]
                relative=k*(m-k)/m*(gi[ai==1].mean()-gi[ai==0].mean())
                assert np.isclose(relative,(ai-k/m)@gi)
    err=ea-selection*(ea-eb)
    return spent,selection,err
def core(tag,f):
    n=len(f)
    x,z,x3,z3,xr,zr=[f[c].to_numpy() for c in ('X0','Z0','X3','Z3','XR','ZR')]
    y,a,b=indicator(xr,zr),indicator(x,z),indicator(x3,z3)
    ea,eb,g=within(y,a,b)
    ec=asint(indicator(x3,z)!=y)
    ep=asint(indicator(x,z3)!=y)
    vx=(ea-ec+ep-eb)*.5
    vz=(ea-ep+ec-eb)*.5
    assert np.array_equal(vx+vz,g)
    groups=f.groupby(['week_end','first_release'])
    assert groups.ngroups==f.week_end.nunique()
    lags=dates(f)
    de=tag in order[:4]
    for L in (4,2,8):
        cal=Calendar(f,weights[f'{tag}_{L}'])
        r=dict(sample=tag,L=L,weeks=cal.n,regions=f.region.nunique(),start=f.week_end.min(),end=f.week_end.max(),**metrics(y,a,b))
        r.update(mixed_x=ec.sum(),mixed_z=ep.sum())
        for key,item in [('gain',g),('current',vx),('previous',vz),('day0_pct',ea),('day3_pct',eb),
                         ('saved_false',g*(1-y)),('saved_missed',g*y)]:
            cal.add(r,key,item)
        for key,den,num in [('false_per_flag',a,ea),('missed_per_decline',y,ea),('false_per_flag3',b,eb),('missed_per_decline3',y,eb)]:
            cal.add(r,key,num,den)
        results['primary'].append(r)
        for budget in ('observed',30,50,70):
            slots,pr,errs=allocate(f,x,z,a,b,ea,eb,budget)
            rand,flag,neg,near=errs
            v=dict(sample=tag,L=L,budget=budget,n=n,slots=slots,initial=ea.sum(),all=eb.sum(),
                   random=rand.sum(),flag=flag.sum(),other=neg.sum(),near=near.sum())
            for key,val in [('flag_all',flag-eb),('flag_random',flag-rand),('other_random',neg-rand),
                            ('near_random',near-rand),('near_flag',near-flag),('near_all',near-eb)]:
                cal.add(v,key,val)
            for i,kind in enumerate(['random','flag','other','near']):
                v[kind+'_fp']=errs[i]@(1-y)
                v[kind+'_fn']=errs[i]@y
            results['allocation'].append(v)
            if L==4 and budget=='observed':
                for key,vals in [('gain',g),('flag_all',flag-eb),('flag_random',flag-rand),('near_random',near-rand),('near_flag',near-flag)]:
                    loo=cal.loo(vals)
                    results['omit_four'].append(dict(sample=tag,metric=key,draws=len(loo),estimate=100*vals.mean(),
                        minimum=loo.min(),start_at_min=cal.dates[loo.argmin()],maximum=loo.max(),start_at_max=cal.dates[loo.argmax()]))
                for dayidx,t in enumerate(cal.dates):
                    sub=cal.ix==dayidx
                    results['weekly'].append(dict(sample=tag,week_end=t,first_release=f.first_release[sub].iloc[0],
                        **metrics(y[sub],a[sub],b[sub]),flag=flag[sub].sum(),random=rand[sub].sum(),near=near[sub].sum()))
                for k,mask in [('decline',a==1),('other',a==0)]:
                    m=dict(sample=tag,initial=k,reviews=mask.sum(),corrected=(g[mask]==1).sum(),introduced=(g[mask]==-1).sum(),net=g[mask].sum())
                    cal.add(m,'yield_per_100',g,mask)
                    results['directions'].append(m)
        if L!=4:continue
        for j in range(8):
            aj=indicator(f[f'X{j}'],f[f'Z{j}'])
            ej=asint(y!=aj)
            q=dict(sample=tag,k=j,n=n,errors=ej.sum(),fp=ej@(1-y),fn=ej@y)
            cal.add(q,'risk',ej)
            cal.add(q,'gain',ea-ej)
            results['daily'].append(q)
        for j in range(5):
            aa=indicator(f[f'X{j}'],f[f'Z{j}'])
            bb=indicator(f[f'X{j+3}'],f[f'Z{j+3}'])
            q=dict(sample=tag,start_day=j,end_day=j+3,**metrics(y,aa,bb))
            cal.add(q,'gain',within(y,aa,bb)[2])
            results['windows'].append(q)
        # Net count changes for all weeks and for each kind of label transition.
        for events,sub in {'all':np.ones(n,bool),'correct_fp':(g==1)&(y==0),'correct_fn':(g==1)&(y==1),
                           'new_fp':(g==-1)&(y==0),'new_fn':(g==-1)&(y==1)}.items():
            dx,dz=(x3-x)[sub],(z3-z)[sub]
            q=dict(sample=tag,events=events,n=len(dx),weeks=len(np.unique(cal.ix[sub])),
                   lower_x=(dx<0).sum(),same_x=(dx==0).sum(),higher_x=(dx>0).sum(),
                   lower_z=(dz<0).sum(),same_z=(dz==0).sum(),higher_z=(dz>0).sum(),
                   same_both=((dx==0)&(dz==0)).sum(),both_changed=((dx!=0)&(dz!=0)).sum(),
                   x_only=((dx!=0)&(dz==0)).sum(),z_only=((dx==0)&(dz!=0)).sum(),
                   mixed_x_correct=(ec[sub]==0).sum(),mixed_z_correct=(ep[sub]==0).sum())
            for i,si in [(-1,'down'),(0,'flat'),(1,'up')]:
                for j,sj in [(-1,'down'),(0,'flat'),(1,'up')]:q[si+'_'+sj]=((np.sign(dx)==i)&(np.sign(dz)==j)).sum()
            results['revisions'].append(q)
        results['cancellation'].append(dict(sample=tag,n=n,initial_fp=ea@(1-y),initial_fn=ea@y,
            x_fix_fp=((ea==1)&(y==0)&(ec==0)).sum(),x_fix_undone_fp=((ea==1)&(y==0)&(ec==0)&(eb==1)).sum(),
            x_fix_fn=((ea==1)&(y==1)&(ec==0)).sum(),x_fix_undone_fn=((ea==1)&(y==1)&(ec==0)&(eb==1)).sum()))
        good=lags<=2
        assert (f.X_t2.notna().to_numpy()==good).all()
        al=f.loc[good].reset_index(drop=True)
        xa,za,xb,zb=[asint(al[col]) for col in ['X_t2','Z_t2','X_t5','Z_t5']]
        aa,bb=indicator(xa,za),indicator(xb,zb)
        e1,e2,ag=within(y[good],aa,bb)
        subg=np.zeros(n)
        subg[good]=ag
        slots,probs,errs=allocate(al,xa,za,aa,bb,e1,e2,aligned=True)
        q=dict(sample=tag,excluded=(~good).sum(),slots=slots,**metrics(y[good],aa,bb))
        for key,item in [('original',g),('aligned',subg),('shift',subg-g)]:cal.add(q,key,item,good)
        for nm,sval in [('flag_random',errs[1]-errs[0]),('near_random',errs[3]-errs[0]),('near_flag',errs[3]-errs[1])]:
            subvec=np.zeros(n)
            subvec[good]=sval
            cal.add(q,nm,subvec,good)
        results['weekday'].append(q)
        for v in np.unique(lags):results['lag'].append(dict(sample=tag,lag=v,n=int(sum(lags==v)),weeks=len(np.unique(cal.ix[lags==v]))))
        for name,mask in [('0',z==0),('1–9',(z>0)&(z<10)),('10–29',(z>=10)&(z<30)),('30–49',(z>=30)&(z<50)),('50+',z>=50),
                          ('positive',z>0),('10+',z>=10),('drop_last',cal.ix<cal.n-1),('positive_both',(x>0)&(z>0))]:
            if not np.any(mask):continue
            q=dict(sample=tag,stratum=name,weeks=len(np.unique(cal.ix[mask])),**metrics(y[mask],a[mask],b[mask]))
            cal.add(q,'gain',g,mask)
            results['size'].append(q)
        common=f.X60.notna().to_numpy()
        for reference,X,Z,valid in [('same',xr,f.Zsame,np.ones(n,bool)),('28',f.X28,f.Z28,common),('40',xr,zr,common),('60',f.X60,f.Z60,common)]:
            for h in ([10] if reference=='same' else [5,10,15]):
                aa,bb,yy=indicator(x,z,h),indicator(x3,z3,h),indicator(X,Z,h)
                eg=within(yy,aa,bb)[2]
                q=dict(sample=tag,reference=reference,threshold=h,changed_reference=int((yy[valid]!=indicator(xr,zr,h)[valid]).sum()),
                        **metrics(yy[valid],aa[valid],bb[valid]))
                cal.add(q,'gain',eg,valid)
                cal.add(q,'only_all',eg*(1-aa),valid)
                results['sensitivity'].append(q)
        if de:
            for year in sorted(set(t[:4] for t in f.week_end)):
                h=pd.to_datetime(f.week_end)
                mask=((h.dt.year==int(year))&h.dt.isocalendar().week.between(16,45)).to_numpy(bool)
                sub=f[mask]
                assert sub.week_end.nunique()==30
                if year=='2024':w=weights['seen_4']
                else:
                    seed=int(hashlib.sha256(sub.week_end.min().encode()).hexdigest()[:8],16)
                    w=gen(30,4,[20261219,4,seed,30])
                csub=Calendar(sub,w)
                q=dict(sample=tag,year=year,large=int(np.sum(mask&(z>=50))),states_large=f.region[mask&(z>=50)].nunique(),
                       **metrics(y[mask],a[mask],b[mask]))
                csub.add(q,'gain',g[mask])
                results['season'].append(q)
            estimates(tag,f,y,cal)
    return ea,eb,g,y
def estimates(tag,f,y,cal):
    for day in (0,3):
        key=['sample','week_end','region']
        d=f.merge(pred[pred.k==day],on=key,validate='one_to_one',sort=False)
        assert d[key].equals(f[key])
        er={}
        for method in ('raw','fixed','rolling','base','delphi'):
            if method=='raw':
                x,z=d[f'X{day}'],d[f'Z{day}']
            else:x,z=d[method+'_X'],d[method+'_Z']
            a=indicator(x,z)
            e=asint(y!=a)
            er[method]=e
            q=dict(sample=tag,day=day,method=method,n=len(d),fp=e@(1-y),fn=e@y,errors=e.sum())
            cal.add(q,'risk',e)
            cal.add(q,'fp_pct',e*(1-y))
            cal.add(q,'fn_pct',e*y)
            cal.add(q,'vs_raw',e-er['raw'])
            if method=='rolling':cal.add(q,'vs_fixed',e-er['fixed'])
            results['models'].append(q)

def periods(inputs):
    for first in ['seen','unseen']:
        terms=[]
        for i,tag in enumerate([first,'later_'+first]):
            f,ea,eb,g,y=inputs[tag]
            L=4
            cal=Calendar(f,gen(f.week_end.nunique(),L,[20261218,11,L,i]))
            allrows=np.ones(len(f))
            fp=ea*(1-y)
            p=cal.ratio(fp,allrows)
            q=cal.ratio((g==1)*(1-y),fp)
            h=cal.ratio((g==1)*y,allrows)
            u=cal.ratio(g==-1,allrows)
            a=cal.ratio(g,allrows)
            z=asint(f.Z0>=10)
            mix=cal.ratio(z,allrows)
            large=cal.ratio(z*g,z)
            small=cal.ratio((1-z)*g,1-z)
            terms.append((p,q,h,u,a,mix,large,small))
        p,q,h,u,a,m,l,s=terms[0]
        P,Q,H,U,A,M,L,S=terms[1]
        w=(m+M)/2
        items={'opportunity':(p-P)*(q+Q)*.5,'fraction':(q-Q)*(p+P)*.5,
               'rescued_misses':h-H,'new_errors':U-u,'gap':a-A,'standardized_gap':w*(l-L)+(1-w)*(s-S)}
        assert np.allclose(sum(list(items.values())[:4]),a-A,equal_nan=True)
        for name,series in items.items():
            r=dict(sample=first,term=name)
            record(r,'pp',100*series[0],100*series[1:])
            results['period'].append(r)
def main():
    inputs={}
    for tag in order:
        f=df.loc[df['sample']==tag].sort_values(['week_end','region']).reset_index(drop=True)
        inputs[tag]=(f,*core(tag,f))
    periods(inputs)
    for name,rows in results.items():
        pd.DataFrame(rows).to_csv(T/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
    v=pd.DataFrame(results['allocation'])
    print(v[(v.L==4)&(v.budget=='observed')][['sample','n','slots','all','flag','random','near','flag_random','near_random','near_flag','near_flag_lo','near_flag_hi']].round(3).to_string(index=False))
    print('Computed',len(results),'tables from',len(df),'region-weeks.')
if __name__=='__main__':main()
