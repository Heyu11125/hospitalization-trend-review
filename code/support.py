"""Extra support diagnostics after S32-S39. No model selection or new tests.
Conditioning on initial errors, the declaration reveals the error type. Use
pre-existing size groups and calendar quarters to describe the common support.
"""
from revision import *
def describe():
    prereq()
    cal=calendar('HHS2022',panel('HHS2022'))
    sums={}
    for tag in ALL+['train','validation']:
        if tag in ALL:f=panel(tag)
        else:f=rd(V/'de_fit.csv' if tag=='train' else EXT/'validation.csv')
        y,a,b=calls(f)
        ea,eb,d=within(y,a,b)
        lag=dates(f)
        results['S35_support'].append(dict(sample=tag,n=len(f),lag_above_one=sum(lag>1),zero_previous=sum(f.Z0==0),
             corrections=sum(d==1),new_errors=sum(d==-1),initial_false=ea@(1-y),initial_miss=ea@y))
        if tag not in ('HHS2022',FLU):continue
        quarter=pd.to_datetime(f.week_end).dt.quarter.to_numpy()
        band=np.digitize(f.Z0,[1,10,30,50])
        for name,u in [('quarter',quarter),('size',band),('joint',10*quarter+band)]:
            sums[name,tag]={}
            for k in sorted(set(u)):
                rows=(u==k)
                den=cal.week(ea*rows)
                num=cal.week(ea*y*rows)
                sums[name,tag][k]=(np.r_[num.sum(),cal.w@num],np.r_[den.sum(),cal.w@den])
                results['S34_cells'].append(dict(stream=tag,margin=name,cell=k,n=sum(rows),missed=int(num.sum()),errors=int(den.sum())))
    for name in ('quarter','size','joint'):
        u,v=sums[name,'HHS2022'],sums[name,FLU]
        ix=[k for k in sorted(set(u)&set(v)) if u[k][1][0]>0 and v[k][1][0]>0]
        inputs=np.array([[s[k] for k in ix] for s in [u,v]])
        num,den=inputs[:,:,0,:],inputs[:,:,1,:]
        proportions=div(num,den)
        total=den.sum(1)
        # Fixed set of cells. Missing supported cells in a draw make the entire draw undefined.
        w=div(den,total[:,None,:]).mean(0)
        adj=(w[None,:,:]*proportions).sum(axis=1)
        adj[:,(den==0).any(axis=(0,1))]=np.nan
        q=dict(margin=name,cells=len(ix),covid_errors=int(total[0,0]),flu_errors=int(total[1,0]),
               covid_omitted=288-int(total[0,0]),flu_omitted=267-int(total[1,0]))
        for lab,vec in [('covid',adj[0]),('flu',adj[1]),('gap',adj[0]-adj[1])]:pct(q,lab,vec)
        results['S34_mix_support'].append(q)
    write_tables(results)
    print(pd.DataFrame(results['S34_mix_support']).round(3).to_string(index=False))
    print(pd.DataFrame(results['S35_support']).to_string(index=False))
if __name__=='__main__':describe()
