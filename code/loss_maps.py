"""S24. Evaluate fixed lists of historical rules using transparent cost conventions.
The observed best and second best are selected on each grid cell. Intervals comparing them
are descriptive only, not simultaneous inference or post-selection guarantees.
"""
from followup import *
import gzip
rat=np.geomspace(.25,4.,81)
wait=np.linspace(0,.04,81)
X,Y=np.meshgrid(rat,wait)
grid=np.stack([np.ones(X.size),X.ravel(),Y.ravel()],axis=1)
factor=pd.read_csv(T/'S29_factors.csv',dtype={'region':str})
plans=pd.read_csv(EXT/'archived_actions.csv',dtype={'region':str})
def evaluate(tag,f):
    cal=frame(tag,f)
    y,a,b=calls(f)
    d7=indicator(f.X7,f.Z7)
    ea,eb,g=within(y,a,b)
    er=pd.merge(f[['week_end','region']],factor[factor['sample']==tag],on=['week_end','region'],validate='one_to_one')
    n=len(f)
    one=np.ones(n)
    match=er.eligible_week.eq(1).to_numpy()
    _,pr,err=allocate(f,asint(f.X0),asint(f.Z0),a,b,ea,eb)
    rules={'now':(ea,0*one),'day3':(eb,3*one),'day7':(abs(d7-y),7*one),'declines':(ea-a*g,3*a),
           'ratio0':(abs(er.rolling0.fillna(0).to_numpy()-y),0*one),
           'ratio3':(abs(er.rolling3.fillna(0).to_numpy()-y),3*one),'closest':(err[3],3*pr[3])}
    sets=[('reported',4,np.ones(n,dtype=bool)),('ratios',6,match),('plus_closest',7,match)]
    for group,m,ok in sets:
        keys=np.array(list(rules)[:m])
        est=[]
        for k in keys:
            e,d=rules[k]
            v=np.vstack([cal.ratio(xx*ok,ok) for xx in (e*(1-y),e*y,d)])
            est.append(v)
            results['S24_components'].append(dict(sample=tag,menu=group,n=ok.sum(),rule=k,
                 FP=(e*ok)@(1-y),FN=(e*ok)@y,total_days=(d*ok).sum(),loss_equal_002=(e[ok]+.02*d[ok]).mean()))
        zz=np.stack(est,axis=0)
        vals=zz[:,:,0]@grid.T
        # Round only below the numerical tolerance for deterministic tie handling.
        ranks=np.argsort(np.round(vals,13),axis=0,kind='stable')
        i,j=ranks[:2]
        col=np.arange(len(grid))
        best,runner=vals[i,col],vals[j,col]
        assert (best-runner<=1.e-12).all()
        delta=runner-best
        lo=np.empty(len(grid))
        hi=np.empty(len(grid))
        ns=np.zeros(len(grid),int)
        for left,right in set(zip(i,j)):
            at=np.where((i==left)&(j==right))[0]
            boot=zz[right,:,1:]-zz[left,:,1:]
            boot=boot[:,np.isfinite(boot).all(axis=0)]
            ns[at]=boot.shape[1]
            for off in range(0,len(at),300):
                aidx=at[off:off+300]
                draws=grid[aidx]@boot
                lo[aidx],hi[aidx]=np.quantile(draws,[.025,.975],axis=1)
        for z in col:
            maps.append((tag,group,int(ok.sum()),grid[z,1],grid[z,2],keys[i[z]],keys[j[z]],best[z],max(delta[z],0),lo[z],hi[z],ns[z],int(lo[z]<=1e-12 and hi[z]>=-1e-12),int(abs(delta[z])<=1.e-12)))
    if tag not in order[:4]:return
    for l in [0,.005,.01,.02,.04]:
        plan=f.merge(plans[(plans['sample']==tag)&(plans.cost==l)],on=['sample','region','week_end'],validate='one_to_one')
        assert len(plan)==n
        dd={}
        for name in ['adaptive','simple']:
            k=asint(plan[name])
            e=np.zeros(n)
            assert set(k)<=set([0,1,3,7])
            for j in [0,1,3,7]:
                st=k==j
                e[st]=np.abs(indicator(plan['X'+str(j)],plan['Z'+str(j)])-y)[st]
            dd[name]=(e,k)
        for r in [.25,.5,1,2,4]:
            v={}
            for name,(e,k) in dd.items():
                v[name]=e*(1-y)+r*e*y+l*k
            record0=dict(sample=tag,miss_cost=r,delay_cost=l,n=n,adaptive=v['adaptive'].mean(),simple=v['simple'].mean(),
                         adaptive_days=dd['adaptive'][1].sum(),simple_days=dd['simple'][1].sum())
            cal.add(record0,'adaptive_minus_simple',v['adaptive']-v['simple'],factor=1)
            results['S24_reprice'].append(record0)
if __name__=='__main__':
    verifyplan()
    maps=[]
    for tag in order:
        evaluate(tag,take(tag))
        print('Computed all menus',tag,flush=True)
    h=pd.DataFrame(maps,columns='sample menu n miss_cost day_cost best second loss difference lo hi valid includes_zero tie'.split())
    h.to_csv(T/'S24_maps.csv.gz',index=False,float_format='%.12g',lineterminator='\n',compression={'method':'gzip','mtime':0,'compresslevel':6})
    write_tables(results)
    print(h.query('miss_cost==1 and day_cost==0.02')[['sample','menu','n','best','second','loss','difference','lo','hi','includes_zero']].round(4).to_string(index=False))
