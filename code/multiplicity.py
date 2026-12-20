"""S28. A bounded, post hoc family of 34 contrasts. All effects in percentage points."""
from followup import *
def adjust(p):
    idx=np.argsort(p,kind='stable')
    m=len(p)
    holm,bh=np.zeros(m),np.zeros(m)
    holm[idx]=np.minimum(1.,np.maximum.accumulate(np.arange(m,0,-1)*p[idx]))
    bh[idx]=np.minimum(1.,np.minimum.accumulate((m*p[idx]/np.arange(1,m+1))[::-1])[::-1])
    return holm,bh
def ten_thousand(tag,f):
    cal=frame(tag,f)
    cluster={'seen':0,'unseen':0,'later_seen':1,'later_unseen':1,'HHS2022':2,'CH21all':3}[tag]
    n=cal.n
    r=np.random.default_rng([20261219,28,4,cluster])
    start=r.integers(0,n-3,size=(8000,math.ceil(n/4)))
    idx=(start[:,:,None]+np.arange(4)).reshape(8000,-1)[:,:n]
    b=np.zeros((8000,n))
    np.add.at(b,(np.arange(8000)[:,None],idx),1)
    cal.w=np.vstack([cal.w,b])
    assert cal.w.shape==(10000,n) and (cal.w.sum(1)==n).all()
    return cal
def check(kind,tag,vec,known):
    point=vec[0]
    assert np.isclose(point,known,atol=1e-7,rtol=0),(kind,tag,known,point)
    reps=vec[1:]
    use=reps[np.isfinite(reps)]
    hit=sum(np.abs(use-point)>=abs(point)-1e-10)
    p=(1+hit)/(1+len(use))
    q=dict(contrast=kind,sample=tag,p_boot=p,tail_count=hit)
    record(q,'pp',point,use)
    info.append(q)
if __name__=='__main__':
    verifyplan()
    info=[]
    prim=pd.read_csv(T/'primary.csv').query('L==4').set_index('sample')
    policy=pd.read_csv(T/'allocation.csv').query('L==4 and budget=="observed"').set_index('sample')
    aligned=pd.read_csv(T/'weekday.csv').set_index('sample')
    fit=pd.read_csv(T/'models.csv').query('method=="rolling"').set_index(['sample','day'])
    ratios=pd.read_csv(T/'S29_factors.csv',dtype={'region':str})
    comp=pd.read_csv(T/'period.csv').query('sample=="seen"').set_index('term')
    groups={}
    for tag in order:
        f=take(tag)
        y,a,b=calls(f)
        ea,eb,g=within(y,a,b)
        n=len(f)
        cal=ten_thousand(tag,f)
        valid=np.ones(n)
        def draw(x,ok=valid):
            return 100*cal.ratio(np.where(ok,x,0),ok)
        check('day0_minus_day3',tag,draw(g),prim.loc[tag,'gain'])
        _,_,err=allocate(f,asint(f.X0),asint(f.Z0),a,b,ea,eb)
        check('declines_minus_random',tag,draw(err[1]-err[0]),policy.loc[tag,'flag_random'])
        check('closest_minus_declines',tag,draw(err[3]-err[1]),policy.loc[tag,'near_flag'])
        a2,b2=indicator(f.X_t2,f.Z_t2),indicator(f.X_t5,f.Z_t5)
        check('aligned_minus_origin',tag,draw(within(y,a2,b2)[2]-g,f.X_t2.notna().to_numpy()),aligned.loc[tag,'shift'])
        if tag in order[:4]:
            q=f[['region','week_end']].merge(ratios[ratios['sample']==tag],on=['region','week_end'],validate='one_to_one')
            for k in [0,3]:
                key=str(k)
                e=asint(q['rolling'+key]!=y)-asint(q['fixed'+key]!=y)
                check('rolling_minus_fixed_day'+key,tag,draw(e),fit.loc[(tag,k),'vs_fixed'])
        if tag in ['seen','later_seen']:
            z=asint(f.Z0>=10)
            groups[tag]=(draw(g),draw(z)/100,draw(g,z),draw(g,1-z))
    (g,m,l,s),(G,M,L,S)=groups['seen'],groups['later_seen']
    w=(m+M)/2
    check('period_gap','development',g-G,comp.loc['gap','pp'])
    check('size_standardized_gap','development',w*(l-L)+(1-w)*(s-S),comp.loc['standardized_gap','pp'])
    q=pd.DataFrame(info)
    assert len(q)==34
    q['p_holm'],q['q_BH']=adjust(q.p_boot.to_numpy())
    assert np.all(q.p_holm+1.e-14>=q.p_boot)
    q['below_05']=q.p_boot<.05
    q['holm_below_05']=q.p_holm<.05
    q['BH_below_05']=q.q_BH<.05
    q.to_csv(T/'S28_family.csv',index=False,float_format='%.12g',lineterminator='\n')
    print(q[['contrast','sample','pp','pp_lo','pp_hi','p_boot','p_holm','q_BH']].round(4).to_string(index=False))
    print('Below 0.05',q[['below_05','holm_below_05','BH_below_05']].sum().to_dict())
