"""S35. Exploratory historical transfer, not an independently selected test.
Ridge multinomial logit, only six day-zero features. Uses the fixed chronology in S32-S40.
"""
from revision import *
labels=['declaration','signed','absolute','log_size','zero_previous','age']
def design(f):
    x,z=asint(f.X0),asint(f.Z0)
    lag=dates(f)
    assert (lag>=0).all()
    s=div(10*x-9*z,10*x+9*z)
    return np.column_stack((indicator(x,z),np.nan_to_num(s,nan=0.),np.nan_to_num(abs(s),nan=1.),
                            np.log1p(x+z),asint(z==0),np.minimum(2,lag)))
def responses(f):
    y,a,b=calls(f)
    g=within(y,a,b)[2]
    return np.column_stack((g==1,g==-1,g==0)).astype(float)
def soft(eta):
    z=np.column_stack((eta,np.zeros(len(eta))))
    w=np.exp(z-z.max(axis=1,keepdims=True))
    return w/w.sum(1,keepdims=True)
def solve(X,Y,offset,ridge):
    # Free columns are "corrected" and "new". The reference logit is zero.
    B=np.zeros((X.shape[1],2))
    def loss(b):
        z=np.column_stack((offset+X@b,np.zeros(len(X))))
        return (np.logaddexp.reduce(z,axis=1)-np.sum(z*Y,axis=1)).sum()+.5*np.sum(ridge[:,None]*b*b)
    for it in range(100):
        p=soft(offset+X@B)[:,:2]
        grad=X.T@(p-Y[:,:2])+ridge[:,None]*B
        if abs(grad).max()<1e-8:break
        H=np.block([[X.T@(X*(p[:,i]*((i==j)-p[:,j]))[:,None]) for j in range(2)] for i in range(2)])
        H+=np.diag(np.tile(ridge,2))
        step=np.linalg.solve(H,grad.T.ravel()).reshape(2,-1).T
        rate=1.
        while rate>1e-9 and loss(B-rate*step)>loss(B)+1e-11:rate*=.5
        B-=rate*step
    assert np.max(abs(grad))<1e-7
    return B
def fit():
    t,v=rd(V/'de_fit.csv'),rd(EXT/'validation.csv')
    assert (len(t),len(v))==(1068,348) and t.available_on.max()<v.first_release.min()
    assert str((pd.to_datetime(v.week_end).max()+pd.Timedelta(days=40)).date())<take('seen').first_release.min()
    assert not (set(t.region)|set(v.region)) & {'02','06','09','15'}
    mu,sd=design(t).mean(0),design(t).std(0)
    sd[sd==0]=1
    def mat(f,intercept=False):
        x=np.ones((len(f),1))
        return x if intercept else np.column_stack((x,(design(f)-mu)/sd))
    coefs=[]
    for base in (False,True):
        x=mat(t,base)
        b=solve(x,responses(t),np.zeros((len(x),2)),np.r_[1.e-6,np.ones(x.shape[1]-1)])
        center=solve(np.ones((len(v),1)),responses(v),mat(v,base)@b,np.ones(1))
        for j,name in enumerate((['constant']+labels)[:len(b)]):
            results['S35_fit'].append(dict(model='intercept' if base else 'ridge',feature=name,mean=mu[j-1] if j else 0,sd=sd[j-1] if j else 1,
               correct=b[j,0],new_error=b[j,1],offset_correct=center[0,0] if not j else 0,offset_new=center[0,1] if not j else 0))
        b[0]+=center[0]
        coefs.append(b)
    return lambda f: (soft(mat(f)@coefs[0]),soft(mat(f,True)@coefs[1]))
def evaluate(tag,f,fn):
    keys=['region','week_end','first_release','X0','Z0']
    p,base=fn(f[keys])
    val=np.round(p[:,0]-p[:,1],12)
    y,a,b=calls(f)
    ea,eb,g=within(y,a,b)
    Y=responses(f)
    assert np.allclose(p.sum(1),1)
    cal=calendar(tag,f)
    q=dict(sample=tag,n=len(g),corrections=int(Y[:,0].sum()),introduced=int(Y[:,1].sum()),net=int(g.sum()))
    for nm,pr in [('model',p),('null',base)]:
        e=((pr-Y)**2).sum(axis=1)
        cal.add(q,'brier_'+nm,e,factor=1)
        if nm=='model':point=e.copy()
        else:
            ratio=cal.ratio(point,e)
            pct(q,'skill',1-ratio,m=1)
            cal.add(q,'brier_difference',point-e,factor=1)
        for j,lab in enumerate(['correct','introduced']):
            q[nm+'_'+lab]=pr[:,j].mean()
            q[nm+'_bs_'+lab]=np.mean((pr[:,j]-Y[:,j])**2)
    cal.add(q,'calibration_gap',val-g)
    results['S35_scores'].append(q)
    for k,u,ev in [('gain',val,g),('correction',p[:,0],Y[:,0]),('new',p[:,1],Y[:,1])]:
        cuts=np.array([-.0000000001,.025,.05,.1,.2,.4,.6]) if k=='gain' else np.array([.025,.05,.1,.2,.4,.6])
        bins=np.searchsorted(cuts,u,side='right')
        for j in np.unique(bins):
            use=bins==j
            r=dict(sample=tag,metric=k,bin=j,n=int(use.sum()),weeks=len(np.unique(cal.ix[use])),predicted=u[use].mean())
            cal.add(r,'observed',ev,use,factor=1)
            results['S35_calibration'].append(r)
    detail=f[keys].copy()
    detail.insert(0,'sample',tag)
    detail['p_correct']=p[:,0];detail['p_new']=p[:,1];detail['expected_net']=val;detail['actual_net']=g
    for level in ['observed',25,50,75]:
        K,sel,err=allocate(f,asint(f.X0),asint(f.Z0),a,b,ea,eb,level)
        priority=np.zeros(len(f))
        for _,ii in f.groupby(['week_end','first_release'],sort=True).indices.items():
            k=int(round(sel[0,ii].sum()))
            priority[ii]=prob(-val[ii],k)
            assert np.isclose(priority[ii].sum(),k)
        assert np.isclose(priority.sum(),K)
        e=ea-priority*g
        detail['selection_'+str(level)]=priority
        for L in [4,2,8]:
            cal=calendar(tag,f,L)
            q=dict(sample=tag,budget=level,L=L,n=len(f),slots=K,model_errors=e.sum(),model_fp=e@(1-y),model_fn=e@y)
            cal.add(q,'model_risk',e)
            for lab,z in [('random',err[0]),('declines',err[1]),('closest',err[3])]:
                q[lab]=z.sum()
                cal.add(q,'minus_'+lab,e-z)
            results['S35_policy'].append(q)
    return detail
if __name__=='__main__':
    prereq()
    fn=fit()
    z=pd.concat([evaluate(tag,panel(tag),fn) for tag in ALL])
    z.to_csv(T/'S35_predictions.csv',index=False,float_format='%.14g',lineterminator='\n')
    write_tables(results)
    print(pd.DataFrame(results['S35_scores'])[['sample','n','brier_model','brier_null','skill','skill_lo','skill_hi','calibration_gap']].round(4).to_string(index=False))
    print(pd.DataFrame(results['S35_policy']).query('L==4 and budget=="observed"')[['sample','slots','model_errors','declines','random','closest','minus_declines','minus_declines_lo','minus_declines_hi']].round(3).to_string(index=False))
