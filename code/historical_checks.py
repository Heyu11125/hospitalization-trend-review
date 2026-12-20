"""Reconcile the manuscript's additional descriptive and archived checks."""
from followup import *
from datetime import date
context=D/'context'
def c(n):return pd.read_csv(context/(n+'.csv'))
def load(n):return json.loads((context/(n+'.json')).read_text('utf8'))
checks=[]
def keep(group,n,value):
    checks.append(dict(group=group,metric=n,value=value))
if __name__=='__main__':
    verifyplan()
    de=take('later_seen')
    z=pd.read_csv(T/'S26_split.csv').query('metric=="relative_change" and minimum==12').iloc[0]
    diff=abs(de.X3-de.X0)/np.maximum(1,de.X0)
    av=(100*diff).groupby(de.week_end).mean()
    largest=av.idxmax()
    assert largest=='2026-03-15'
    after=av[av.index>=z.first_after]
    keep('S26','mean_after',after.mean());keep('S26','mean_without_peak',after.drop(largest).mean())
    keep('S26','peak_week',av.max())
    example=de.loc[diff.idxmax()]
    assert example.region=='05' and example.week_end==largest
    assert np.allclose(example[['X0','Z0','X3','Z3','XR','ZR']].astype(float),[1,10,53,78,70,79])
    # Reproduce group-level archived probability scores, without refitting the earlier models.
    sc=c('DE2024_score')
    for name in ['branch','joint_paths','split_paths','direct_gb']:
        sub=sc[sc.model==name]
        vals=sub[sub.k.isin(['1','3','7'])].brier
        assert len(vals)==3 and np.isclose(vals.mean(),sub[sub.k=='future_mean'].brier.iat[0])
        keep('probability',name+'_brier',vals.mean())
    d=c('DE2024_calibration').query('model=="branch" and bin==-1 and k==1').iloc[0]
    assert d.events==93 and d.n==360 and abs(d.observed-d.events/d.n)<1e-9
    keep('probability','branch_mean_day1',d.predicted);keep('probability','branch_observed_day1',d.observed)
    cc=c('DE2024_policy_metrics').query('sample=="seen" and model=="robust"')
    assert len(cc)==5 and (cc.loss>cc.uniform_loss).all()
    assert np.allclose(cc.loss,(cc.errors+cc.daily_cost*cc.sum_days)/cc.n)
    keep('regret','cost_002',cc[cc.daily_cost==.02].loss.iat[0])
    keep('regret','uniform_cost_002',cc[cc.daily_cost==.02].uniform_loss.iat[0])
    for label in ['US21','US23','CH21all']:
        tab=c(label+'_coverage')
        w=tab.complete.astype(int)
        series=w.groupby((w!=w.shift()).cumsum()).sum()
        info=load(label+'_admission')
        assert len(tab)==info['weeks_requested'] and w.sum()==info['complete_weeks']
        assert series.max()==info['longest_complete']
        keep(label,'weeks_requested',len(tab));keep(label,'longest_complete',series.max())
    assert c('US22_asof_check').n.sum()==8700 and c('US22_asof_check').mismatch.sum()==0
    assert c('CH21all_alternate_format')['keys'].sum()==77532 and c('CH21all_alternate_format')['diff'].sum()==0
    assert c('searches').total.sum()==357 and len(c('unique_titles'))==274
    keep('literature','matched_records',357);keep('literature','identifier_groups',274)
    for name in ['DElater','US22']:
        a=load(name+('_late_locked' if name=='DElater' else '_admitted'))['utc']
        b=load(name+('_scoring_opened' if name=='DElater' else '_score_started'))
        assert a<b.get('score_started_utc',b.get('utc'))
    assert load('gate_CH21all_eligibility')['utc']<load('gate_scoring_started')['utc']
    write_tables({'historical_checks':checks})
    print(pd.DataFrame(checks).round(5).to_string(index=False))
