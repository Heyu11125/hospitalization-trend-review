"""Compare printed table cells and key reported values to the regenerated results."""
import re,json
from pathlib import Path
import numpy as np,pandas as pd
assert __debug__
home=Path(__file__).resolve().parents[1]
t=lambda n:pd.read_csv(home/f'tables/{n}.csv',dtype={'region':str})
m=lambda n:pd.read_csv(home/f'data/manuscript/Table_{n}.csv',dtype=str)
panel=pd.read_csv(home/'data/panel.csv',dtype={'region':str})
audit=[]
def check(where,observed,printed,tol=.00501):
    x=np.asarray(observed,dtype=float).ravel()
    y=np.asarray(printed,dtype=float).ravel()
    assert x.shape==y.shape and x.size>0 and np.isfinite(x).all() and np.isfinite(y).all(),(where,x,y)
    diff=abs(x-y)
    assert diff.max()<tol,(where,x[diff>=tol],y[diff>=tol])
    audit.append(dict(section=where,checks=len(x),max_rounding=float(diff.max())))
def numbers(r):
    s=' '.join(r).replace(',','').replace('−','-').replace('–',' ')
    return [float(v) for v in re.findall(r'-?\d+(?:\.\d+)?',s)]
q=t('primary').query('L==4')
z=t('S30_flu').query('L==4')
assert sum(q.n)==5932
for i,(_,r) in enumerate(pd.concat([q,z],ignore_index=True).iterrows()):
    v=m('1').iloc[i]
    A=[52,50,2600] if i==6 else r[['weeks','regions','n']]
    check('Table 1',A,numbers(v.iloc[2:]))
    check('Table 2',r['n fp0 fn0 fp3 fn3 correct_fp correct_fn new_fp new_fn gain gain_lo gain_hi'.split()],numbers(m('2').iloc[i,1:]))
    if i==6:break
    tag=r['sample']
    u=t('allocation').query('sample==@tag and L==4 and budget=="observed"').iloc[0]
    check('Table 3',u['slots all flag random near flag_all flag_all_lo flag_all_hi flag_random flag_random_lo flag_random_hi near_flag near_flag_lo near_flag_hi'.split()],numbers(m('3').iloc[i,1:]))
    f=panel[panel['sample']==tag]
    lag=(pd.to_datetime(f.first_release)-pd.to_datetime(f.week_end)).dt.days
    check('Table S1',[len(f),*[sum(lag==j) for j in range(4)],sum(f.Z0==0)],numbers(m('S1').iloc[i,1:]))
    by=t('S22_weeks').query('sample==@tag').iloc[0]
    p=t('primary').query('sample==@tag').set_index('L')
    check('Table S2',[by.improved,by.unchanged,by.worsened,r.gain,by.week_cluster_se_pp,by.bartlett_lag3_se_pp,
        p.at[2,'gain_lo'],p.at[2,'gain_hi'],p.at[8,'gain_lo'],p.at[8,'gain_hi']],numbers(m('S2').iloc[i,1:]))
    cl=t('S23_log_ratio').query('sample==@tag').set_index('day')
    band=t('S23_boundary').query('sample==@tag').iloc[0]
    check('Table S3',[cl.at[0,'n'],cl.at[0,'excluded'],cl.at[0,'mean'],cl.at[3,'mean'],cl.at[3,'mean_change'],cl.at[3,'mean_change_lo'],cl.at[3,'mean_change_hi'],band.near,band.ratio_known],
        numbers(m('S3').iloc[i,1:]),.000501)
    for j,k in enumerate([0,3]):
        xx=t('S29_results').query('sample==@tag and subset=="matched" and k==@k')
        more=t('models').query('sample==@tag and day==@k and method in ["base","delphi"]')
        a=np.r_[k,xx.n.iat[0],xx[['fp','fn']].to_numpy().ravel(),more[['fp','fn']].to_numpy().ravel()]
        check('Table S5',a,numbers(m('S5').iloc[2*i+j,1:]))
r=t('S28_family')
check('Table S4 effects',r.pp,m('S4').Estimate.str.replace('−','-'))
check('Table S4 adjusted values',r[['p_boot','p_holm','q_BH']],m('S4').iloc[:,3:],.0000501)
for i,v in t('S21_anchors').iterrows():
    row=m('S6').iloc[i]
    check('Table S6 counts',[v.n,v.true_positive_0,v.declared_0,v.true_positive_3,v.declared_3],numbers([row.iloc[2],row.iloc[7],row.iloc[8]]))
    check('Table S6 percentages',[v.always_negative_agree/v.n*100,v.agreement_0,v.agreement_3],numbers(row.iloc[3:6]),.05001)
    check('Table S6 change',v[['agreement_change','agreement_change_lo','agreement_change_hi']],numbers([row.iloc[6]]))
check('Table S7',[len(m('S7'))],[13])
ex=panel.query("sample=='later_seen' and region=='03' and week_end=='2025-01-19'").iloc[0]
check('Introduction and Fig. 1',ex['X0 Z0 X3 Z3 XR ZR'.split()],[85,106,97,108,101,112])
assert ex.first_release=='2025-01-20'
D=q[q['sample']=='later_seen'].iloc[0]
check('German proportions',[D.flagged,D.fp0/D.flagged*100,D.declines+D.fp3-D.fn3,100*D.fp3/(D.declines+D.fp3-D.fn3),D.declines],[625,24.2,536,12.1,478],.05001)
r=t('revisions')
check('Fig. 2 direction',r.query("sample=='HHS2022' and events=='correct_fn'").iloc[0][['lower_x','down_flat']],[173,139])
check('German correction counts',[q.iloc[:4].correct_fp.sum(),q.iloc[:4].correct_fn.sum(),r[(r.events=='correct_fp')&r['sample'].isin(q.iloc[:4]['sample'])].higher_x.sum()],[179,0,179])
check('Period contributions',t('period').query('sample=="seen"').pp,[8.23,1.71,0,-.13,9.81,7.20])
check('Reference stability',t('sensitivity').query('reference=="60" and threshold==10 and sample in ["later_seen","HHS2022","CH21all"]').changed_reference,[6,2,24])
check('Fig. S10',t('season').query('n==360').gain,[16.94,9.44,2.78])
check('Fig. 4 exchange',t('exchange').query('sample=="HHS2022"')[['slots','net']],[[273,111],[273,34],[440,55]])
check('Fig. 4 yields',t('directions').query('sample=="HHS2022"').yield_per_100,[12.48,8.90])
p=pd.read_csv(home/'tables/S24_maps.csv.gz').query('menu=="plus_closest" and miss_cost==1 and day_cost==0.02').iloc[2:]
assert p.best.tolist()==['ratio0','declines','day3','declines'] and p.includes_zero.sum()==3
check('Fig. 5',p.n,[1164,388,1050,494])
assert p.second.tolist()==['declines','closest','closest','ratio3']
assert m('3').iloc[4,0]=='US COVID-19'
cap=t('capacity').query('sample=="later_seen" and capacity in [25,75]')
check('Fixed review shares',cap[['slots','near_flag','near_flag_lo','near_flag_hi']],
      [[291,-1.49,-2.54,-.47],[873,.29,.05,.61]])
longref=t('S33_references').query('reference=="120"')
assert len(longref)==6 and (longref.gain>0).all()
check('120-day reference',longref.difference.abs().max(),.56)
check('Fig. S1',t('week_endings').query('sample=="HHS2022" and weekday in ["Mon","Sun"]')[['correct_fp','correct_fn']],[[108,66],[92,173]])
check('Fig. S2',t('sensitivity').query('reference!="same" and threshold==10 and sample=="later_seen"').gain,[7.45,7.27,7.27])
check('Fig. S3',t('capacity').query('sample=="HHS2022" and capacity==30')[['near','flag','random']],[3.58,7.34,8.11])
check('Fig. S4',t('other_rankings').query('sample=="HHS2022"').errors,[132,122,122])
check('Fig. S5',t('S25_hub').errors,[664,630,292,168,578,578,266,148])
check('Fig. S6',t('historical_checks').query('group=="S26"').value,[28.27,16.53,439.30])
check('Fig. S7',t('S21_anchors').query('sample=="later_seen"').agreement_change,[1.82,2.02,3.35])
check('Fig. S8',t('S23_boundary').near,[2,1,7,3,40,3])
check('Fig. S9',t('S30_composition').query('L==4').percent,[22.79,22.62,.17,49.85,49.67,.18])
check('Contemporaneous RKI estimates',t('official_matched').query('day==3').errors,[70,55,48,21,23,24])
check('Hub same day and day 3',-t('S25_hub').query("subset=='all' and method=='ensemble'").iloc[0][['vs_raw_origin','vs_raw_origin_hi','vs_raw_origin_lo','vs_third','vs_third_hi','vs_third_lo']],[27.50,20.45,35.01,7.38,3.10,11.85])
check('Subsets',t('S34_denominators').query("sample=='later_seen'").iloc[0]['n positive outside unknown inside intersection'.split()],[1164,981,978,105,81,900])
check('Fig. 3 and start shift',t('S32_shift').query("L==4 and start==1")[['net','loss_of_gain','loss_of_gain_lo','loss_of_gain_hi']],[[3.31,6.58,4.92,8.89],[3.08,6.31,5.35,7.69]])
check('Fig. 3 calendar',t('S32_endings').query("L==4 and draws=='original' and h==10").gap_share,[6.11,5.04,-.97,5.19,17.68,21.08,23.58])
assert (t('S32_endings')[['covid_net','flu_net']].values>0).all()
assert (t('S33_references').net>0).all()
check('Model transfer',t('S35_policy').query("L==4 and budget=='observed'").model_errors,[40,11,75,23,177,203.25,125.83])
check('Support limits',t('S34_mix_support').query("margin=='joint'").iloc[0]['cells covid_errors flu_errors gap gap_B'.split()],[11,288,166,6.59,590])
check('FluSight rounds',t('S39_rounds').errors,[178,47,25,165,42,25])
for i,name in enumerate(['raw','base','delphi','rolling','official']):
    d4=t('S36_common').query('k==3 and method==@name')
    check('Table 4',d4[['fp','fn','errors','risk']],numbers(m('4').iloc[i,1:]))
def interval(r,k):return [r[k],r[k+'_lo'],r[k+'_hi']]
for j,tag in enumerate(list(q['sample'])+['HHS_flu_2022']):
    data=t('S33_daily').query("sample==@tag")
    check('Table S8',[data.n.iat[0],*data.risk],numbers(m('S8').iloc[j,1:]))
    if j<6:
        z=t('S33_references').query('sample==@tag').set_index('reference')
        a,b=z.loc['last'],z.loc['180'];row=m('S9').iloc[j]
        check('Table S9',[a.n,a.day0,a.day3,*interval(a,'net'),a.kept_all,a.base_all,b.n,b.paired40,b.net],numbers(row.iloc[[1,2,3,4,6,7,8]]))
        check('Table S9 percentage',a.recovered,numbers([row.iloc[5]]),.05001)
    v=t('S35_scores').query('sample==@tag').iloc[0]
    a=t('S35_policy').query('L==4 and budget=="observed" and sample==@tag').iloc[0]
    row=m('S11').iloc[j]
    check('Table S11 probabilities',[v.brier_model,v.brier_null],numbers([row.iloc[2]]),.000501)
    check('Table S11 ranking',[a.slots,*interval(v,'skill'),a.model_errors,a.declines,*interval(a,'minus_declines')],numbers(row.iloc[[1,3,4,5,6]]))
    a=t('S34_denominators').query('sample==@tag').iloc[0]
    vv=t('S34_swaps').query('sample==@tag').set_index('group')
    check('Table S15',[a.n,a.current_up,a.current_down,a.near_withdrawn,a.withdrawn,data.net.iloc[3],
        vv.at['in','yield_pp'],vv.at['out','yield_pp'],100*(vv.at['out','net']-vv.at['in','net'])/a.n],numbers(m('S15').iloc[j,1:]))
for j,(_,a) in enumerate(t('S32_endings').query("L==4 and draws=='original' and h==10").iterrows()):
    check('Table S10',[a.covid_net,a.flu_net,a.covid_correct_fn,a.covid_correct_fp+a.covid_correct_fn,a.flu_correct_fn,a.flu_correct_fp+a.flu_correct_fn,*interval(a,'gap_share')],numbers(m('S10').iloc[j,1:]))
for j,a in t('S36_common').iterrows():
    row=m('S12').iloc[j]
    check('Table S12',[a.n,a.k,a.fp,a.fn,a.errors,*interval(a,'risk')],numbers(row.iloc[[1,2,4,5,6]]))
    check('Table S12 loss',interval(a,'loss'),numbers([row.iloc[7]]),.000501)
st=t('S38_stability').query("menu=='plus_closest'")
assert len(m('S13'))==28
printed_rules={'now':'Raw 0','day3':'Raw 3','day7':'Raw 7','declines':'Declines','ratio0':'Ratio 0','ratio3':'Ratio 3','closest':'Closest'}
us=st.query('sample=="HHS2022" and method=="L4"').set_index('rule')
check('US cost grid',us.loc[['day3','closest','declines'],'grid_best'],[3204,1425,1139])
for j,(tag,grp) in enumerate(st[~st['sample'].isin(['seen','unseen'])].groupby(['sample','rule'],sort=False)):
    a=grp.set_index('method')
    assert m('S13').iloc[j,1]==printed_rules[tag[1]]
    check('Table S13',[a.grid_best.iloc[0]/65.61,*list(a.loc[['L2','L4','L8','region','quarter'],'share']*100)],numbers(m('S13').iloc[j,2:]),.05001)
diag=t('S37_diagnostic')
for j,(_,a) in enumerate(diag.query("k=='3'").iterrows()):
    row=m('S14').iloc[j]
    check('Table S14 rates',[a.n,*list(a[['prevalence','sensitivity','specificity','npv']]*100)],numbers(row.iloc[2:7]),.05001)
    b=diag[(diag['sample']==a['sample'])&(diag.endpoint==a.endpoint)&(diag.k=='0')].iloc[0]
    check('Table S14 coefficients',[b.kappa,a.kappa,a.mcc],numbers(row.iloc[7:]),.000501)
assert m('S16').Item.astype(int).to_list()==list(range(1,20))
cases=pd.read_csv(home/'data/context/check_cases.csv',dtype={'region':str})
assert cases['case'].nunique()==38 and len(cases.drop_duplicates(['sample','week_end','region']))==37
assert set(cases.loc[cases.duplicated(['sample','week_end','region'],keep=False),'case'])=={'V09','V10'}
bench=cases[['sample','week_end','region']].merge(panel,validate='many_to_one')
assert len(bench)==38
fields=['X0','Z0','X3','Z3','XR','ZR']
check('Source examples',bench[fields],cases[fields])
extra=pd.read_csv(home/'data/context/extra_case.csv',dtype={'state':str}).set_index('value')
sub=panel.query('sample=="later_seen" and region=="05" and week_end=="2026-03-15"')
assert not (cases.region.eq('05')&cases.week_end.eq('2026-03-15')).any()
check('Additional example',sub[fields],extra.loc[fields,'recorded'])
audit=pd.DataFrame(audit).groupby('section',as_index=False).agg({'checks':'sum','max_rounding':'max'})
(home/'editorial').mkdir(exist_ok=True)
audit.to_csv(home/'editorial/claims_audit.csv',index=False,lineterminator='\n')
print('Manuscript cross-checks:',audit.checks.sum(),'numerical comparisons.')
