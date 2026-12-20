"""Internal numerical checks and optional external project comparison. No remote calls."""
from pathlib import Path
import sys,subprocess,tempfile,shutil,json,hashlib
import numpy as np
import pandas as pd
assert __debug__
here=Path(__file__).resolve().parents[1]
(here/'editorial').mkdir(exist_ok=True)
def read(p):return pd.read_csv(p,encoding='utf-8-sig',dtype={'region':str})
def t(name):return read(here/'tables'/(name+'.csv'))
def same(v,z):
    assert np.allclose(v,z,atol=1e-7,rtol=1e-10,equal_nan=True),(v,z)
base=read(here/'data/panel.csv')
pri=t('primary')
est=t('models')
cur=t('capacity')
pr=pri[pri.L==4]
cases=t('transitions')
assert set(base['sample'])==set(pr['sample']) and len(pr)==6
assert (pr.n.sum(),t('weekday').n.sum())==(5932,5866)
assert len(cases)==len(base) and len(cur)==126
same(pr.day0-pr.day3,pr.net)
same(pr.fp0+pr.fn0,pr.day0)
same(pr.fp3+pr.fn3,pr.day3)
same(pr.correct_fn-pr.new_fn,pr.fn0-pr.fn3)
same(pr.correct_fp-pr.new_fp,pr.fp0-pr.fp3)
same(pr.previous+pr.current,pr.gain)
assert len(t('week_endings'))==42 and len(t('sensitivity'))==60
assert len(t('policy_grid'))==54 and len(t('daily'))==48
assert (t('week_endings').removed_incomplete==0).all()
for j,tag in enumerate(pr['sample']):
    g=cases[cases['sample']==tag]
    a=t('allocation').query('sample==@tag and L==4 and budget=="observed"').iloc[0]
    same([g.pflag.sum(),g.pnear.sum(),g.prandom.sum()],[a.slots]*3)
    same(g.gain@g.pnear,a.initial-a.near)
    for budget in [30,50,70]:
        k=cur[(cur['sample']==tag)&(cur.capacity==budget)].iloc[0]
        r=t('allocation').query('sample==@tag and L==4 and budget==@budget_str',local_dict={'budget_str':str(budget),'tag':tag}).iloc[0]
        same(k.near_flag,r.near_flag)
    w=t('weekly').query('sample==@tag')
    same(w.net.sum(),pr[pr['sample']==tag].net.iat[0])
    assert (w.slots.eq(w.flagged)).all() if 'slots' in w else True
    pop=t('primary').query('sample==@tag and L==4').iloc[0]
    assert len(g)==pop.n
    assert not g.duplicated(['region','week_end']).any()
    assert all(y>0 for y in t('omit_four').query('sample==@tag and metric=="gain"').minimum)
assert len(t('daily').query('k==3').index)==6
print('Panel, margin, capacity, date and reference checks passed.',flush=True)
if '--project' in sys.argv:
    q=Path(sys.argv[sys.argv.index('--project')+1]).resolve()
    d=q/'outputs/IDM_v2_1'
    old=q/'outputs/IDM_S13_S20'
    log=[]
    def check(name,val,orig):
        same(val,orig)
        log.append(dict(check=name,comparisons=len(np.atleast_1d(val)),max_abs_error=float(np.max(abs(np.asarray(val)-np.asarray(orig))))))
    oldpri=read(d/'summary.csv').set_index(['sample','L'])
    new=pri.set_index(['sample','L'])
    for oldn,newn in [('E00','day0'),('E33','day3'),('FP00','fp0'),('FN00','fn0'),('FP33','fp3'),('FN33','fn3'),('correct_FP','correct_fp'),('correct_FN','correct_fn'),('add_FP','new_fp'),('add_FN','new_fn')]:
        check(newn,new[newn],oldpri.loc[new.index,oldn])
    for k in ['current','previous','gain']:
        for suffix in ['','_lo','_hi']:
            col=k+suffix
            check(col,new[col],oldpri.loc[new.index,col])
    revis=read(d/'S18a/paired.csv').query('left=="positive_first" and right=="random"').set_index(['sample','L','budget'])
    n=t('allocation')
    n['budget']=n.budget.map(lambda x:'as_reported' if x=='observed' else 'q'+str(x))
    n=n.set_index(['sample','L','budget'])
    for suff in ['','_lo','_hi']:check('flag_random'+suff,n['flag_random'+suff],revis.loc[n.index,'difference_pp'+suff])
    mat=read(d/'S19b/summary.csv').query('L==4 and mode=="calendar"').set_index('sample')
    assert len(mat)==6
    new=t('weekday').set_index('sample')
    for k,j in [('aligned','gain'),('original','original_gain'),('shift','shift')]:
        for suf in ['','_lo','_hi']:check('date_'+k+suf,new[k+suf],mat.loc[new.index,j+suf])
    methods=read(old/'S14/outcomes.csv').set_index(['sample','method'])
    adapted=read(d/'S14a/outcomes.csv').set_index(['sample','k','method'])
    for r in est.itertuples():
        oldrow=methods.loc[r.sample,r.method+str(r.day)] if r.method in ['base','delphi'] else adapted.loc[r.sample,r.day,r.method+('_shrink' if r.method!='raw' else '')]
        check('method_'+r.sample+'_'+r.method+'_'+str(r.day),[r.fp,r.fn],[oldrow.FP,oldrow.FN])
    loop=read(d/'review/cases.csv')
    joint=loop.merge(base,on=['sample','region','week_end'],suffixes=('_old',''),validate='many_to_one')
    assert len(joint)==38
    for field in ['X0','Z0','X3','Z3','XR','ZR']:check('case_'+field,joint[field],joint[field+'_old'])
    dic=read(d/'figures/Figure_4.csv')
    for r in dic.itertuples():
        if r.period=='full':a=t('size').query('sample=="later_seen"').set_index('stratum').loc[r.group[2:].replace('-','–')]
        else:a=t('season').query('n==360').set_index('year').loc[int(r.period[:4])]
        check('Fig4_'+r.period+r.group,[r.n,r.E00,r.E33,r.gain,r.gain_lo,r.gain_hi],[a.n,a.day0,a.day3,a.gain,a.gain_lo,a.gain_hi])
    check('matched_day3',t('weekday').day3,mat.loc[new.index,'EB'])
    oldp=read(old/'S13/period_components.csv').query('L==4 and sample=="seen"').iloc[0]
    for before,after in [('opportunity','opportunity'),('correctability','fraction'),('introductions','new_errors'),('total','gap')]:
        newp=t('period').query('sample=="seen"').set_index('term').loc[after]
        check('period_'+after,[newp['pp'+j] for j in ['','_lo','_hi']],[oldp[before+j] for j in ['','_lo','_hi']])
    c=pd.DataFrame(log)
    c.to_csv(here/'editorial/project_comparisons.csv',index=False,lineterminator='\n')
    print('Project comparison:',c.comparisons.sum(),'quantities matched. Maximum numerical difference',c.max_abs_error.max(),flush=True)
if '--R' in sys.argv:
    weights=np.load(here/'data/blocks.npz')
    with tempfile.TemporaryDirectory(prefix='review_checks_') as tmp:
        for key in weights.files:
            pd.DataFrame(weights[key]).to_csv(Path(tmp)/(key+'.csv'),index=False)
        subprocess.run(['Rscript','--vanilla',str(here/'code/verify.R'),str(here),tmp],check=True)
        subprocess.run(['Rscript','--vanilla',str(here/'code/check_additional.R'),str(here),tmp],check=True)
        subprocess.run(['Rscript','--vanilla',str(here/'code/check_revision.R'),str(here),tmp],check=True)
