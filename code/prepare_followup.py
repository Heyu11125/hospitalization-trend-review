"""Extract the external ICU and calibration inputs, old decisions and validation data.
Usage: python code/prepare_followup.py ORIGINAL_PROJECT CACHE
This never scores the new outcomes. All original files remain unchanged.
"""
from rebuild_archives import *
import shutil
cache=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else ROOT/'tmp/nature_work/source'
target=OUT/'external'
target.mkdir(exist_ok=True)
full=pd.read_csv(OUT/'panel.csv',dtype={'region':str})
def intensive():
    p=cache/'ICU.csv'
    doc=json.loads((cache/'ICU.csv.source.json').read_text())
    assert sha(p.read_bytes())==doc['sha256']
    a=pd.read_csv(p,dtype={'bundesland_id':str})
    assert a.behandlungsgruppe.eq('Erwachsene').all()
    assert not a.duplicated(['datum','bundesland_id']).any()
    vals=a.pivot(index='datum',columns='bundesland_id',values='faelle_covid_aktuell')
    assert vals.index.max()=='2026-11-25' and vals.shape[1]==16
    vals=vals.reindex(pd.date_range('2024-04-01','2026-11-25').strftime('%Y-%m-%d'))
    b=vals.rolling(7,min_periods=7).sum()
    items=[]
    for q in full[full['sample'].isin(order[:4])].itertuples():
        x=b.loc[q.week_end,q.region]
        z=b.loc[day(q.week_end,-7),q.region]
        items.append(dict(sample=q.sample,region=q.region,week_end=q.week_end,icuX=x,icuZ=z))
    pd.DataFrame(items).to_csv(target/'icu.csv',index=False,lineterminator='\n')
    doc.update(doi='10.5281/zenodo.24533275',coverage_end=vals.index.max(),field='faelle_covid_aktuell',
               population='Erwachsene',date_field='datum',source='RKI / DIVI Intensivregister',aggregation='seven daily censuses, per state')
    (target/'icu_source.json').write_text(json.dumps(doc,indent=2)+'\n')
def historical():
    x=pd.read_csv(B/'S14/inputs.csv',dtype={'region':str})
    y=pd.read_csv(D/'labels.csv',dtype={'region':str})
    v=x[x['sample']=='validation'].merge(y[y.D==40][['week_end','region','X_ref','Z_ref']],on=['week_end','region'],validate='one_to_one')
    v=v.rename(columns={'X_ref':'XR','Z_ref':'ZR'})
    assert len(v)==348 and v[['XR','ZR']].notna().all().all()
    v.to_csv(target/'validation.csv',index=False,lineterminator='\n')
    s9=pd.concat([pd.read_csv(ROOT/f'outputs/Supplements/S9/{s}/decisions.csv',dtype={'region':str}) for s in order[:4]])
    keys=['sample','region','week_end','cost']
    s9=s9[s9.group=='adaptive'][keys+['k']].rename(columns={'k':'adaptive'})
    s12=pd.read_csv(ROOT/'outputs/Supplements/S12/choices.csv',dtype={'region':str}).rename(columns={'k':'simple'})
    y=s9.merge(s12,on=keys,validate='one_to_one')
    assert len(y)==5*2032
    y.to_csv(target/'archived_actions.csv',index=False,lineterminator='\n')
    # Retain the observed German cube for independent recalculation of the ratios.
    m=np.load(B/'S14/history.npz')
    days=m['dates']
    use=days>='2023-09-01'
    np.savez_compressed(target/'DEhistory.npz',dates=days[use],v=m['v'][use])
def calibrations():
    for tag,earliest,last,states,get in [('HHS2022','2021-12-20','2022-12-25',us_states,us),
                                         ('CH21all','2020-12-21','2021-12-12',ch_states,swiss)]:
        region=sorted(states)
        earliest=day(earliest,6)
        days=pd.date_range(earliest,last).strftime('%Y-%m-%d').to_numpy(dtype='U10')
        # Truncation after the date of last recorded targets is not used for historical calibration.
        panel=full[full['sample']==tag]
        lag=(pd.to_datetime(panel.first_release)-pd.to_datetime(panel.week_end)).dt.days.values
        ages=sorted({int(q)+a+k for q in np.unique(lag) for a in [0,7] for k in [0,3]}|{40})
        hist=np.full((len(days),41,len(region)),-1,dtype=np.int32)
        reader=get()
        for i,t in enumerate(days):
            t=str(t)
            for age in ages:
                for j,s in enumerate(region):
                    val=reader(s,t,day(t,age))
                    if val is not None:hist[i,age,j]=val
        for r in panel.itertuples():
            i=np.searchsorted(days,r.week_end)
            j=region.index(r.region)
            a=(date.fromisoformat(r.first_release)-date.fromisoformat(r.week_end)).days
            assert hist[i,a,j]==r.X0 and hist[i-7,a+7,j]==r.Z0 and hist[i,40,j]==r.XR and hist[i-7,40,j]==r.ZR
        np.savez_compressed(target/(tag+'_history.npz'),dates=days,v=hist,region=np.array(region),available_ages=ages)
        print(tag,len(days),ages,flush=True)
if __name__=='__main__':
    intensive()
    historical()
    calibrations()
