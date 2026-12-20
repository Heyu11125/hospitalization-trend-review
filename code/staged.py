"""S31. Only the German validation sample chooses the day-3 proportion."""
from followup import *
import sys
from datetime import datetime,timezone
def run(f,share):
    y,a,b=calls(f)
    c=indicator(f.X1,f.Z1)
    out=np.zeros((2,len(f)))
    counts=previous=0
    for ids in f.groupby(['week_end','first_release'],sort=True).indices.values():
        positive=ids[a[ids]==1]
        counts+=len(positive)
        cumulative=int(np.floor(counts*share+.5))
        k=cumulative-previous
        previous=cumulative
        for i in [0,1]:
            x=asint(f['X'+str(i)])[positive]
            z=asint(f['Z'+str(i)])[positive]
            ranks=[Fraction(abs(10*int(u)-9*int(v)),10*int(u)+9*int(v)) if u+v else Fraction(1) for u,v in zip(x,z)]
            out[i,positive]=prob(ranks,k)
        assert np.allclose(out[:,ids].sum(axis=1),k)
    # Every initial decline uses at least one day. k receive two extra days.
    base=np.where(a==1,c,a)
    err=np.abs(base-y)+out*(np.abs(b-y)-np.abs(base-y))
    ordinary=np.abs(np.where(a==1,b,a)-y)
    waits=a+2*out[0]
    assert np.isclose(waits.sum(),counts+2*previous)
    changes=(asint(f.X0)==asint(f.X1))&(asint(f.Z0)==asint(f.Z1))
    q=dict(sample=f['sample'].iat[0],n=len(f),q=share,unchanged_1=int(changes.sum()),unchanged_declines=int(changes@a),
           day1_or_longer=counts,day3=previous,days=int(waits.sum().round()),one_step=err[0].sum(),
           two_step=err[1].sum(),declines=ordinary.sum(),decline_days=3*counts,
           fraction_reassigned=(np.abs(out[0]-out[1]).sum()*.5/counts),selection_loss=(err[1].sum()+.02*waits.sum())/len(f))
    return q,err
if __name__=='__main__':
    verifyplan()
    z=pd.read_csv(EXT/'validation.csv',dtype={'region':str})
    assert len(z)==348 and z['sample'].eq('validation').all()
    rows=[run(z,a)[0] for a in [.25,.5,.75]]
    best=min(rows,key=lambda r:(r['selection_loss'],r['q']))['q']
    plan=ROOT/'protocol/S31_selection.json'
    out=dict(share=best,options=rows,validation_sha256=hashlib.sha256((EXT/'validation.csv').read_bytes()).hexdigest())
    if not plan.exists():
        plan.write_text(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(),**out),indent=2,default=lambda x:x.item())+'\n')
    else:
        old=json.loads(plan.read_text())
        assert old['share']==best and old['validation_sha256']==out['validation_sha256']
        assert np.allclose([row['selection_loss'] for row in old['options']],[row['selection_loss'] for row in rows])
    if '--choose' in sys.argv:
        print('Validation losses',[(r['q'],r['selection_loss']) for r in rows],'selected',best)
        raise SystemExit()
    tests=[]
    for tag in order:
        f=take(tag)
        q,err=run(f,best)
        c=frame(tag,f)
        c.add(q,'two_minus_one',err[1]-err[0])
        tests.append(q)
    write_tables(dict(S31_staged=tests))
    print(pd.DataFrame(tests)[['sample','days','one_step','two_step','declines','two_minus_one','two_minus_one_lo','two_minus_one_hi']].round(3))
