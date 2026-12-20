"""Rebuild annual and per-reading matched day-3 model predictions in an isolated directory."""
import argparse,subprocess,sys,os,shutil,hashlib,json,zipfile,tempfile
from pathlib import Path
import numpy as np,pandas as pd
assert __debug__
root=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser()
ap.add_argument('--cache',type=Path,help='Optional directory of seven original Windows package archives')
ap.add_argument('--work-dir',type=Path,help='Parent folder for an isolated temporary refit, preferably a short local path on Windows')
args=ap.parse_args()
info=json.loads((root/'data/software.json').read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def checkfile(p,h):
    assert p.is_file() and sha(p)==h,p.name
def install(folder,env,cache):
    assert sys.platform=='win32','Use installed matching packages on non-Windows systems.'
    assert shutil.which('Rscript')
    exe=Path(shutil.which('Rscript')).with_name('R.exe')
    lib=folder/'Rlib'
    env['R_LIBS_USER']=str(lib)
    for desc in info['R']:
        path=cache/(desc['name']+'.zip')
        checkfile(path,desc['sha256'])
        public='version' in desc
        dest=folder if public else lib
        with zipfile.ZipFile(path) as z:
            assert all((dest/n).resolve().is_relative_to(dest) for n in z.namelist())
            z.extractall(dest)
        if public:
            package=folder/(desc['name']+'-'+desc['version'])
            assert (package/'DESCRIPTION').exists()
            assert all(not (package/key).exists() for key in ['src','configure','configure.win','cleanup','cleanup.win'])
            subprocess.run([str(exe),'CMD','INSTALL','--no-multiarch','--no-docs','--no-html','--no-help','--no-demo','--library=Rlib',package.name],cwd=folder,check=True,env=env)
def refit(dst):
    import shutil
    dest=dst/'work'
    dest.mkdir()
    (dest/'Rlib').mkdir()
    env=dict(os.environ)
    if sys.platform=='win32':env.update(LC_ALL='English_United States.UTF-8',LANG='English_United States.UTF-8')
    if args.cache:install(dest,env,args.cache.resolve())
    shutil.copyfile(root/'code/refit/annual.R',dest/'annual.R')
    # Age-specific versions of seven-day totals. No test outcomes enter the score file.
    hist=np.load(root/'data/external/DEhistory.npz')
    dates=pd.to_datetime(hist['dates'])
    v=hist['v']
    rows=[]
    Sunday=dates.weekday==6
    for i in range(16):
        x=pd.DataFrame(v[:,:,i],columns=['a'+str(t)for t in range(41)])
        x=x.mask(x<0)
        x.insert(0,'date',dates)
        x.insert(0,'region',i+1)
        rows.append(x)
    raw=pd.concat(rows,ignore_index=True)
    # Retain mature labels only for eligible development trajectories.
    dev=~raw.region.isin([2,6,9,15])
    label=np.zeros(len(raw),bool)
    for yr in [2025,2026]:
        cutoff=pd.Timestamp(yr,1,1)
        window=dates[Sunday&(dates+pd.Timedelta(days=40)<cutoff)][-52:]
        ok=(raw.date.isin(window)&dev&raw.notna().all(axis=1))
        keep=raw[ok].groupby('date').size().eq(12)
        el=ok&raw.date.isin(keep[keep].index)
        label|=el.to_numpy()
        assert el.sum()=={2025:528,2026:564}[yr]
        raw[el].sort_values(['date','region']).to_csv(dest/f'train{yr}.csv',index=False)
    # A newly mature record is eligible only for the next year's training partition.
    raw.to_csv(dest/'paths.csv',index=False)
    raw.loc[~label,'a40']=np.nan
    raw.to_csv(dest/'daily.csv',index=False)
    tests=pd.read_csv(root/'data/refit/package_predictions.csv',dtype={'region':str})
    tests=tests[(tests['sample'].isin(['later_seen','later_unseen']))&(tests.k==3)].copy()
    tests=tests.drop(columns=['base','delphi'])
    tests['year']=tests.week_end.str[:4].astype(int)
    assert len(tests)==3104 and tests.age.max()<=14
    tests.to_csv(dest/'score.csv',index=False)
    subprocess.run(['Rscript','--vanilla','annual.R'],cwd=dest,env=env,check=True)
    for name in ['annual_predictions.csv','refreshed_predictions.csv']:
        compare_or_save(dest,name)

def compare_or_save(dest,name):
    target=root/'data/refit'/name
    rebuilt=dest/target.name
    if target.exists():
        pd.testing.assert_frame_equal(pd.read_csv(target),pd.read_csv(rebuilt),check_exact=False,atol=1e-7,rtol=1e-10)
        print(name,'matches within tolerance.')
    else:
        shutil.copyfile(rebuilt,target)
        print('Wrote',target.name)
with tempfile.TemporaryDirectory(prefix='annual_',dir=(args.work_dir.resolve() if args.work_dir else None),ignore_cleanup_errors=True) as d:
    refit(Path(d))
