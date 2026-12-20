"""Re-fit public German comparators from the included derived input tables.
Standard mode uses already installed R packages. On Windows with R 4.6, --cache
reads the seven files named in data/software.json from a local directory.
No global installations or network access. The SHA-256 checks are mandatory.
"""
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
    # The unchanged R analysis expects an isolated temporary tree with this layout.
    work=dst/'outputs'/'models'
    fit=work/'S14'
    folder=dst/'tmp'/'IDM-work'
    for d in [work/'src',fit,work/'checks',folder/'Rlib']:d.mkdir(exist_ok=True,parents=True)
    env=dict(os.environ)
    if sys.platform=='win32':
        env.update(LC_ALL='English_United States.UTF-8',LANG='English_United States.UTF-8')
    if args.cache:install(folder,env,args.cache.resolve())
    target=root/'code/refit/public_models.R'
    checkfile(target,info['adapters']['src/public_models.R'])
    shutil.copyfile(target,work/'src/public_models.R')
    dat=root/'data/refit'
    for s in ['inputs.csv','mature.csv','daily_input.csv.gz']:shutil.copyfile(dat/s,fit/s)
    subprocess.run(['Rscript','--vanilla','src/public_models.R'],cwd=work,env=env,check=True)
    read=lambda p:pd.read_csv(p,dtype={'region':str})
    a=read(fit/'package_predictions.csv')
    b=read(dat/'package_predictions.csv')
    assert a.shape==b.shape and len(a)==9520
    res={}
    for col in a:
        if col in ['base','delphi']:
            diff=(a[col]-b[col]).abs()
            assert np.isfinite(diff).all() and diff.max()<1e-7
            res[col]={'validation_and_test':len(a),'max_absolute_deviation':float(diff.max())}
        else:assert a[col].equals(b[col]),col
    tab=read(root/'data/estimates.csv')
    for k in ['X','Z']:
        sample=a[(a['sample']!='validation') & (a.side==k)]
        ran=sample.merge(tab,on=['sample','week_end','k','region'],validate='one_to_one')
        assert len(ran)==len(tab)==4064
        for col in ('base','delphi'):
            assert (ran[col]-ran[col+'_'+k]).abs().max()<1e-7
    out=root/'editorial'
    out.mkdir(exist_ok=True)
    (out/'portable_refit.json').write_text(json.dumps(res,indent=2)+'\n')
    print(res)
parent=args.work_dir
if parent is None and sys.platform=='win32' and len(tempfile.gettempdir())>90:
    parent=root if len(str(root))<len(tempfile.gettempdir()) else None
if parent is not None:
    parent=parent.resolve()
    parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(prefix='fit_',dir=parent,ignore_cleanup_errors=True) as w:
    refit(Path(w).resolve())
