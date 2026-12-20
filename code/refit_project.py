"""Optional Windows/R 4.6 replay of public model fits from the original project.
The project-specific adapters and all inputs are copied to an isolated temporary directory.
No files in the source tree are overwritten. No download or global R installation.
Usage: python code/refit_project.py PATH_TO_ORIGINAL_PROJECT
"""
from pathlib import Path
import sys, shutil, subprocess, os, hashlib,json,tempfile,zipfile
import pandas as pd
import numpy as np
assert __debug__
root=Path(__file__).resolve().parents[1]
original=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else root.parents[1]
src=original/'outputs/IDM_S13_S20'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
env={**os.environ,'LC_ALL':'English_United States.UTF-8','LANG':'English_United States.UTF-8'}
def replay(folder):
    base=folder/'outputs/IDM_S13_S20'
    for sub in ['src','S14','checks','sources']:(base/sub).mkdir(exist_ok=True,parents=True)
    deps=json.loads((src/'sources/dependencies.json').read_text())
    versions=json.loads((root/'data/software.json').read_text())
    assert deps==versions['R']
    for dep in deps:
        p=src/'sources'/(dep['name']+'.zip')
        assert sha(p)==dep['sha256']
        shutil.copy2(p,base/'sources')
    for p in ['base.json','delphi.json','cran.gz','cran2.gz']:shutil.copy2(src/'sources'/p,base/'sources')
    for p,h in versions['adapters'].items():
        assert sha(src/p)==h
        shutil.copy2(src/p,base/p)
    for p in ['inputs.csv','mature.csv','daily_input.csv.gz']:shutil.copy2(src/'S14'/p,base/'S14')
    subprocess.run([sys.executable,'src/packages.py'],cwd=base,env=env,check=True)
    subprocess.run(['Rscript','--vanilla','src/public_models.R'],cwd=base,env=env,check=True)
    q=pd.read_csv(src/'S14/package_predictions.csv')
    fresh=pd.read_csv(base/'S14/package_predictions.csv')
    assert q.shape==fresh.shape and len(fresh)==9520
    res={}
    for c in q:
        if c not in ['base','delphi']:assert q[c].equals(fresh[c])
        else:
            dif=np.abs(q[c]-fresh[c])
            assert dif.max()<1e-7
            res[c]={'n':len(q),'max_abs_deviation':float(dif.max())}
    print(res)
    (root/'editorial/model_replay.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':
    # Windows can lock a loaded R binary briefly when R shuts down.
    with tempfile.TemporaryDirectory(prefix='paper_models_',ignore_cleanup_errors=True) as d:
        replay(Path(d))
