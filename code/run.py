"""Regenerate numerical results and figures offline. See REPRODUCE.md.
No original source tree or network access is needed for this command.
"""
from pathlib import Path
import subprocess,os,sys,hashlib,json,argparse
import numpy as np,pandas as pd
assert __debug__,'Run Python without -O'
root=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser()
ap.add_argument('--R',action='store_true',help='Run three additional, independently coded checks in base R.')
ap.add_argument('--no-figures',action='store_true',help='Regenerate the result tables without importing plotting libraries.')
ap.add_argument('--check-only',action='store_true',help='Check existing results without recalculating them.')
ap.add_argument('--verbose',action='store_true',help='Show all child process output.')
args=ap.parse_args()
env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','PYTHONUTF8':'1','PYTHONIOENCODING':'utf-8','MPLBACKEND':'Agg'}
if sys.platform=='win32':env.update(LC_ALL='English_United States.UTF-8',LANG='English_United States.UTF-8')
def run(step):
    print('Running',step,flush=True)
    result=subprocess.run([sys.executable,'-B','-u',*step.split()],cwd=root/'code',env=env,text=True,encoding='utf-8',errors='replace',stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if args.verbose or result.returncode or step.startswith(('verify','check_cases_project','audit_claims')):print(result.stdout)
    result.check_returncode()
def check_inputs():
    registry=json.loads((root/'protocol/input_hashes.json').read_text('utf8'))
    for name,h in registry.items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
    print('Input checksums passed for',len(registry),'files.',flush=True)
def compare():
    checks=json.loads((root/'protocol/expected_tables.json').read_text('utf8'))
    exact=[]
    for name,st in checks.items():
        p=root/'tables'/name
        z=pd.read_csv(p,low_memory=False)
        assert list(z.columns)==st['columns'] and len(z)==st['rows'],name
        if hashlib.sha256(p.read_bytes()).hexdigest()==st['sha256']:exact.append(name)
    print('Matching dimensions:',len(checks),'tables. Byte-identical:',len(exact))
    if len(exact)!=len(checks):
        print('Inspect serialization, compression, or numerical differences in:',sorted(set(checks)-set(exact)))
    return {'tables':len(checks),'byte_identical':len(exact),'different':sorted(set(checks)-set(exact))}
def main():
    (root/'editorial').mkdir(exist_ok=True)
    check_inputs()
    if not args.check_only:
        for step in ['analyse.py','extension.py','boundaries.py','followup.py','paired_streams.py','composition.py',
                     'rolling.py','official.py','staged.py --choose','staged.py','multiplicity.py','loss_maps.py','historical_checks.py','revision.py','review_value.py','support.py','robustness.py']:
            run(step)
    run('verify.py'+(' --R' if args.R else ''))
    run('check_cases_project.py')
    run('audit_claims.py')
    report=compare()
    if not args.no_figures:
        if not args.check_only:run('figures.py')
        for n in [str(v) for v in range(1,6)]+['S'+str(v) for v in range(1,14)]:
            for ext in ['pdf','svg','png']:
                assert (root/'figures'/('Fig'+n+'.'+ext)).stat().st_size>10000
        print('Complete figure sets: 18')
    report['R']=args.R
    report['figures_checked']=not args.no_figures
    (root/'editorial/replay.json').write_text(json.dumps(report,indent=2)+'\n')
    print('All numerical checks passed.',flush=True)
if __name__=='__main__':main()
