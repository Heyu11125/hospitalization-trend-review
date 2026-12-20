"""Retrieve only public regional aggregate files and archive metadata.
Run in the original workspace or pass a separate cache directory as an argument.
The analysis scripts operate offline on the derived data and do not call this program.
"""
from pathlib import Path
import urllib.request, urllib.error, hashlib, json, gzip, time, sys,datetime
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parents[1]
WORK=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT.parents[1]/'tmp/nature_work/source'
WORK.mkdir(exist_ok=True,parents=True)
FOLDER=WORK/'HHS_flu'
FOLDER.mkdir(exist_ok=True)
ICU='https://raw.githubusercontent.com/robert-koch-institut/Intensivkapazitaeten_und_Intensivbettenbelegung_in_Deutschland/2026-11-25/Intensivregister_Bundeslaender_Kapazitaeten.csv'
KIT='https://api.github.com/repos/KITmetricslab/hospitalization-nowcast-hub/'
TAG='7314dc60985981fdd144453e4fcf820e95a32b99'
HHS='https://api.delphi.cmu.edu/epidata/covidcast/?data_source=hhs&signal=confirmed_admissions_influenza_1d&time_type=day&geo_type=state&geo_value='
def sha(x):return hashlib.sha256(x).hexdigest()
def read(p):return json.loads(p.read_bytes())
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def load(url,path):
    side=path.with_name(path.name+'.source.json')
    if side.exists() and path.exists():
        raw=path.read_bytes()
        assert sha(raw)==read(side)['sha256'] and read(side)['url']==url
        return raw
    for j in range(3):
        try:
            q=urllib.request.Request(url,headers={'Accept-Encoding':'gzip','User-Agent':'AcademicArchiveComparison/1.0'})
            with urllib.request.urlopen(q,timeout=45) as r:
                raw=r.read()
                if r.headers.get('Content-Encoding')=='gzip':raw=gzip.decompress(raw)
                path.write_bytes(raw)
                side.write_text(json.dumps(dict(url=url,fetched=now(),sha256=sha(raw),size=len(raw)),indent=2))
                return raw
        except urllib.error.HTTPError as e:
            if e.code in [400,401,403,404,410,429]:raise
            time.sleep(2**j)
        except OSError:
            if j==2:raise
            time.sleep(2**j)
    raise RuntimeError(url)
def flu():
    codes='al ak az ar ca co ct de fl ga hi id il in ia ks ky la me md ma mi mn ms mo mt ne nv nh nj nm ny nc nd oh ok or pa ri sc sd tn tx ut vt va wa wv wi wy'.split()
    for j,s in enumerate(codes):
        x=json.loads(load(HHS+s+'&time_values=20211220-20221225&issues=20211220-20230203',FOLDER/(s+'.json')))
        assert x['result']==1 and 0<len(x['epidata'])<10000,(s,x.get('message'))
        if j%10==9:print(j+1,'state histories',flush=True)
        time.sleep(.45)
    for day,a,b in [('20220214','20211222','20220212'),('20220615','20220422','20220613'),('20221121','20220928','20221119'),('20230203','20221211','20221225')]:
        x=json.loads(load(HHS+'*&time_values='+a+'-'+b+'&as_of='+day,FOLDER/('asof_'+day+'.json')))
        assert x['result']==1 and 0<len(x['epidata'])<10000
        time.sleep(.45)
def kit():
    d=json.loads(load(KIT+'contents/data-processed?ref='+TAG,WORK/'kitdata.json'))
    for r in d:
        if 'Ensemble' not in r['name']:continue
        tree=json.loads(load(r['git_url'],WORK/(r['name']+'.json')))
        assert not tree['truncated']
        files=[i['path'] for i in tree['tree'] if i['path'].endswith('.csv')]
        print(r['name'],len(files),files[:1],files[-1:],flush=True)
def icu():
    raw=load(ICU,WORK/'ICU.csv')
    print('ICU fields',raw.splitlines()[0][:580],flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        futures=[pool.submit(x) for x in [kit,icu,flu]]
        for f in futures:f.result()
