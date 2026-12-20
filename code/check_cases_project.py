"""Verify the 45 S11.4 tasks offline or against dated releases. No network or writes."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import zipfile
from collections import Counter, defaultdict
from datetime import date, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SAMPLES = ('seen', 'unseen', 'later_seen', 'later_unseen', 'HHS2022', 'CH21all')
POSITIONS = (18, 14, 861, 7, 874, 277)
COLUMNS = ('X0', 'Z0', 'X3', 'Z3', 'XR', 'ZR')
REGIONS = dict(enumerate('SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH'.split(), 1))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def read_csv(name):
    with (ROOT / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def key(r):
    return r['sample'], r['region'], r['week_end']


def flags(counts):
    def decline(x, z):
        return int(z > 0 and 10*x <= 9*z)
    return tuple(decline(int(counts['X'+t]), int(counts['Z'+t])) for t in '03R')


def portable():
    panel = read_csv('data/panel.csv')
    frame = {g: sorted((r for r in panel if r['sample'] == g),
                       key=lambda r: (r['week_end'], r['region'])) for g in SAMPLES}
    comparisons = read_csv('tables/transitions.csv')
    results = {key(r): r for r in comparisons}
    require(len(set(map(key, panel))) == len(panel) == len(comparisons) == len(results) == 5932, 'Panel keys')
    selected = read_csv('data/context/review_cases.csv')
    cases = {r['case']: r for r in selected}
    expected = {f'V{i:02d}' for i in range(1, 40)} | {f'R{i:02d}' for i in range(1, 7)}
    require(len(selected) == 45 and set(cases) == expected, 'Incomplete or repeated ID')
    prior = read_csv('data/context/check_cases.csv')
    require(len(prior) == 38, 'Original worksheet')
    for p in prior:
        row = cases[p['case']]
        require(all(row[k] == p[k] for k in ('sample','region','week_end','first','third','X_ref_date',
                'Z_ref_date','check','d0','d3','Y') + COLUMNS), 'Worksheet mismatch '+p['case'])
    require(key(cases['V39']) == ('later_seen','05','2026-03-15'), 'V39 key')
    for i, (g, pos) in enumerate(zip(SAMPLES, POSITIONS), 1):
        r = cases[f'R{i:02d}']
        require(key(r) == key(frame[g][pos-1]) and int(r['within_sample_row']) == pos, f'R{i:02d} position')
    freq = Counter(map(key, selected))
    require(len(freq) == 44 and {i for i, r in cases.items() if freq[key(r)] > 1} == {'V09','V10'}, 'Duplicate keys')
    require([sum(k[0] == g for k in freq) for g in SAMPLES] == [8,4,9,8,7,8], 'Sample counts')
    manifest = {(r['archive'],r['id']): r for r in read_csv('data/release_manifest.csv')}
    locations = read_csv('data/context/review_sources.csv')
    source = {(r['case'],r['value']):r for r in locations}
    require(len(source) == len(locations) == 270, 'Expected 270 field locations')
    for p in read_csv('data/context/check_sources.csv') + read_csv('data/context/extra_case.csv'):
        require(all(source[p['case'],p['value']][k] == v for k,v in p.items()), 'Original location '+p['case'])
    for cid, row in cases.items():
        g, region, week = key(row)
        line = int(row['panel_csv_line'])
        pos = int(row['within_sample_row'])
        require(2 <= line <= len(panel)+1 and 1 <= pos <= len(frame[g]), cid+' bounds')
        p = panel[line-2]
        require(key(p) == key(row) == key(frame[g][pos-1]), cid+' key')
        ref = results[key(row)]
        t = date.fromisoformat(week)
        first = date.fromisoformat(p['first_release'])
        third = first + timedelta(days=3)
        require(row['first'] == str(first) and row['third'] == str(third), cid+' timing')
        for field in COLUMNS:
            loc = source[cid, field]
            end = t - timedelta(days=7 if field[0] == 'Z' else 0)
            cut = {'0':first,'3':third,'R':end + timedelta(days=40)}[field[-1]]
            require(int(p[field]) == int(row[field]) == int(loc['recorded']), cid+' '+field+' count')
            require((loc['state'], loc['start_of_week'], loc['end_of_week'], loc['cutoff']) ==
                    (region, str(end-timedelta(days=6)), str(end), str(cut)), cid+' '+field+' window')
            if field[-1] == 'R':
                require(row[field[0]+'_ref_date'] == str(cut), cid+' reference age')
            else:
                require(int(ref[field.lower()]) == int(p[field]), cid+' decision counts')
            arc, uid = loc['archive'], loc['manifest_id']
            obj = manifest[arc, uid]
            require((loc['url'],loc['manifest_sha256']) == (obj['url'],obj['sha256']), cid+' manifest')
            require(arc == ('KIT','KIT','RKI','RKI','HHS','FOPH')[SAMPLES.index(g)], cid+' archive')
            if arc == 'HHS':
                require(uid == region and loc['version'] == 'issue <= '+str(cut), cid+' as-of issue')
            else:
                require(uid == loc['version'] and obj['release'] <= str(cut), cid+' release date')
        require(flags(p) == tuple(int(row[k]) for k in ('d0','d3','Y')) ==
                tuple(int(ref[k]) for k in ('initial','day3','ref')), cid+' decline classification')
    print('Offline checks passed for V01-V39 and R01-R06. 45 tasks, 44 distinct region-weeks.')
    print('270 fields and 135 flags by task. 264 fields and 132 flags after removing the shared record.')
    return locations, cases


def raw_checks(project, locations, cases):
    excerpts=[]
    groups = defaultdict(list)
    for r in locations:
        groups[r['source']].append(r)
    observed = defaultdict(dict)
    for path, group in sorted(groups.items()):
        f = (project/path).resolve()
        require(f.is_relative_to(project), 'Path outside project')
        arc = group[0]['archive']
        payload = f.read_bytes()
        if arc == 'RKI':
            with zipfile.ZipFile(io.BytesIO(payload)) as z:
                names = [k for k in z.namelist() if k.endswith('Aktuell_Deutschland_COVID-19-Hospitalisierungen.csv')]
                require(len(names) == 1, path)
                payload = z.read(names[0])
        elif arc in ('HHS', 'FOPH'):
            payload = gzip.decompress(payload)
            if path.endswith('zipcsv.gz'):
                with zipfile.ZipFile(io.BytesIO(payload)) as z:
                    payload = z.read('data/COVID19Hosp_geoRegion.csv')
        checksum = hashlib.sha256(payload).hexdigest()
        require(all(r['archive'] == arc and r['manifest_sha256'] == checksum for r in group), 'Source hash '+path)
        if arc == 'HHS':
            raw = json.loads(payload)['epidata']
        else:
            rows = csv.DictReader(io.StringIO(payload.decode('utf-8-sig')))
            target = {(r['state'], r['end_of_week']) for r in group}
            states = {r['state'] for r in group}
            data = {}
            for v in rows:
                if arc == 'KIT':
                    if v['age_group'] != '00+':
                        continue
                    idx, number = (v['location'],v['date']),v['value']
                elif arc == 'RKI':
                    idx = (v['Bundesland_Id'].zfill(2),v['Datum'])
                    if v['Altersgruppe'] != '00+' or idx not in target:
                        continue
                    number = v['7T_Hospitalisierung_Faelle']
                else:
                    if v['geoRegion'] not in states:
                        continue
                    idx, number = (v['geoRegion'],v['datum']),v['entries']
                require(idx not in data, 'Repeated key '+str(idx))
                data[idx] = int(number)
        for r in group:
            state, end = r['state'], r['end_of_week']
            days = [(date.fromisoformat(end)-timedelta(days=i)).isoformat() for i in range(7)]
            details=[]
            if arc == 'HHS':
                limit = int(r['cutoff'].replace('-',''))
                number = 0
                for d in days:
                    hit = max((v for v in raw if v['geo_value'] == state and
                               v['time_value'] == int(d.replace('-','')) and v['issue'] <= limit),
                              key=lambda v: v['issue'])
                    number += hit['value']
                    details.append((d,str(hit['issue']),hit['value']))
            elif arc == 'FOPH':
                number = sum(data[state,d] for d in days)
                details=[(d,r['version'],data[state,d]) for d in days]
            elif arc == 'KIT':
                number = data['DE-'+REGIONS[int(state)],end]
            else:
                number = data[state,end]
            require(number == int(r['recorded']), r['case']+' '+r['value']+' archived count')
            observed[r['case']][r['value']] = number
            if r['case'].startswith('R'):
                for day,version,val in details or [(end,r['version'],number)]:
                    excerpts.append(dict(case=r['case'],value=r['value'],archive=arc,region=state,date=day,
                        version=version,reported=int(val),cutoff=r['cutoff'],manifest_sha256=checksum))
    for cid, row in cases.items():
        require(flags(observed[cid]) == flags(row), cid+' archived classifications')
    return sorted(excerpts,key=lambda x:(x['case'],x['value'],x['date'])),len(groups)

def check_excerpt(locations, observed=None):
    rows=read_csv('data/context/random_source_fields.csv')
    expected={(r['case'],r['value']):r for r in locations if r['case'].startswith('R')}
    sums=Counter()
    seen=set()
    for r in rows:
        k=r['case'],r['value']
        src=expected[k]
        assert (k,r['date']) not in seen
        seen.add((k,r['date']))
        for name in ('archive','cutoff','manifest_sha256'): require(r[name]==src[name],str(k))
        require(r['region']==src['state'],str(k))
        require(src['start_of_week']<=r['date']<=src['end_of_week'],str(k))
        sums[k]+=int(r['reported'])
    require(len(rows)==108 and len(sums)==len(expected)==36,'Excerpt size')
    for k,v in expected.items(): require(sums[k]==int(v['recorded']),str(k))
    if observed is not None:
        require(rows==[{k:str(v) for k,v in x.items()}for x in observed], 'Raw extract mismatch')
    print('Six random cases: checked 108 source fields against 36 weekly totals.')




if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project', type=Path, nargs='?', help='Optional root of the original dated project')
    opts = parser.parse_args()
    sources, items = portable()
    if opts.project:
        observed,nfiles=raw_checks(opts.project.resolve(), sources, items)
        check_excerpt(sources,observed)
        print('Source checks passed for',nfiles,'dated files. All payload hashes, counts and flags match.')
    else:
        check_excerpt(sources)
