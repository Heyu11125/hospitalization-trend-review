"""Compare rebuilt tables with the archived ones, cell by cell.
Usage: python3 check_results.py RESULTS EXPECTED"""
import csv, math, sys
from pathlib import Path

def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.reader(f, strict=True))

def same(a, b):
    if a == b: return True
    try: return math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-9)
    except ValueError: return False

def main(new, old):
    files = sorted(old.glob('*.csv')); bad = 0; cells = 0
    if not files: raise SystemExit('No expected tables in ' + str(old))
    for f in files:
        g = new/f.name
        if not g.is_file(): print('missing', f.name); bad += 1; continue
        a, b = rows(g), rows(f)
        if [len(r) for r in a] != [len(r) for r in b]: print('shape differs', f.name); bad += 1; continue
        d = [(i, j) for i, (r, s) in enumerate(zip(a, b)) for j, (x, y) in enumerate(zip(r, s)) if not same(x, y)]
        cells += sum(map(len, b)); bad += bool(d); print('differs' if d else 'ok', f.name, d[:3] if d else '')
    if bad: raise SystemExit('%d of %d tables do not match' % (bad, len(files)))
    print('%d tables, %d cells match' % (len(files), cells))

if __name__ == '__main__': main(Path(sys.argv[1]), Path(sys.argv[2]))
