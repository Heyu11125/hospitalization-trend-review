"""Verify a freshly unpacked delivery against SHA256SUMS, using Python only."""
from pathlib import Path, PurePosixPath
import hashlib, sys

def verify(folder):
    folder=folder.resolve()
    manifest=folder/'SHA256SUMS'
    if not manifest.is_file():
        raise SystemExit('No SHA256SUMS found in '+str(folder))
    failures=[]
    seen=set()
    for line in manifest.read_text(encoding='utf8').splitlines():
        digest,sep,name=line.partition('  ')
        raw=PurePosixPath(name)
        path=folder/raw
        if (len(digest)!=64 or not sep or not name or name in seen or raw.is_absolute()
                or '..' in raw.parts or not path.resolve().is_relative_to(folder)):
            raise SystemExit('Invalid entry '+name)
        seen.add(name)
        if not path.is_file():
            failures.append(('missing',name))
        elif hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            failures.append(('changed',name))
    if not seen:raise SystemExit('Empty digest manifest.')
    if failures:
        for e,name in failures:print(e,name)
        raise SystemExit(str(len(failures))+' files missing or changed.')
    print('SHA-256 verified for',len(seen),'listed files.')
if __name__=='__main__':
    if len(sys.argv)>1:
        target=Path(sys.argv[1])
    else:
        root=Path(__file__).resolve().parents[1]
        target=next((p for p in [root,root.parents[1]] if (p/'SHA256SUMS').is_file()),root)
    verify(target)
