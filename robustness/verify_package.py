"""Verify each distributed payload against its SHA-256. Accept a ZIP or extracted root."""
import argparse
import csv
import hashlib
import io
from pathlib import Path,PurePosixPath
import zipfile
MANIFEST="SHA256_MANIFEST.csv"
def rows(text):
    rr=list(csv.DictReader(io.StringIO(text)))
    by={r['path']:r for r in rr}
    if len(by)!=len(rr) or MANIFEST in by:raise ValueError("Duplicate or self-referential manifest paths")
    for name in by:
        p=PurePosixPath(name)
        if p.is_absolute() or '..' in p.parts or '\\' in name:raise ValueError(name)
    return by
def verify(where):
    where=Path(where)
    if where.is_file():
        with zipfile.ZipFile(where) as z:
            good=z.testzip()
            if good is not None:raise IOError("CRC check failed: "+good)
            names=z.namelist();regs=rows(z.read(MANIFEST).decode('utf-8-sig'))
            if len(set(names))!=len(names) or set(names)!=set(regs)|{MANIFEST}:raise ValueError("Archive file list differs")
            for name,rec in regs.items():
                with z.open(name) as f:h=hashlib.file_digest(f,'sha256').hexdigest()
                if h!=rec['sha256'] or z.getinfo(name).file_size!=int(rec['bytes']):raise ValueError("Digest/size mismatch: "+name)
    else:
        regs=rows((where/MANIFEST).read_text(encoding='utf-8-sig'))
        for name,rec in regs.items():
            p=where/name
            with p.open("rb") as f:h=hashlib.file_digest(f,"sha256").hexdigest()
            if h!=rec['sha256'] or p.stat().st_size!=int(rec['bytes']):raise ValueError("Digest/size mismatch: "+name)
    print("Verified",len(regs),"payload files")
    return regs
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('package',type=Path);v=a.parse_args();verify(v.package)
