"""Build the 88-sheet publication workbook from the analysis companion and audit."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from xml.sax.saxutils import escape
import zipfile

# Editorial metadata only. Sheet numbers refer to the unchanged v013 workbook.
EDITS = {
    'xl/worksheets/sheet1.xml': {
        'C23': ('One row per fitted context', 'Main Table 2 summarises these fitted contexts.'),
        'C24': ('Within-group RMS, PCA dimensionality and patient/control ratio',
                'Main Table 3 gives selected within-group RMS dispersion sensitivities.'),
        'C26': ('Jump to A1–A5 or the original Table 3A',
                'Jump to A1–A5 or the original Gardella sensitivities for main Table 4A.'),
        'B32': ('Legacy Gardella sensitivities from Table 3A',
                'Original Gardella sensitivities for main Table 4A'),
    },
    'xl/worksheets/sheet86.xml': {
        'B63': ('Gardella, original Table 3A comparisons and ranges',
                'Gardella, original sensitivity estimates accompanying main Table 4A'),
    },
}

def update_sheet(data, edits):
    for ref, (old, new) in edits.items():
        cell = re.compile(rb'(<c r="' + ref.encode() + rb'"[^>]* t="inlineStr"><is><t>)([^<]*)(</t></is></c>)')
        found = cell.search(data)
        if not found or html.unescape(found[2].decode()) != old:
            raise ValueError(f'Unexpected v013 metadata in {ref}')
        text = escape(new).encode('ascii', 'xmlcharrefreplace')
        data, count = cell.subn(lambda m: m[1]+text+m[3], data)
        if count != 1:
            raise ValueError(f'Ambiguous metadata for {ref}')
    return data

def write_workbook(source, destination):
    with zipfile.ZipFile(source) as source_zip, zipfile.ZipFile(destination, 'x') as out:
        if not EDITS.keys() <= set(source_zip.namelist()):
            raise ValueError('Missing source index or supplement map')
        for member in source_zip.namelist():
            data = source_zip.read(member)
            if member in EDITS:
                data = update_sheet(data, EDITS[member])
            elif member == 'docProps/core.xml':
                # Set a stable editorial modification date; keep the creation date.
                data, count = re.subn(rb'(<dcterms:modified [^>]+>)[^<]+(</dcterms:modified>)',
                                      rb'\g<1>2026-12-01T00:00:00Z\g<2>', data)
                if count != 1:
                    raise ValueError('Unexpected workbook core properties')
            entry = zipfile.ZipInfo(member, date_time=(2026,12,1,0,0,0))
            entry.create_system=0
            entry.external_attr=0x20
            out.writestr(entry, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit', type=Path, required=True, help='D138_Robustness_Reproducibility.zip')
    parser.add_argument('--out', type=Path, required=True, help='New or empty destination directory')
    args=parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        parser.error('Output directory must be empty')
    builder=Path(__file__).resolve().parents[1]/'v013'/'build_supplementary_workbook.py'
    with tempfile.TemporaryDirectory() as work:
        source=Path(work)/'Supplementary_Tables.xlsx'
        subprocess.run([sys.executable, str(builder), '--audit', str(args.audit.resolve()), '--out', work], check=True)
        upstream=json.loads((source.parent/'workbook_qa.json').read_text(encoding='utf-8'))
        assert upstream['sheet_count']==88
        with tempfile.TemporaryDirectory(dir=args.out) as temp_out:
            pending=Path(temp_out)/source.name
            write_workbook(source, pending)
            with zipfile.ZipFile(pending) as z:
                if z.testzip() is not None:
                    raise ValueError('Corrupt output')
            pending.replace(args.out/source.name)
    digest=hashlib.sha256((args.out/source.name).read_bytes()).hexdigest()
    qa={'sheet_count':88, 'v014_sha256':digest, 'modified_index_fields':EDITS,
        'v013_source_checks':upstream}
    (args.out/'workbook_qa.json').write_text(json.dumps(qa,indent=2,ensure_ascii=False),encoding='utf-8')
    print(f'{args.out/source.name}  {digest}')

if __name__=='__main__':
    main()
