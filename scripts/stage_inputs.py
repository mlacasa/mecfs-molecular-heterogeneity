"""Stage explicitly named, hash-matched inputs into a fresh cohort workspace."""
import argparse,hashlib,json,shutil
from pathlib import Path

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort",choices=["gardella","vu","xiong"])
    parser.add_argument("file_map",type=Path,help="JSON dictionary from contract file name to authorised local file")
    parser.add_argument("output",type=Path,help="New private staging directory")
    parser.add_argument("--baseline", type=Path, required=True, help="Extracted companion baseline directory")
    args=parser.parse_args()
    contract=json.loads((args.baseline/"config/input_contract.json").read_text(encoding="utf8"))[args.cohort]
    mapping=json.loads(args.file_map.read_text(encoding="utf-8-sig"))
    for rec in contract["files"]:
        path=Path(mapping[rec["file"]])
        with path.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
        if digest!=rec["sha256"]:raise ValueError("Input revision mismatch: "+rec["file"])
    args.output.mkdir(parents=True,exist_ok=False)
    for rec in contract["files"]:
        out=args.output/rec["dest"];out.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(mapping[rec["file"]],out)
    manifest=args.output/contract["manifest"]
    manifest.parent.mkdir(parents=True,exist_ok=True)
    if args.cohort=="xiong":content={"sha256":{r["file"]:r["sha256"] for r in contract["files"]}}
    else:content=[{"source":r["source"],"staged":r["file"],"sha256":r["sha256"]} for r in contract["files"]]
    manifest.write_text(json.dumps(content,indent=2),encoding="utf8")
if __name__=="__main__":main()
