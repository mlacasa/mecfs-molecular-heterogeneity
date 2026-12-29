"""Recreate the public CSVs from eight source run result directories and check against the release."""
import argparse,json,shutil,subprocess,sys
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
import os
AGGREGATES=Path(os.environ.get("D138_BASELINE_AGGREGATES", ROOT/"aggregates"))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("result_map",type=Path,help="JSON mapping B,C,V,B+,C+,C2,C3,C4 to their results directories")
    p.add_argument("output",type=Path,help="A new directory for reproducible checked exports")
    args=p.parse_args()
    places={k:Path(v) for k,v in json.loads(args.result_map.read_text(encoding="utf-8-sig")).items()}
    out=args.output;out.mkdir(exist_ok=False,parents=True)
    def table(key,file):return pd.read_csv(places[key]/file)
    def check(name,frame):
        ref=pd.read_csv(AGGREGATES/(name+".csv"))
        view=frame.loc[:,ref.columns].reset_index(drop=True)
        pd.testing.assert_frame_equal(view,ref,rtol=1e-9,atol=1e-11,check_dtype=False)
        view.to_csv(out/(name+".csv"),index=False)
    from derive_block_tables import extract_inputs
    check("baseline_contexts", extract_inputs(places))
    ge=table("B","geometry.csv.gz")
    check("familias_y_subfamilias",ge[ge.context.isin(["QC957","QC957sub","QC730","ZIP730"]) & ge.representation.str.startswith("system/")])
    check("geometria_RNA",pd.concat([table("V","geometry.csv.gz"),table("C","geometry.csv.gz")]))
    for name in ["persistence","spectrum","influence_both_groups"]:
        tab=table("B",name+".csv.gz")
        check(name,tab[tab.context.isin(["QC957","QC957sub"])])
    check("donor_resampling",table("B","donor_resampling.csv.gz").query("context=='QC957'"))
    check("seguimiento_celular",table("V","persistence.csv.gz").query("representation=='block80'"))
    check("todas_modalidades",table("B","cross_modal.csv.gz"))
    check("prediccion_clinica",table("B","heldout_summary.csv"))
    cross=table("B","cross_systems.csv.gz")
    check("cruces_QC957_Quest_dos_visitas",cross[(cross.a=="QC957")&(cross.b=="Quest")&cross.system_a.isin(["system/Cofactors and Vitamins","system/Energy"])])
    for key,names in {"B+":["metabolites_projected","pc","radial_angular","between_family_pairs"],"C+":["coverage","oxygen_by_radius"],"C2":["oxygen_current_bins"],"C3":["peak_axes","peak_distances","axis_loadings"],"C4":["pc1_associations","pc1_bootstrap","pc1_loadings","pc1_peak_bands"]}.items():
        for name in names:check(name,table(key,name+".csv"))
    subprocess.run([sys.executable,str(ROOT/"scripts/source_tables.py"),str(out)],check=True)
    for f in sorted(out.glob("source_*.csv")):check(f.stem,pd.read_csv(f))
    print("Verified",len(list(out.glob("*.csv"))),"aggregate tables.")
if __name__=="__main__":main()
