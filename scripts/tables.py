"""Make the three baseline tables from released aggregate data."""
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
import os
AGGREGATES=Path(os.environ.get("D138_BASELINE_AGGREGATES", ROOT/"aggregates"))
D=AGGREGATES
OUT=ROOT/"outputs/tables"
OUT.mkdir(parents=True,exist_ok=True)
def read(name):return pd.read_csv(D/(name+".csv"))

def main():
    rows=read("source_T1_populations")
    labels=["Baseline, 957-feature plasma panel","Two observational visits","Five modalities, same baseline donors","Baseline plasma cfRNA","Baseline cfRNA with day-one peak","Five PBMC populations, baseline and 24 h"]
    endpoints=["Donor: dispersion and attribution, RAND-36 available","Matched donor: persistence","Matched donor: cross-assay neighbourhoods","Donor: Hallmark dispersion","Donor: first-test peak oxygen uptake","Donor per cell type: pre/post exercise"]
    assert rows.shape==(6,4)
    expected=["Baseline plasma metabolites","Two metabolic visits","Five baseline modalities","Baseline plasma cfRNA","Baseline cfRNA and day-one peak","Five PBMC populations, pre / 24 h"]
    assert rows.Analysis.tolist()==expected
    t1=pd.DataFrame({"Resource":rows.Resource.replace({"GSE293840":"Gardella [5] (GSE293840)","GSE214283":"Vu [6] (GSE214283)","BioMapAI":"Xiong [11] (BioMapAI)"}),"Material or visit":labels,
                     "P / C":rows["ME/CFS"].astype(str)+" / "+rows.Controls.astype(str),"Comparison":endpoints})
    t1.to_csv(OUT/"T1_design.csv",index=False)
    source = read("source_T2_dispersion")
    alternatives = read("familias_y_subfamilias")
    original = read("family_retention").query(
        "context == 'QC957' and representation == 'Original standardised'"
    ).set_index("family")
    families = {"Energy": "Energy", "Cofactors and vitamins": "Cofactors and Vitamins"}
    sensitivity = []
    for label, n, k, rms, median, lo, hi in source.itertuples(index=False, name=None):
        family = families.get(label)
        raw, pair = "—", "—"
        if family is not None:
            raw = f"{original.at[family, 'ratio']:.3f}"
            matched = alternatives[alternatives.representation == "system/" + family]
            pair = " / ".join(f"{matched.loc[matched.context == context, 'ratio'].item():.3f}"
                              for context in ("QC730", "ZIP730"))
        sensitivity.append([label, f"{n} / {k}", raw, f"{rms:.3f}", f"{median:.3f}",
                            f"{lo:.3f}–{hi:.3f}", pair])
    pd.DataFrame(sensitivity, columns=["System", "Inputs / PCs", "Unprojected RMS ratio",
                 "Block PCA RMS", "Median ratio", "Omit-one range", "QC730 / ZIP730"]
                 ).to_csv(OUT/"T2_sensitivity.csv", index=False)

    associations = read("pc1_associations")
    full = associations.query("release == 'continuous' and subset == 'all'")
    ordinal = associations.query("release == 'ordinal' and subset == 'all'")
    site = associations[(associations.release == "continuous") & associations.subset.str.startswith("omit_")]
    boot = read("pc1_bootstrap").query("measure == 'unit_PC1'").set_index("group")
    groups = ["P", "C"]
    def coefficients(frame, measure):
        return [f"{frame.loc[(frame.group == group) & (frame.measure == measure), 'partial'].item():+.3f}"
                for group in groups]
    def ranges(frame, expected_count):
        values = []
        for group in groups:
            group_values = frame.loc[frame.group == group, "partial"]
            assert len(group_values) == expected_count and group_values.notna().all()
            values.append(f"{group_values.min():+.3f} to {group_values.max():+.3f}")
        return values
    t3 = [["A. Gardella", "First-test peak uptake", "", ""],
          ["Signed metabolic coordinate", "", "", ""]]
    for label, measure in [("Original PC1", "signed_PC1"), ("Seven-pathway mean", "equal_weights"),
                           ("IQR-scaled PC1", "IQR_PC1"), ("PC1 fitted in controls", "control_trained_PC1")]:
        t3.append([label, "Partial rank correlation", *coefficients(full, measure)])
    t3.append(["Omit each pathway and refit", "Seven refits", *ranges(
                    full[full.measure.str.startswith("omit_pathway_")], 7)])
    t3.extend([["Unit metabolic coordinate", "", "", ""],
               ["Original unit PC1", "Partial rank correlation", *coefficients(full, "unit_PC1")],
               ["Public ordinal bands", "Partial rank correlation", *coefficients(ordinal, "unit_PC1")],
               ["Omit each site", "Three omissions", *ranges(site[site.measure == "unit_PC1"], 3)],
               ["Conditional resampling", "5th–95th percentiles",
                *(f"{boot.at[g,'p05']:+.3f} to {boot.at[g,'p95']:+.3f}" for g in groups)]])
    t3.append(["B. BioMapAI","Baseline physical function","",""])
    pred=read("prediccion_clinica").query("context=='QC957' and visit=='tp2'")
    for lab,key in [("Combined metabolome","ALL"),("Cofactors and vitamins","Cofactors and Vitamins"),("Energy","Energy")]:
        v=pred[pred.system==key].gain_pct.item()
        t3.append([lab,"Error reduction (%)",("0 < gain < 0.001" if 0<v<0.0005 else f"{v:+.3f}"),"—"])
    pd.DataFrame(t3,columns=["Analysis","Quantity","ME/CFS","Controls"]).to_csv(OUT/"T3_function.csv",index=False)
    repeat=read("persistence")
    repeat=repeat[((repeat.context=="QC957") & repeat.representation.isin(["system/Cofactors and Vitamins","system/Energy"])) | ((repeat.context=="QC957sub") & (repeat.representation=="system/Vitamin B6 Metabolism"))]
    cells=read("seguimiento_celular")
    pd.concat([repeat,cells],ignore_index=True).to_csv(OUT/"S22_followup.csv",index=False)
if __name__=="__main__":main()
