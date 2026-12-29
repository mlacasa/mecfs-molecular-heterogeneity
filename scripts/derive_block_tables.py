"""Build S19 and S20 from the archived baseline geometry. Run from any directory."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from geometry.block_weights import block_weights

TOL = 1e-10
CONTEXTS = {
    "B": ["QC957", "QC730", "ZIP730", "Immune", "Quest", "Species", "KEGG"],
    "C": ["plasma"],
    "V": ["B", "CD4T", "CD8T", "Monocytes", "NK"],
}


def extract_inputs(results):
    """Use only geometry and spectrum summaries of three designated source runs."""
    parts = []
    for key, contexts in CONTEXTS.items():
        geo = pd.read_csv(results[key] / "geometry.csv.gz")
        spectrum = pd.read_csv(results[key] / "spectrum.csv.gz")
        for context in contexts:
            g = geo.loc[geo.context == context].set_index("representation")
            assert g.index.is_unique
            original, fitted = g.loc["original"], g.loc["block80"]
            s = spectrum.loc[spectrum.context == context]
            assert s.system.is_unique and len(s)
            assert s.features.sum() == original.dimensions and s.components.sum() == fitted.dimensions
            assert (original[["patients","controls"]] == fitted[["patients","controls"]]).all()
            parts.append([key, context, int(fitted.patients), int(fitted.controls), int(original.dimensions),
                          len(s), int(fitted.dimensions), fitted.PP_RMS, fitted.CC_RMS, fitted.ratio])
    return pd.DataFrame(parts, columns=["source", "context", "patients", "controls", "eligible_features",
                        "blocks", "retained_axes", "patient_rms", "control_rms", "rms_ratio"])


def main():
    agg = ROOT / "aggregates"
    out = ROOT / "outputs/tables"
    out.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(agg / "baseline_contexts.csv")
    metadata = pd.read_csv(ROOT / "config/context_processing.csv")
    assert set(counts.context) == set(metadata.context)
    inputs = counts.merge(metadata, on="context", validate="one_to_one")
    inputs.to_csv(out / "S20_inputs.csv", index=False)
    full = counts.set_index("context").loc["QC957"]
    fam = pd.read_csv(agg / "familias_y_subfamilias.csv").query("context == 'QC957'").copy()
    assert fam.representation.str.startswith("system/").all()
    fam["system"] = fam.representation.str.removeprefix("system/")
    assert fam.system.is_unique and len(fam) == full.blocks == 10
    assert fam.patients.eq(full.patients).all() and fam.controls.eq(full.controls).all()
    assert fam.dimensions.sum() == full.retained_axes
    values = block_weights(fam.PP_RMS, fam.CC_RMS)
    table = pd.concat([fam[["system","patients","controls","dimensions"]].reset_index(drop=True),values],axis=1)
    s = pd.read_csv(agg / "spectrum.csv").query("context == 'QC957'")
    table = table.merge(s[["system","features","retained"]], on="system", validate="one_to_one")
    assert len(table) == len(fam) and table.features.sum() == full.eligible_features
    patient_sq = table.patient_rms_sq.sum()
    control_sq = table.control_rms_sq.sum()
    ratio = np.sqrt(patient_sq/control_sq)
    reference = pd.read_csv(agg / "donor_resampling.csv").query("context == 'QC957' and system == 'ALL'").squeeze()
    assert reference.P == full.patients and reference.C == full.controls
    checks = {"patient_sum_sq": (patient_sq,full.patient_rms**2),
              "control_sum_sq": (control_sq,full.control_rms**2),
              "global_ratio": (ratio,full.rms_ratio), "bootstrap_table_point": (ratio,reference.ratio),
              "sum_weights": (table.control_weight.sum(),1.0),
              "signed_sum": (table.signed_contribution_to_ratio_sq_minus_one.sum(),ratio**2-1)}
    for actual, expected in checks.values():
        np.testing.assert_allclose(actual,expected,atol=TOL,rtol=0)
    table.sort_values("control_weight",ascending=False).to_csv(out / "S19_weights.csv",index=False)
    record = {k:{"computed":v[0],"archived_or_identity":v[1],"absolute_error":abs(v[0]-v[1])} for k,v in checks.items()}
    (out / "weight_checks.json").write_text(json.dumps({"absolute_tolerance":TOL,"checks":record},indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
