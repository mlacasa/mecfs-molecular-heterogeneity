"""Check reported precision and unrounded chemical identities against companion tables."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
AGG = ROOT / "aggregates"
OUT = ROOT / "outputs/tables"


def read(name):
    return pd.read_csv(AGG / f"{name}.csv")


def close(actual, target, decimals):
    np.testing.assert_allclose(actual, target, atol=0.5 * 10**-decimals, rtol=0)


def check_quantitative_claims():
    """Reconcile published precision with identifiable rows in companion tables."""
    claims = pd.read_csv(ROOT / "docs/quantitative_claims.csv")
    assert set(claims.paragraph) == {f"R{i}" for i in range(1, 16)}
    sources = {name: pd.read_csv(ROOT / name) for name in claims.source.unique()}
    for claim in claims.itertuples(index=False):
        selection = sources[claim.source]
        for field, accepted in json.loads(claim.row_filter_json).items():
            accepted = accepted if isinstance(accepted, list) else [accepted]
            selection = selection[selection[field].isin(accepted)]
        label = f"{claim.paragraph}, {claim.source}, {claim.row_filter_json}, {claim.field}, {claim.statistic}"
        if len(selection) != claim.expected_rows:
            raise ValueError(f"{label}: found {len(selection)} rows, expected {claim.expected_rows}")
        values = selection[claim.field].to_numpy(dtype=float)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{label}: nonfinite value")
        if claim.statistic == "value":
            actual = values.item()
        elif claim.statistic == "five_uniform_neighbours_pct":
            actual = 100.0 * 5.0 / (values.item() - 1)
        elif claim.statistic == "abs_max":
            actual = np.max(np.abs(values))
        else:
            reductions = {"sum": np.sum, "min": np.min, "max": np.max}
            actual = reductions[claim.statistic](values)
        actual *= claim.multiplier
        if claim.comparison == "rounded":
            tolerance = 0.5 * 10.0 ** -claim.decimal_places if claim.decimal_places else 0.0
            np.testing.assert_allclose(actual, claim.reported, rtol=0, atol=tolerance, err_msg=label)
        elif claim.comparison == "gt":
            assert actual > claim.reported, label
        elif claim.comparison == "lt":
            assert actual < claim.reported, label
        else:
            raise ValueError(f"{label}: unknown comparison {claim.comparison}")
    print(f"Verified {len(claims)} aggregate claims for R1-R15, including figure and table comparators.")


def check_targeted_omission_and_followup():
    omission = read("B_combined_control_omission")
    assert len(omission) == 1
    cell = read("source_T3_cell_populations").set_index("Population")
    close(omission.ratio_full.item(), cell.loc["B cells", "RMS ratio"], 12)
    assert omission.controls_after_omission.item() + 1 == omission.controls_full.item()

    full = read("cruces_QC957_Quest_dos_visitas")
    subset = full[(full.a == "QC957") & (full.b == "Quest")
                  & (full.system_a == "system/Cofactors and Vitamins")
                  & (full.system_b == "system/Inflammation")]
    visits = read("cofactor_inflammation_visits")
    key = ["group", "visit"]
    assert len(subset) == len(visits) == 4
    pd.testing.assert_frame_equal(
        visits.sort_values(key).reset_index(drop=True),
        subset[visits.columns].sort_values(key).reset_index(drop=True),
        check_exact=False, rtol=0, atol=1e-15,
    )


def main():

    check_quantitative_claims()
    check_targeted_omission_and_followup()
    weights = pd.read_csv(OUT / "S19_weights.csv").set_index("system")
    names = ["Cofactors and Vitamins", "Energy", "Lipid"]
    close(weights.loc[names, "control_weight"] * 100, [2.68, 1.48, 39.02], 2)
    close(weights.loc[names[:2], "control_weight"].sum() * 100, 4.16, 2)
    contributions = weights.signed_contribution_to_ratio_sq_minus_one
    close(contributions.loc[names], [.01398, -.00690, .04660], 5)
    close(contributions.sum(), .11829, 5)
    checks = json.loads((OUT / "weight_checks.json").read_text())
    assert all(x["absolute_error"] < 1e-10 for x in checks["checks"].values())

    retention = read("family_retention")
    assert len(retention) == 24 and (retention.patients == 136).all() and (retention.controls == 79).all()
    assert not retention.duplicated(["context", "family", "representation"]).any()
    for family, reported in zip(names, [[1.184, 1.247, 1.233, 1.201], [.740, .738, .730, .744]]):
        values = retention.query("family == @family")
        assert (values.ratio > 1).all() if family == names[0] else (values.ratio < 1).all()
        primary = values.query("context == 'QC957'").set_index("representation")
        close(primary.loc[["Original standardised", "Block PCA 70%", "Block PCA 80%", "Block PCA 90%"], "ratio"], reported, 3)

    chemical = read("metabolites_projected")
    components = read("pc")
    errors = {}
    for name in names[:2]:
        metabolite = chemical[chemical.family == name].set_index("axis")
        pc = components[components.family == name]
        net = weights.loc[name, "difference_sq"]
        errors[name] = max(abs(metabolite.delta_pair_squared.sum() - net), abs(pc.delta_pair_squared.sum() - net))
        assert errors[name] < 1e-10
        close(metabolite.signed_fraction.sum(), 1, 10)
    energy = chemical[chemical.family == "Energy"].set_index("axis")
    tca = energy.loc[["succinate", "fumarate", "malate"], "signed_fraction"] * 100
    close(tca, [28.1, 23.9, 23.8], 1)
    close(tca.sum(), 75.8, 1)
    plasma = read("geometria_RNA").query("context=='plasma'").set_index("representation")
    close(plasma.loc[["global", "block80"], "rho_dist"], [.9996, .9930], 4)
    close(100 * plasma.loc[["global", "block80"], "top5"], [92.4, 76.8], 1)
    rna = read("geometria_RNA").query("representation=='system/metabolic'").set_index("context")
    close(rna.loc[["plasma", "B", "CD4T", "CD8T", "Monocytes", "NK"], "ratio"], [1.202, .591, 1.011, .989, .918, .928], 3)

    follow = pd.read_csv(OUT / "S22_followup.csv")
    assert len(follow) == 16 and (follow.paired * (follow.paired - 1) == follow.comparisons).all()
    for system, own, other, proximity in [
        ("system/Cofactors and Vitamins", [4.240, 3.676], [7.075, 5.401], [89.9, 87.5]),
        ("system/Energy", [3.320, 3.986], [4.269, 4.793], [62.6, 62.2]),
    ]:
        pair = follow.query("representation==@system").set_index("group").loc[["P", "C"]]
        close(pair.own_median, own, 3)
        close(pair.other_median, other, 3)
        close(pair.own_vs_other * 100, proximity, 1)

    profiles = read("todas_modalidades").query("scope=='five_common' and group=='P'").set_index(["a", "b"])
    pairs = [("QC957", "Immune"), ("QC957", "Quest"), ("Species", "KEGG")]
    close(100 * profiles.loc[pairs, "top5"], [5.4, 11.2, 24.4], 1)
    close(profiles.loc[pairs[:2], "radius_rho"], [.157, .440], 3)
    peak = read("pc1_associations").query("release=='continuous' and subset=='all'")
    for group, expected in [("P", [.090, .059, -.356, -.324]), ("C", [.035, .067, -.073, -.073])]:
        part = peak[peak.group == group].set_index("measure")
        close(part.loc[["global_radius", "metabolic_radius", "signed_PC1", "unit_PC1"], "partial"], expected, 3)
    diff = read("peak_distances").query("release=='continuous' and group=='P' and omitted_site=='none' and space=='All blocks'").set_index("metric")
    close(diff.loc[["Euclidean", "angular"], "rho"], [.006, -.005], 3)
    assert (diff.pairs == 1953).all()
    print("Verified dispersion, weighting, chemical sums, proximity, RNA geometry, multimodal neighbours and functional contrasts.")
    print("Maximum differences from family squared-dispersion contrasts:", errors)


if __name__ == "__main__":
    main()
