"""Reproduce the two-family representation sensitivity from fingerprinted BioMapAI inputs."""
import argparse
from pathlib import Path
import sys
import os
import tempfile
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from geometry import fit_blocks, dispersion
from applications.xiong.data_d137 import data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staging", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        contexts, group, _, _ = data("BioMapAI", args.staging, Path(tmp))
        hashes = (Path(tmp)/"input_hashes.json").read_text()
    import json
    source_hashes = {Path(name).name: digest for name,digest in json.loads(hashes).items()}
    (args.output/"family_input_hashes.json").write_text(json.dumps(source_hashes,indent=2))
    expected = pd.read_csv(Path(os.environ.get("D138_BASELINE_AGGREGATES", ROOT/"aggregates")) / "familias_y_subfamilias.csv")
    results = []
    with threadpool_limits(limits=1):
        for context in ("QC957","QC730","ZIP730"):
            x, _, labels = contexts[context]
            cases = group.loc[x.index].to_numpy(bool)
            assert (cases.sum(), (~cases).sum()) == (136,79)
            for name in ("Cofactors and Vitamins","Energy"):
                features = labels[labels == name].index
                block = x.loc[:,features]
                z = (block-block.mean())/block.std(ddof=1)
                assert np.isfinite(z).all().all()
                for retain in (0.70,0.80,0.90,None):
                    if retain is None:
                        scores = z.to_numpy()
                        method = "Original standardised"
                    else:
                        fit = fit_blocks(block, labels, retain=retain)[name]
                        scores = fit.project(block)
                        method = f"Block PCA {retain:.0%}"
                    ds = [dispersion(scores[mask]) for mask in (cases,~cases)]
                    np.testing.assert_allclose(ds,[np.sqrt(np.mean(pdist(scores[mask])**2)) for mask in (cases,~cases)],rtol=1e-12)
                    ratio = ds[0]/ds[1]
                    if retain == 0.8:
                        ref = expected[(expected.context==context)&(expected.representation=="system/"+name)]
                        np.testing.assert_allclose(ratio,ref.ratio.item(),atol=1e-12,rtol=0)
                    results.append([context,name,method,len(features),scores.shape[1],int(cases.sum()),int((~cases).sum()),*ds,ratio])
    pd.DataFrame(results,columns=["context","family","representation","features","dimensions","patients","controls","patient_rms","control_rms","ratio"]).to_csv(args.output/"family_retention.csv",index=False)


if __name__=="__main__":
    main()
