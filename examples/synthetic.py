"""Run from repository root with python -m examples.synthetic."""
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist
from geometry import fit_blocks, dispersion, polar, persistence, chemical_contributions, neighbour_weights, partial_rank

def main():
    rng = np.random.default_rng(291126)
    x = pd.DataFrame(rng.normal(size=(32,8)),columns=list("abcdefgh"))
    x.loc[:15,["a","b"]] *= 0.65
    y = x + rng.normal(0,0.30,x.shape)
    blocks = fit_blocks(x,dict(zip(x.columns, ["A"]*4+["B"]*4)))
    for name, block in blocks.items():
        z = block.project(x)
        later = pd.DataFrame(block.project(y),index=x.index)
        patient, control = z[:16], z[16:]
        rms = dispersion(patient)
        np.testing.assert_allclose(rms**2,np.mean(pdist(patient)**2))
        pieces = chemical_contributions(block,patient,control)
        np.testing.assert_allclose(pieces.sum(),rms**2-dispersion(control)**2)
        r,u = polar(z,control.mean(0))
        i,j = np.triu_indices(len(z),1)
        reconstructed = (r[i]-r[j])**2+2*r[i]*r[j]*(1-(u[i]*u[j]).sum(1))
        np.testing.assert_allclose(reconstructed,pdist(z)**2,atol=1e-11)
        paired = persistence(pd.DataFrame(z).iloc[:16],later.iloc[:16].sample(frac=1,random_state=17))
        print(name, "RMS ratio", round(rms/dispersion(control),3), "own closer", round(paired,3))
    # With all distances tied, each of six eligible neighbours has weight 5/6.
    w=neighbour_weights(np.ones((7,1)))
    np.testing.assert_allclose(w.sum(1),5)
    np.testing.assert_allclose(w[0,1:],5/6)
    same=pd.DataFrame(np.ones((4,2)))
    assert persistence(same,same)==.5 and np.isnan(polar(same,[1,1])[1]).all()
    age=rng.normal(size=len(x))
    print("Partial rank example",round(partial_rank(x.a,x.c,np.column_stack([np.ones(len(x)),age])),3))
if __name__ == "__main__":
    main()
