"""Check the squared-distance identity with correlated blocks and zero denominators."""
import numpy as np
from scipy.spatial.distance import pdist
from geometry.block_weights import block_weights


def rms(x):
    return np.sqrt(np.mean(pdist(x)**2))


def main():
    rng = np.random.default_rng(138005)
    patients, controls = [rng.normal(size=(n, 4)) for n in (15, 11)]
    for x in (patients, controls):
        x[:,2] += 2*x[:,0]
    controls[:,3] = 1
    groups = [slice(0,2), slice(2,3), slice(3,4)]
    values = block_weights([rms(patients[:,b]) for b in groups], [rms(controls[:,b]) for b in groups])
    np.testing.assert_allclose([values.patient_rms_sq.sum(),values.control_rms_sq.sum()],
                               [rms(patients)**2,rms(controls)**2])
    np.testing.assert_allclose(values.signed_contribution_to_ratio_sq_minus_one.sum(),(rms(patients)/rms(controls))**2-1)
    assert np.isnan(values.block_rms_ratio.iloc[-1]) and values.difference_sq.iloc[-1] > 0
    zero = block_weights([1,0],[0,0])
    assert zero.control_weight.isna().all() and zero.signed_contribution_to_ratio_sq_minus_one.isna().all()
    np.testing.assert_equal(zero.difference_sq.to_numpy(),[1,0])
    print("Verified correlated blocks, a zero control block and zero total control dispersion.")


if __name__ == "__main__":
    main()
