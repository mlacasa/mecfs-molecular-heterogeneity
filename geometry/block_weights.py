"""Decompose a concatenated Euclidean RMS contrast using within-group block RMS."""
import numpy as np
import pandas as pd


def block_weights(patient_rms, control_rms):
    """Inputs have one identically ordered entry per block, on the same donors per group."""
    patient = np.asarray(patient_rms, dtype=float)
    control = np.asarray(control_rms, dtype=float)
    if patient.ndim != 1 or patient.size == 0 or patient.shape != control.shape:
        raise ValueError("Supply nonempty aligned vectors of group RMS values")
    if not (np.isfinite(patient).all() and np.isfinite(control).all()) or min(patient.min(), control.min()) < 0:
        raise ValueError("RMS values must be finite and nonnegative")

    patient_sq = np.square(patient)
    control_sq = np.square(control)
    delta = patient_sq - control_sq
    total = control_sq.sum()
    ratio = np.divide(patient, control, out=np.full(patient.shape, np.nan), where=control > 0)
    return pd.DataFrame({
        "patient_rms_sq": patient_sq, "control_rms_sq": control_sq, "difference_sq": delta,
        "block_rms_ratio": ratio,
        "control_weight": control_sq / total if total > 0 else np.nan,
        "signed_contribution_to_ratio_sq_minus_one": delta / total if total > 0 else np.nan,
    })
