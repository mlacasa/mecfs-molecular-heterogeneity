"""Geometric summaries of participant-by-feature tables in a fixed baseline basis."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import rankdata

def matrix(values, minimum=1):
    x = np.asarray(values, dtype=float)
    if x.ndim != 2 or len(x) < minimum or not x.shape[1] or not np.isfinite(x).all():
        raise ValueError("Expected a finite sample-by-feature matrix with enough rows.")
    return x

@dataclass
class Block:
    columns: tuple
    mean: np.ndarray
    scale: np.ndarray
    loadings: np.ndarray

    def project(self, frame):
        if not frame.columns.is_unique or not frame.index.is_unique:
            raise ValueError("Duplicate feature or sample labels.")
        values = matrix(frame.loc[:, list(self.columns)])
        return ((values - self.mean) / self.scale) @ self.loadings.T

def fit_blocks(baseline, membership, retain=0.80, standardize=True):
    """Fit on baseline rows only. Membership maps each input column to one block."""
    if not (0 < retain <= 1) or not baseline.columns.is_unique or not baseline.index.is_unique:
        raise ValueError("Invalid threshold or duplicate labels.")
    matrix(baseline, 2)
    labels = pd.Series(membership).reindex(baseline.columns)
    if labels.isna().any():
        raise ValueError("Missing block assignment.")
    blocks = {}
    for name in sorted(labels.unique()):
        frame = baseline.loc[:, labels.eq(name)]
        scale = frame.std(ddof=1)
        keep = scale.gt(1e-12)
        frame = frame.loc[:, keep]
        if frame.empty:
            continue
        mean = frame.mean().to_numpy()
        denom = scale[keep].to_numpy() if standardize else np.ones(frame.shape[1])
        _, singular, vt = np.linalg.svd((frame.to_numpy()-mean)/denom, full_matrices=False)
        inertia = singular**2
        k = min(len(vt), 1 + np.searchsorted(np.cumsum(inertia)/inertia.sum(), retain))
        weights = vt[:k].copy()
        anchors = np.abs(weights).argmax(axis=1)
        weights *= np.sign(weights[np.arange(k), anchors])[:, None]
        blocks[name] = Block(tuple(frame.columns), mean, denom, weights)
    if not blocks:
        raise ValueError("No variable baseline feature.")
    return blocks

def dispersion(scores):
    return np.sqrt(2 * matrix(scores, 2).var(axis=0, ddof=1).sum())

def polar(scores, center):
    v = matrix(scores) - np.asarray(center)
    r = np.linalg.norm(v, axis=1)
    u = np.divide(v, r[:,None], out=np.full_like(v, np.nan), where=r[:,None]>1e-12)
    return r, u

def chemical_contributions(block, patient_scores, control_scores):
    p = matrix(patient_scores, 2) @ block.loadings
    c = matrix(control_scores, 2) @ block.loadings
    return pd.Series(2*(p.var(0,ddof=1)-c.var(0,ddof=1)),index=block.columns)

def persistence(baseline, followup):
    """Both frames must contain the same paired donor IDs and coordinate labels."""
    if not baseline.index.is_unique or not followup.index.is_unique or set(baseline.index)!=set(followup.index):
        raise ValueError("Supply one baseline and follow-up per matched donor.")
    if not baseline.columns.equals(followup.columns):
        raise ValueError("Follow-up scores need the same ordered axes.")
    d = cdist(matrix(baseline,2),matrix(followup.loc[baseline.index],2))
    own = d.diagonal()[:,None]
    mask = ~np.eye(len(d),dtype=bool)
    return float(((own<d) + 0.5*(own==d))[mask].mean())

def neighbour_weights(scores,k=5):
    x = matrix(scores,2)
    if not 0 < k < len(x):
        raise ValueError("Require 0 < k < number of donors.")
    d = cdist(x,x)
    np.fill_diagonal(d,np.inf)
    cutoff = np.partition(d,k-1,axis=1)[:,k-1,None]
    inside,ties = d<cutoff,d==cutoff
    return inside + ties*((k-inside.sum(1))/ties.sum(1))[:,None]

def partial_rank(a,b,design):
    """Pass an aligned design including intercept and already encoded covariates."""
    design = matrix(design,3)
    if len(a)!=len(b) or len(a)!=len(design) or not np.isfinite(np.column_stack([a,b])).all():
        raise ValueError("Need aligned complete observations.")
    ranks = rankdata(np.column_stack([a,b]),axis=0)
    residual = ranks - design @ np.linalg.lstsq(design,ranks,rcond=None)[0]
    return np.corrcoef(residual.T)[0,1] if residual.std(0).min()>1e-12 else np.nan
