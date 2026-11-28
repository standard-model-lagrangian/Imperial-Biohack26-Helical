"""Donor-aware helpers shared by the runners (layer choice) and the scoring stage."""
from __future__ import annotations

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def donor_means(E: np.ndarray, donors: np.ndarray, y: np.ndarray):
    uniq = np.unique(donors)
    M = np.stack([E[donors == d].mean(0) for d in uniq])
    yd = np.array([y[donors == d][0] for d in uniq])
    return M, yd, uniq


def _clf():
    return make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=5000))


def donor_cv_auroc(E: np.ndarray, donors: np.ndarray, y: np.ndarray, seed: int = 0) -> float:
    """Held-out-donor AUROC of inflamed (1) vs healthy (0), on donor-averaged embeddings."""
    M, yd, _ = donor_means(E.astype(np.float64), donors, y)
    n_min = min((yd == 0).sum(), (yd == 1).sum())
    if n_min < 2:
        return float("nan")
    k = int(min(5, n_min))
    pred = np.zeros(len(yd))
    for tr, te in StratifiedKFold(k, shuffle=True, random_state=seed).split(M, yd):
        pred[te] = _clf().fit(M[tr], yd[tr]).decision_function(M[te])
    return float(roc_auc_score(yd, pred))


def fit_axis(E: np.ndarray, donors: np.ndarray, y: np.ndarray):
    """Disease axis: classifier fitted on donor means. Returns a scoring function (higher = inflamed)."""
    M, yd, _ = donor_means(E.astype(np.float64), donors, y)
    clf = _clf().fit(M, yd)
    return lambda X: clf.decision_function(np.asarray(X, dtype=np.float64))


def cosine_dist(A: np.ndarray, b: np.ndarray) -> np.ndarray:
    A = A.astype(np.float64)
    b = b.astype(np.float64)
    return 1 - (A @ b) / (np.linalg.norm(A, axis=-1) * np.linalg.norm(b) + 1e-12)
