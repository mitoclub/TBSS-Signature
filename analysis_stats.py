"""Statistical calculations shared by the analysis stages"""

import numpy as np


def holm_adjust(p_values) -> np.ndarray:
    """Apply Holm to one family and return adjusted values in input order"""

    values = np.asarray(p_values, dtype=float)
    order = np.argsort(values)
    ranked = values[order] * np.arange(len(values), 0, -1)
    adjusted = np.empty_like(values)
    adjusted[order] = np.minimum(np.maximum.accumulate(ranked), 1.0)
    return adjusted


def bootstrap_estimates(
    values: np.ndarray,
    *,
    n_boot: int,
    random_state: int | np.random.Generator,
    estimate_function=np.mean,
    chunk_size: int = 250,
) -> np.ndarray:
    """Resample rows jointly and estimate each remaining component"""

    rng = np.random.default_rng(random_state)
    n = len(values)
    estimates = np.empty((n_boot, *values.shape[1:]), dtype=float)
    for start in range(0, n_boot, chunk_size):
        stop = min(start + chunk_size, n_boot)
        draws = rng.integers(0, n, size=(stop - start, n))
        estimates[start:stop] = estimate_function(values[draws], axis=1)
    return estimates
