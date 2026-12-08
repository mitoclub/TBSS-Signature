"""Map codons to residues and fit individual position models in stage 7"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import sys
import warnings

import numpy as np
import statsmodels.api as sm

_STAGE6 = Path(__file__).resolve().parent.parent / "6amino_acid_shift"
if str(_STAGE6) not in sys.path:
    sys.path.insert(0, str(_STAGE6))

from amino_acid_shift import TABLE2, translate_table2  # noqa: E402

STOP_CODONS = frozenset(codon for codon, residue in TABLE2.items() if residue == "*")
"""TAA, TAG, AGA, and AGG under vertebrate mitochondrial table 2."""

SENSE_RESIDUES = frozenset(residue for residue in TABLE2.values() if residue != "*")
INCOMPLETE_STOP_FRAGMENTS = frozenset({"T", "TA"})
"""Terminal fragments completed to TAA by polyadenylation of the mRNA."""

NUCLEOTIDES = frozenset("ACGT")

AMINO_ACID_CATEGORIES: dict[str, tuple[str, frozenset[str] | None]] = {
    "Asn": ("N", None),
    "Lys": ("K", None),
    "Gly": ("G", None),
    "Pro": ("P", None),
    "Phe": ("F", None),
    "Leu(TTA/TTG)": ("L", frozenset({"TTA", "TTG"})),
}
"""Category -> (residue, codons).  ``None`` accepts every codon of the residue.

``Leu(TTA/TTG)`` is a leucine encoded by TTA or TTG.  Leucines encoded by any
other codon are ``y = 0`` like every other residue, so the category is the
unconditional share of TTA/TTG leucines among all valid positions.
"""

GLM_FIT_SETTINGS = {"method": "IRLS", "maxiter": 100, "tol": 1e-8}
FIT_METHOD = "statsmodels GLM, Binomial(logit), IRLS maximum likelihood"
NOT_FITTED = "not fitted"
MIN_EVENTS_PER_CLASS = 5
"""Default rare-event threshold; the notebook passes its own explicit value."""

FITTED_PROBABILITY_EPS = 10 * np.finfo(float).eps
"""The threshold below which R's glm.fit calls a fitted probability 0 or 1."""

BENIGN_WARNINGS = (DeprecationWarning, PendingDeprecationWarning, FutureWarning)
FIT_STATUSES = ("estimable", "rare_events", "not_estimable", "fit_failed")


@dataclass(frozen=True)
class SequencePositions:
    """Per-residue arrays retain masked coordinates and exclude terminal stops"""

    protein_length: int
    residues: np.ndarray
    codons: np.ndarray
    x: np.ndarray
    valid: np.ndarray
    exclusion_reason: np.ndarray
    terminal_material: str
    terminal_class: str
    problems: tuple[str, ...]

    @property
    def usable(self) -> bool:
        return not self.problems

    @property
    def record_reason(self) -> str:
        return ";".join(self.problems) if self.problems else "ok"


def classify_terminal_material(material: str) -> str:
    """Name the nucleotides that follow the last sense codon of a CDS."""

    if material == "":
        return "none"
    if material in STOP_CODONS:
        return "complete_stop"
    if material in INCOMPLETE_STOP_FRAGMENTS:
        return f"incomplete_stop_{material}"
    return "invalid"


def sequence_positions(
    coding_cds_sequence: str,
    protein: str,
    *,
    apply_start_rule: bool = True,
    paired_protein: str | None = None,
) -> SequencePositions:
    """Map the first ``L`` codons of the already framed CDS to the protein.

    Check translation against the protein and optional paired record. Allow a
    trailing stop or ``T``/``TA`` and mask ambiguous positions in place.
    """

    coding = str(coding_cds_sequence).strip().upper()
    protein = str(protein).strip().upper()
    length = len(protein)
    problems: list[str] = []
    if length < 2:
        problems.append("protein_shorter_than_2_residues")
    if "*" in protein:
        problems.append("stop_inside_protein")
    if len(coding) < 3 * length:
        problems.append("cds_shorter_than_protein")
    codon_region = coding[: 3 * length]
    if translate_table2(codon_region, apply_start_rule=apply_start_rule) != protein:
        problems.append("codons_do_not_reproduce_protein")
    if paired_protein is not None:
        paired = str(paired_protein).replace(" ", "").upper().rstrip("*")
        if paired != protein:
            problems.append("paired_protein_mismatch")
    terminal = coding[3 * length:]
    terminal_class = classify_terminal_material(terminal)
    if terminal_class == "invalid":
        problems.append("frame_error_or_unrecognised_terminal_material")

    codons = np.array(
        [codon_region[start:start + 3] for start in range(0, 3 * length, 3)],
        dtype="<U3",
    )
    residues = np.array(list(protein), dtype="<U1")
    ambiguous_codon = np.array(
        [len(codon) != 3 or not set(codon) <= NUCLEOTIDES for codon in codons],
        dtype=bool,
    )
    unknown_residue = ~np.isin(residues, sorted(SENSE_RESIDUES))
    exclusion_reason = np.where(
        ambiguous_codon,
        "ambiguous_codon",
        np.where(unknown_residue, "unknown_residue", ""),
    )
    if length >= 2:
        x = np.arange(length, dtype=float) / (length - 1)
    else:
        x = np.full(length, np.nan)
    return SequencePositions(
        protein_length=length,
        residues=residues,
        codons=codons,
        x=x,
        valid=exclusion_reason == "",
        exclusion_reason=exclusion_reason,
        terminal_material=terminal,
        terminal_class=terminal_class,
        problems=tuple(problems),
    )


def category_indicator(positions: SequencePositions, category: str) -> np.ndarray:
    """Return an int8 indicator over all residues. Subset by ``positions.valid``"""

    residue, codons = AMINO_ACID_CATEGORIES[category]
    hit = positions.residues == residue
    if codons is not None:
        hit &= np.isin(positions.codons, sorted(codons))
    return hit.astype(np.int8)


def detect_separation(x: np.ndarray, y: np.ndarray) -> tuple[str, str]:
    """Return the type of separation and the end occupied by targets.

    Disjoint position ranges imply complete separation. Ranges that meet at a
    tied boundary imply quasi-complete separation.
    """

    targets = x[y == 1]
    others = x[y == 0]
    if targets.min() >= others.max():
        return ("complete" if targets.min() > others.max() else "quasi_complete"), "C-terminal"
    if targets.max() <= others.min():
        return ("complete" if targets.max() < others.min() else "quasi_complete"), "N-terminal"
    return "", ""


def not_estimable_result(
    reason: str,
    *,
    n_positions: float = np.nan,
    n_target: float = np.nan,
) -> dict[str, object]:
    """A result row without coefficients: NaN estimates, never zeros."""

    return {
        "n_positions": n_positions,
        "n_target": n_target,
        "n_non_target": n_positions - n_target,
        "intercept": np.nan,
        "beta": np.nan,
        "standard_error": np.nan,
        "p_value": np.nan,
        "ci_low": np.nan,
        "ci_high": np.nan,
        "fit_method": NOT_FITTED,
        "converged": None,
        "n_iterations": np.nan,
        "separation": "",
        "fit_status": "not_estimable",
        "fit_reason": reason,
        "fit_warnings": "",
        "eligible_for_aggregation": False,
    }


def _warning_text(caught: list[warnings.WarningMessage]) -> str:
    messages = [f"{item.category.__name__}: {item.message}" for item in caught]
    return "; ".join(dict.fromkeys(messages))


def fit_position_model(
    x: np.ndarray,
    y: np.ndarray,
    *,
    min_events: int = MIN_EVENTS_PER_CLASS,
) -> dict[str, object]:
    """Fit an intercept and slope by binomial MLE on valid sequence positions.

    Return diagnostics for every fit. Separation gives missing coefficients
    even when IRLS converges. Valid slopes with fewer than ``min_events`` in
    either class are retained for diagnostics only.
    """

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 1 or x.shape != y.shape:
        raise ValueError("x and y must be one-dimensional arrays of equal length")
    if not np.isfinite(x).all():
        raise ValueError("x must be finite")
    if not np.isin(y, (0.0, 1.0)).all():
        raise ValueError("y must contain only 0 and 1")

    n_positions = int(x.size)
    n_target = int(y.sum())
    if np.unique(x).size < 2:
        return not_estimable_result(
            "fewer_than_2_distinct_positions", n_positions=n_positions, n_target=n_target
        )
    if n_target == 0:
        return not_estimable_result(
            "no_target_events", n_positions=n_positions, n_target=n_target
        )
    if n_target == n_positions:
        return not_estimable_result(
            "no_non_target_positions", n_positions=n_positions, n_target=n_target
        )
    separation, side = detect_separation(x, y)

    design = np.column_stack((np.ones_like(x), x))
    error: Exception | None = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            fitted = sm.GLM(y, design, family=sm.families.Binomial()).fit(
                **GLM_FIT_SETTINGS
            )
            params = np.asarray(fitted.params, dtype=float)
            covariance = np.asarray(fitted.cov_params(), dtype=float)
            p_value = float(np.asarray(fitted.pvalues, dtype=float)[1])
            interval = np.asarray(fitted.conf_int(alpha=0.05), dtype=float)[1]
            mu = np.asarray(fitted.mu, dtype=float)
            converged = bool(fitted.converged)
            iterations = int(fitted.fit_history["iteration"])
        except Exception as fit_error:  # Preserve the failure in the result row
            error = fit_error
    diagnostic = [item for item in caught if not issubclass(item.category, BENIGN_WARNINGS)]

    row = not_estimable_result("", n_positions=n_positions, n_target=n_target)
    row.update(fit_method=FIT_METHOD, fit_warnings=_warning_text(caught))
    if separation:
        row.update(separation=f"{separation}:{side}", fit_reason=f"{separation}_separation")
        if error is None:
            row.update(converged=converged, n_iterations=iterations)
        return row
    if error is not None:
        row.update(fit_status="fit_failed", fit_reason=f"exception:{type(error).__name__}")
        return row
    row.update(converged=converged, n_iterations=iterations)
    variances = np.diag(covariance)
    if not converged:
        reason = "not_converged"
    elif not (
        np.isfinite(params).all()
        and np.isfinite(covariance).all()
        and (variances > 0).all()
        and np.isfinite(p_value)
        and np.isfinite(interval).all()
    ):
        reason = "non_finite_estimate_or_covariance"
    elif diagnostic:
        reason = "statsmodels_or_numerical_warning"
    elif (mu < FITTED_PROBABILITY_EPS).any() or (mu > 1 - FITTED_PROBABILITY_EPS).any():
        reason = "fitted_probability_numerically_0_or_1"
    else:
        reason = ""
    if reason:
        row.update(fit_status="fit_failed", fit_reason=reason)
        return row

    row.update(
        intercept=params[0],
        beta=params[1],
        standard_error=float(np.sqrt(variances[1])),
        p_value=p_value,
        ci_low=interval[0],
        ci_high=interval[1],
    )
    n_non_target = n_positions - n_target
    if n_target < min_events or n_non_target < min_events:
        rare_class = "target_events" if n_target < min_events else "non_target_positions"
        row.update(fit_status="rare_events", fit_reason=f"fewer_than_{min_events}_{rare_class}")
        return row
    row.update(fit_status="estimable", fit_reason="ok", eligible_for_aggregation=True)
    return row


__all__ = [
    "AMINO_ACID_CATEGORIES",
    "BENIGN_WARNINGS",
    "FIT_METHOD",
    "FIT_STATUSES",
    "FITTED_PROBABILITY_EPS",
    "GLM_FIT_SETTINGS",
    "INCOMPLETE_STOP_FRAGMENTS",
    "MIN_EVENTS_PER_CLASS",
    "NOT_FITTED",
    "STOP_CODONS",
    "SequencePositions",
    "category_indicator",
    "classify_terminal_material",
    "detect_separation",
    "fit_position_model",
    "not_estimable_result",
    "sequence_positions",
]
