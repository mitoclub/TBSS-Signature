"""Residue positions and one logistic position model for stage 7.

Stage 7 asks whether six amino-acid categories become more or less frequent
from the N- to the C-terminus inside each mitochondrial protein.  This module
does only the two steps that ``verify_gradient.py`` must check independently of
the notebook:

1. ``sequence_positions`` maps every residue of a validated stage-6 CDS/protein
   pair to its own codon and to the normalised position
   ``x = (i - 1) / (L - 1)``;
2. ``fit_position_model`` fits ``logit P(y = 1 | x) = beta_0 + beta_1 * x`` for
   one category in one sequence and classifies the fit.

The statistical setup, aggregation, and figures live in
``AminoAcidGradient.ipynb``.  The genetic code is not repeated here:
translation table 2 and its start rule come from the stage-6 module
``amino_acid_shift``.
"""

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
    """One protein residue per row, with its codon and original coordinate.

    Arrays have length ``protein_length``: masked residues keep their place,
    so ``x[valid]`` are the original coordinates of the valid residues.  The
    terminal stop codon or the incomplete stop fragment is never a position.
    """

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
    """Pair the ``L`` residues of a protein with the first ``L`` codons.

    ``coding_cds_sequence`` must already start at the selected reading frame
    (stage 6 stores it that way), so ``codon_start`` is not applied again.  The
    record is usable only when those codons reproduce the protein under table 2
    with the record's start rule, the optional paired protein agrees, and the
    remaining terminal material is empty, a complete stop codon, or ``T``/``TA``.
    Residues ``X`` and codons with non-ACGT bases are masked, not removed.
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
    """Binary event vector (int8) of one category over all ``L`` positions.

    Masked positions get 0 here; callers must still drop them with
    ``positions.valid``, which is shared by all six categories.
    """

    residue, codons = AMINO_ACID_CATEGORIES[category]
    hit = positions.residues == residue
    if codons is not None:
        hit &= np.isin(positions.codons, sorted(codons))
    return hit.astype(np.int8)


def detect_separation(x: np.ndarray, y: np.ndarray) -> tuple[str, str]:
    """Return ``(kind, side)`` of a separation of binary ``y`` along ``x``.

    With an intercept and one covariate, the maximum-likelihood estimate exists
    exactly when the target and non-target position ranges overlap.  ``kind`` is
    ``'complete'`` when every target position lies strictly beyond every other
    position and ``'quasi_complete'`` when the ranges touch only at tied ``x``.
    ``side`` names the protein end held by the targets: ``'C-terminal'`` (the
    slope would diverge to +inf) or ``'N-terminal'`` (to -inf).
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
    """Fit ``logit P(y = 1 | x) = intercept + beta * x`` by ordinary MLE.

    ``x`` and ``y`` hold the valid positions of one sequence only.  The design
    matrix carries an explicit column of ones, so ``intercept`` and ``beta`` are
    enough to redraw the fitted curve ``expit(intercept + beta * x)``.

    Status rules, applied in this order and independent of the slope's sign or
    p-value:

    * ``not_estimable`` before fitting: fewer than two distinct positions, no
      target event, or no non-target position;
    * ``not_estimable`` after fitting: complete or quasi-complete separation
      along ``x`` (the MLE does not exist, whatever ``converged`` says);
    * ``fit_failed``: an exception, no convergence, a non-finite coefficient or
      covariance, any statsmodels or numerical warning, or a fitted probability
      numerically 0 or 1;
    * ``rare_events``: a valid MLE from fewer than ``min_events`` targets or
      non-targets; its numbers are kept but it is not aggregated;
    * ``estimable``: everything else, the only status eligible for aggregation.

    Coefficients of ``not_estimable`` and ``fit_failed`` fits are NaN.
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
        except Exception as fit_error:  # recorded as a fit failure, not raised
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
