"""Transfer reference topology labels through a global protein alignment"""

from collections.abc import Sequence

import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices


ALIGNER = PairwiseAligner(
    mode="global",
    substitution_matrix=substitution_matrices.load("BLOSUM62"),
    open_gap_score=-11,
    extend_gap_score=-1,
)


def project_topology(
    sequence: str,
    reference_sequence: str,
    transmembrane: Sequence[Sequence[int]],
    *,
    intermembrane: Sequence[Sequence[int]] = (),
    matrix: Sequence[Sequence[int]] = (),
) -> tuple[np.ndarray, float]:
    """Project 1-based inclusive reference spans onto the query residues

    Labels 1, 2 and 3 mark transmembrane, intermembrane and matrix positions
    Label 0 marks aligned residues outside all supplied spans
    Label -1 marks query insertions without aligned reference coordinates
    Identity is the fraction of identical residues among aligned pairs
    """
    reference_labels = np.zeros(len(reference_sequence), dtype=np.int8)
    for label, spans in ((1, transmembrane), (2, intermembrane), (3, matrix)):
        for start, end in spans:
            if not 1 <= start <= end <= len(reference_sequence):
                raise ValueError(f"Reference interval {start}–{end} is out of bounds")
            segment = reference_labels[start - 1:end]
            if np.any((segment != 0) & (segment != label)):
                raise ValueError(f"Topology classes overlap within interval {start}–{end}")
            segment[:] = label

    if sequence == reference_sequence:
        return reference_labels, 1.0

    # Biopython returns optimal alignments in a fixed order
    alignment = ALIGNER.align(reference_sequence, sequence)[0]
    labels = np.full(len(sequence), -1, dtype=np.int8)
    reference_blocks, query_blocks = alignment.aligned
    for (reference_start, reference_end), (query_start, query_end) in zip(
        reference_blocks, query_blocks, strict=True
    ):
        labels[query_start:query_end] = reference_labels[reference_start:reference_end]

    counts = alignment.counts()
    identity = counts.identities / counts.aligned if counts.aligned else 0.0
    return labels, identity
