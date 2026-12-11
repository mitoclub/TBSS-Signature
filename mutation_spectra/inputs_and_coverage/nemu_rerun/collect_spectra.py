"""Rebuild article-style Expected, filter reconstructed events, and derive SBS12/192"""

import argparse
from collections import Counter
from pathlib import Path

from Bio import SeqIO
import numpy as np
import pandas as pd
from pymutspec.annotation import CodonAnnotation
from pymutspec.constants import possible_sbs12, possible_sbs192


ARTICLE_LENGTH = {'CO1': 1500, 'Cytb': 1000, 'ND2': 900, 'CO3': 650}
KEYS = ['Gene', 'TaxID']
TRANSITIONS = {'A>G', 'C>T', 'G>A', 'T>C'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path, help='CSV with Gene, TaxID, MSA, Events')
    parser.add_argument('output', type=Path)
    parser.add_argument('--length-cutoffs', type=Path, help='Additional CSV of pre-specified Gene, MinColumns')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    cutoffs = ARTICLE_LENGTH.copy()
    if args.length_cutoffs:
        extra = pd.read_csv(args.length_cutoffs)
        cutoffs.update(dict(zip(extra.Gene, extra.MinColumns)))
    manifest = pd.read_csv(args.manifest, dtype={'TaxID': str})
    if manifest.duplicated(KEYS).any() or set(manifest.Gene) - set(cutoffs):
        raise ValueError('Require unique Gene/TaxID rows and explicit alignment cutoffs for every gene')

    annotator = CodonAnnotation(gencode=2)
    expected_rows, events, prefilter = [], [], []
    for sample in manifest.itertuples(index=False):
        records = [str(record.seq).upper() for record in SeqIO.parse(sample.MSA, 'fasta')
                   if record.id != 'OUTGRP']
        retained = [seq for seq in records if sum(seq.count(base) for base in 'ACGT') > 0.8 * len(seq)]
        if not retained or len(retained[0]) <= cutoffs[sample.Gene]:
            prefilter.append((sample.Gene, sample.TaxID, 'alignment_cutoff'))
            continue
        sums = Counter()
        for seq in retained:
            sbs12, sbs192 = annotator.collect_exp_mut_freqs(seq, labels=['syn'])
            sums.update(sbs12['syn'])
            sums.update(sbs192['syn'])
        expected_rows.append({
            'Gene': sample.Gene, 'TaxID': sample.TaxID, 'MSASequences': len(retained),
            'MSAColumns': len(retained[0]),
            **{mut: sums[mut] / len(retained) for mut in [*possible_sbs12, *possible_sbs192]},
        })
        raw = pd.read_csv(sample.Events, sep='\t').rename(columns={'PosInGene': 'Site', 'Label': 'MutType'})
        events.append(raw.assign(Gene=sample.Gene, TaxID=sample.TaxID))
    expected = pd.DataFrame(expected_rows)
    pd.DataFrame(prefilter, columns=[*KEYS, 'Reason']).to_csv(args.output / 'excluded_alignments.csv', index=False)
    if not events:
        raise ValueError('No alignments meet the specified cutoffs')
    expected.to_csv(args.output / 'expected.csv', index=False)

    observed = pd.concat(events, ignore_index=True)
    observed = observed.loc[observed.MutType.gt(0)].copy()
    edges = [*KEYS, 'AltNode']
    weight = observed.groupby(edges).ProbaMut.sum().rename('EdgeWeight')
    q1, q3 = weight.quantile([0.25, 0.75])
    cutoff = q3 + 1.5 * (q3 - q1)
    observed = observed.join(weight, on=edges).loc[lambda data: data.EdgeWeight.le(cutoff)].copy()
    observed['IsTransition'] = observed.Mut.str.slice(2, 5).isin(TRANSITIONS)
    grouped = observed.groupby(KEYS)
    qc = grouped.ProbaMut.sum().rename('ObservedWeight').to_frame()
    qc['DistinctTransitions'] = observed.loc[observed.IsTransition].groupby(KEYS).Mut.nunique()
    qc['DistinctTransitions'] = qc.DistinctTransitions.fillna(0).astype(int)
    qc['TransitionShare'] = grouped.IsTransition.mean()
    qc = expected[KEYS].merge(qc.reset_index(), on=KEYS, how='left')
    qc['EdgeWeightCutoff'] = cutoff
    qc['Passed'] = qc.ObservedWeight.ge(20) & qc.DistinctTransitions.ge(16) & qc.TransitionShare.gt(0.65)
    qc.to_csv(args.output / 'profile_qc.csv', index=False)
    observed = observed.merge(qc.loc[qc.Passed, KEYS], on=KEYS, validate='many_to_one')
    observed.to_csv(args.output / 'obs_muts.csv', index=False)

    for size, labels in [(12, possible_sbs12), (192, possible_sbs192)]:
        counts = observed.assign(Mut=observed.Mut.str.slice(2, 5) if size == 12 else observed.Mut)
        counts = counts.groupby([*KEYS, 'Mut']).ProbaMut.sum().rename('Observed').reset_index()
        spectrum = expected.merge(qc.loc[qc.Passed, KEYS], on=KEYS).melt(
            id_vars=KEYS, value_vars=labels, var_name='Mut', value_name='Expected',
        ).merge(counts, on=[*KEYS, 'Mut'], how='left', validate='one_to_one')
        spectrum['Observed'] = spectrum.Observed.fillna(0)
        raw = spectrum.Observed.div(spectrum.Expected.where(spectrum.Expected.gt(0))).fillna(0)
        total = raw.groupby([spectrum[key] for key in KEYS]).transform('sum')
        if (total <= 0).any():
            raise ValueError(f'Zero adjusted spectrum total for SBS{size}')
        spectrum['MutSpec'] = raw.div(total)
        spectrum.to_csv(args.output / f'MutSpec{size}.csv', index=False)
