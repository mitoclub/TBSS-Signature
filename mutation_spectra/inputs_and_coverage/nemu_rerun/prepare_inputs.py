"""Build mammalian coverage tables and NeMu inputs from one MIDORI2 release"""

import argparse
from collections import Counter
from contextlib import contextmanager
import csv
import gzip
import hashlib
import io
from itertools import combinations
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile

import pandas as pd


GENES = ('ND1', 'ND2', 'CO1', 'CO2', 'A8', 'A6', 'CO3', 'ND3', 'ND4L', 'ND4', 'ND5', 'ND6', 'Cytb')
THRESHOLDS = (10, 20, 50, 100)
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SPECIES = re.compile(r'(?:^|;)species_(.+)_(\d+)(?:;|$)')
AA = re.compile(r'[ACDEFGHIKLMNPQRSTVWYBXZJUO]+')


@contextmanager
def open_midori(directory, release, kind, gene, proteins='LONGEST'):
    """Read one gzip member from a release ZIP or an existing local archive"""
    molecule, selection = {'nuc': ('NUC', 'UNIQ'), 'aa': ('AA', proteins)}[kind]
    fmt = 'RAW_AA' if kind == 'aa' else 'RAW'
    name = f'MIDORI2_{selection}_{molecule}_{release}_{gene}_{fmt}.fasta.gz'
    path = directory / name
    if path.exists():
        with gzip.open(path, 'rt', encoding='utf-8') as stream:
            yield stream, path.name
        return
    archive = directory / f'MIDORI2_{release}_{fmt}.zip'
    if not archive.is_file():
        yield None, ''
        return
    with ZipFile(archive) as source:
        members = [member for member in source.namelist() if member.rsplit('/', 1)[-1] == name]
        if not members:
            yield None, ''
            return
        with source.open(members[0]) as member, gzip.GzipFile(fileobj=member) as stream:
            with io.TextIOWrapper(stream, encoding='utf-8') as fasta:
                yield fasta, members[0]


def mammal_records(stream):
    """Stream records with an explicit mammalian species rank"""
    header = None
    parts = []
    for line in stream:
        if line.startswith('>'):
            if header:
                yield (*header, ''.join(parts).upper())
            header = None
            parts = []
            if ';class_Mammalia_40674;' not in line and ';Mammalia_40674;' not in line:
                continue
            identifier, lineage = line[1:].strip().split(maxsplit=1)
            match = SPECIES.search(lineage)
            if match:
                name, taxid = match.groups()
                header = (identifier, name, int(taxid), lineage)
        elif header:
            parts.append(line.strip())
    if header:
        yield (*header, ''.join(parts).upper())


def prepare(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    cohort = pd.read_csv(ROOT / 'sequence_composition/cohort/data/midori_gene_sequences.csv.gz',
                         usecols=['Gene', 'TaxID'])
    cohort_taxa = set(cohort.TaxID)
    merged = {}
    if args.taxdump:
        with (args.taxdump / 'merged.dmp').open(encoding='ascii') as stream:
            merged = dict(tuple(map(int, row.rstrip().split('|')[:2])) for row in stream)
        cohort['TaxID'] = cohort['TaxID'].map(lambda x: merged.get(x, x))
        cohort_taxa = set(cohort.TaxID)

    coverage, combinations_rows, intersections = [], [], []
    eligible = {}
    for gene in args.genes:
        hashes = set()
        counts = Counter()
        names = {}
        db_dir = out / gene
        db_dir.mkdir(exist_ok=True)
        nuc_path = db_dir / 'nucleotide.fasta'
        taxmap = db_dir / 'taxid_map.tsv'
        with open_midori(args.source, args.release, 'nuc', gene) as (nuc, nuc_source):
            if nuc is not None:
                with nuc_path.open('w', encoding='ascii', newline='\n') as fasta, \
                        taxmap.open('w', encoding='ascii', newline='\n') as tax, \
                        (db_dir / 'nucleotide_ids.tsv').open('w', encoding='utf-8', newline='') as mapping:
                    writer = csv.writer(mapping, delimiter='\t', lineterminator='\n')
                    writer.writerow(['BlastID', 'AccessionLocus', 'SourceTaxID', 'TaxID', 'Species', 'Lineage'])
                    for identifier, name, source_id, lineage, sequence in mammal_records(nuc):
                        if not sequence:
                            continue
                        taxid = merged.get(source_id, source_id)
                        key = (taxid, hashlib.blake2b(sequence.encode('ascii'), digest_size=16).digest())
                        if key in hashes:
                            continue
                        hashes.add(key)
                        counts[taxid] += 1
                        names[taxid] = name
                        blast_id = f'lcl|{gene}_{len(hashes)}'
                        fasta.write(f'>{blast_id}\n{sequence}\n')
                        tax.write(f'{blast_id}\t{taxid}\n')
                        writer.writerow([blast_id, identifier, source_id, taxid, name, lineage])

        reps, aa_sources = {}, []
        missing = {taxid for taxid, count in counts.items() if count >= THRESHOLDS[0]}
        for selection in ('LONGEST', 'TOTAL'):
            if not missing:
                break
            with open_midori(args.source, args.release, 'aa', gene, selection) as (aa, aa_source):
                if aa is None:
                    continue
                aa_sources.append(aa_source)
                for identifier, _, taxid, _, sequence in mammal_records(aa):
                    taxid = merged.get(taxid, taxid)
                    if taxid not in missing:
                        continue
                    sequence = sequence.rstrip('*')
                    if len(sequence) < 30 or AA.fullmatch(sequence) is None:
                        continue
                    score = (-len(sequence), sequence.count('X'), identifier)
                    if taxid not in reps or score < reps[taxid][0]:
                        reps[taxid] = (score, sequence, selection)
            missing.difference_update(reps)
        with (db_dir / 'proteins.fasta').open('w', encoding='ascii', newline='\n') as fasta:
            for taxid, (score, sequence, _) in sorted(reps.items()):
                fasta.write(f'>{score[2]} {gene} [{taxid}]\n{sequence}\n')
        for taxid, count in sorted(counts.items()):
            query_source = reps[taxid][2] if taxid in reps else ''
            combinations_rows.append((gene, taxid, names[taxid], count, taxid in reps, query_source))
        for threshold in THRESHOLDS:
            taxa = {taxid for taxid, count in counts.items() if count >= threshold}
            if nuc_source:
                eligible[gene, threshold] = taxa
            coverage.append({
                'Gene': gene, 'Threshold': threshold, 'NUCSource': nuc_source, 'AASource': ';'.join(aa_sources),
                'Taxa': len(taxa) if nuc_source else None,
                'TaxaWithQuery': len(taxa & reps.keys()) if nuc_source and aa_sources else None,
                'CohortAnyGene': len(taxa & cohort_taxa) if nuc_source else None,
                'CohortSameGene': len(taxa & set(cohort.loc[cohort.Gene.eq(gene), 'TaxID']))
                if nuc_source and gene in set(cohort.Gene) else None,
            })
        if args.makeblastdb and counts:
            subprocess.run([args.makeblastdb, '-dbtype', 'nucl', '-blastdb_version', '5',
                            '-parse_seqids', '-taxid_map', str(taxmap),
                            '-in', str(nuc_path), '-out', str(db_dir / 'midori')], check=True)
        print(f'{args.release} {gene}: {len(hashes):,} records, {len(reps):,} queries', flush=True)

    for threshold in THRESHOLDS:
        available = {gene: eligible[gene, threshold] for gene in args.genes if (gene, threshold) in eligible}
        for left, right in combinations(available, 2):
            common = available[left] & available[right]
            intersections.append((threshold, f'{left}+{right}', len(common), len(common & cohort_taxa)))
        if available:
            common = set.intersection(*available.values())
            union = set.union(*available.values())
            for label, taxa in [('Intersection', common), ('Union', union)]:
                intersections.append((threshold, f"{label}({'+'.join(available)})",
                                      len(taxa), len(taxa & cohort_taxa)))
    pd.DataFrame(coverage).to_csv(out / 'coverage.csv', index=False)
    pd.DataFrame(combinations_rows, columns=['Gene', 'TaxID', 'Species', 'UniqueNUC', 'HasQuery', 'QuerySource']).to_csv(
        out / 'species_gene.csv', index=False,
    )
    pd.DataFrame(intersections, columns=['Threshold', 'Genes', 'Taxa', 'CohortOverlap']).to_csv(
        out / 'intersections.csv', index=False,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--release', required=True, choices=['GB272', 'GB273'])
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--genes', nargs='+', choices=GENES, default=GENES)
    parser.add_argument('--makeblastdb')
    parser.add_argument('--taxdump', type=Path)
    prepare(parser.parse_args())
