"""Select eight COX1 queries and check species and outgroup BLAST retrieval"""

import argparse
from pathlib import Path
import re
import subprocess

from Bio import SeqIO
import pandas as pd


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prepared', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--taxdump', required=True, type=Path)
    parser.add_argument('--tblastn', default='tblastn')
    args = parser.parse_args()
    prepared = args.prepared.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    gene = prepared / 'CO1'
    source = Path(__file__).resolve().parents[1] / 'source_data'
    spectra = pd.read_csv(source / 'MutSpecVertebrates12.csv.gz', usecols=['Species', 'Gene', 'Class'])
    published = set(spectra.loc[spectra.Gene.eq('CO1') & spectra.Class.eq('Mammalia'), 'Species'])
    available = pd.read_csv(prepared / 'species_gene.csv').query("Gene == 'CO1' and HasQuery").copy()
    available['PublishedCO1'] = available.Species.str.replace(' ', '_').isin(published)
    available['Bin'] = pd.cut(available.UniqueNUC, [9, 19, 49, 99, float('inf')], labels=False)
    mapping = pd.read_csv(gene / 'nucleotide_ids.tsv', sep='\t')
    nodes = pd.read_csv(args.taxdump / 'nodes.dmp', sep=r'\t\|\t', engine='python',
                        header=None, usecols=[0, 1, 2], names=['TaxID', 'Parent', 'Rank'])
    parents = nodes.set_index('TaxID').Parent.to_dict()
    family_ids = set(nodes.loc[nodes.Rank.eq('family'), 'TaxID'])
    families = {}
    for taxid in mapping.TaxID.unique():
        ancestor = taxid
        while ancestor not in family_ids and ancestor in parents and ancestor != parents[ancestor]:
            ancestor = parents[ancestor]
        if ancestor in family_ids:
            families[taxid] = ancestor
    families = pd.Series(families, dtype='int64')
    available['FamilyTaxID'] = available.TaxID.map(families)
    available = available.dropna(subset=['FamilyTaxID'])
    preferred = ['Homo sapiens', 'Mus musculus', 'Bos taurus', 'Rattus norvegicus']
    available['Priority'] = available.Species.map({name: i for i, name in enumerate(preferred)}).fillna(99)
    selected = (available.sort_values(['Bin', 'PublishedCO1', 'Priority', 'UniqueNUC', 'TaxID'],
                                      ascending=[True, False, True, False, True])
                .groupby('Bin', sort=True).head(2).copy())
    queries = {int(re.search(r'\[(\d+)\]', record.description)[1]): record
               for record in SeqIO.parse(gene / 'proteins.fasta', 'fasta')}
    SeqIO.write([queries[taxid] for taxid in selected.TaxID], output / 'cox1_smoke.fasta', 'fasta')
    selected.drop(columns='Priority').to_csv(output / 'samples.csv', index=False)
    rows = []
    for sample in selected.itertuples(index=False):
        query = output / f'{sample.TaxID}.fasta'
        SeqIO.write(queries[sample.TaxID], query, 'fasta')
        relatives = families.index[families.eq(sample.FamilyTaxID) & (families.index != sample.TaxID)]
        for label, taxids, identity, cap in [
            ('species', [sample.TaxID], 80, 2000), ('outgroup', relatives, 70, 10),
        ]:
            if not len(taxids):
                rows.append((sample.TaxID, label, 0, ''))
                continue
            allowed = output / f'{sample.TaxID}_{label}_taxids.txt'
            allowed.write_text(''.join(f'{taxid}\n' for taxid in taxids), encoding='ascii')
            hits = output / f'{sample.TaxID}_{label}.tsv'
            subprocess.run([args.tblastn, '-query', str(query), '-db', str(gene / 'midori'),
                            '-db_gencode', '2', '-evalue', '0.0001', '-max_target_seqs', str(cap),
                            '-num_threads', '2', '-taxidlist', str(allowed), '-no_taxid_expansion',
                            '-outfmt', '6 saccver pident length qlen staxids', '-out', str(hits)], check=True)
            passing = {}
            for hit in hits.read_text(encoding='ascii').splitlines():
                identifier, ident, length, qlen, hit_taxid = hit.split('\t')
                if int(hit_taxid) not in taxids:
                    raise ValueError(f'BLAST returned unexpected TaxID {hit_taxid}')
                if float(ident) > identity and 2 * int(length) > int(qlen):
                    passing[identifier] = hit_taxid
            rows.append((sample.TaxID, label, len(passing), next(iter(passing.values()), '')))
    summary = pd.DataFrame(rows, columns=['TaxID', 'Search', 'PassingHits', 'TopHitTaxID'])
    summary.merge(selected[['TaxID', 'Species', 'PublishedCO1', 'UniqueNUC']], on='TaxID').to_csv(
        output / 'blast_smoke.csv', index=False,
    )
