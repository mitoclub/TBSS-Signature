"""Publish the pre-tree alignment and site opportunities from the pinned NeMu revision"""

import argparse
from pathlib import Path
import subprocess


REVISION = '6f05d72c0733f9efb149dd96ad25cb1f3279dc7c'

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkout', type=Path)
    checkout = parser.parse_args().checkout
    revision = subprocess.check_output(['git', '-C', str(checkout), 'rev-parse', 'HEAD'], text=True).strip()
    if revision != REVISION:
        raise ValueError(f'Expected NeMu revision {REVISION}, found {revision}')
    main = checkout / 'main.nf'
    source = main.read_text(encoding='utf-8')
    replacements = {
        '    // path "expected_mutations.tsv.gz"':
            '    tuple val(id), path("expected_mutations.tsv.gz"), optional: true, emit: opportunities',
        '    mutation_data = MUT_EXTRACTION.out.mutations':
            '    mutation_data = MUT_EXTRACTION.out.mutations\n'
            '    site_opportunities = MUT_EXTRACTION.out.opportunities\n'
            '    pre_tree_msa = msa_num_verified_ch',
        '    mutation_data = nemuCore.out.mutation_data':
            '    mutation_data = nemuCore.out.mutation_data\n'
            '    site_opportunities = nemuCore.out.site_opportunities\n'
            '    pre_tree_msa = nemuCore.out.pre_tree_msa',
        '    encoded_headers {\n        path':
            '    site_opportunities {\n        mode \'copy\'\n        path { sample -> "${sample[0]}/" }\n    }\n'
            '    pre_tree_msa {\n        mode \'copy\'\n        path { sample -> "${sample[0]}/" }\n    }\n'
            '    encoded_headers {\n        mode \'copy\'\n        path',
        '    msa_tree {\n        path': '    msa_tree {\n        mode \'copy\'\n        path',
        '    mutation_data {\n        path': '    mutation_data {\n        mode \'copy\'\n        path',
    }
    for before, after in replacements.items():
        if source.count(before) != 1:
            raise ValueError(f'Cannot locate a unique NeMu publication anchor: {before}')
        source = source.replace(before, after)
    main.write_text(source, encoding='utf-8')
