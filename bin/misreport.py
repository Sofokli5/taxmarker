#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from Auguste Gardette, and released under the MIT license, as part of nf-core/taxmarker.
import argparse
import json
import sys

parser = argparse.ArgumentParser()
parser.add_argument('mis_file')
parser.add_argument('manifest_file')
parser.add_argument('mislabels_tsv')
parser.add_argument('summary_txt')
parser.add_argument('--min-lwr', type=float, default=0.5,
                     help='Minimum confidence at the mismatching rank required to trust it enough to flag a mislabel.')
opts = parser.parse_args()

# .mis rows: SeqID, MislabeledLevel, OriginalLabel, ProposedLabel, Confidence, OriginalTaxonomyPath,
# ProposedTaxonomyPath, PerRankConfidence. OriginalLabelExclusion (sativa-epang 0.10.2+) is read by
# header name, NA when absent; other extra columns are ignored.
# mismatch_rank comes from the first differing path token, because MislabeledLevel is a rank name, not a position.
rows = []
exclusion_col = None
with open(opts.mis_file) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if line.startswith(';SeqID\t'):
            header = line[1:].split('\t')
            if 'OriginalLabelExclusion' in header:
                exclusion_col = header.index('OriginalLabelExclusion')
            continue
        if not line or line.startswith(';'):
            continue
        fields = line.split('\t')
        seq_name, _level, _original, _proposed, confidence, original_path, proposed_path, _per_rank = fields[:8]
        exclusion = fields[exclusion_col] if exclusion_col is not None and exclusion_col < len(fields) else 'NA'
        original_ranks = original_path.split(';')
        proposed_ranks = proposed_path.split(';')
        mismatch_rank = None
        for i, (o, p) in enumerate(zip(original_ranks, proposed_ranks)):
            if o != p:
                mismatch_rank = i + 1
                break
        if mismatch_rank is None and len(original_ranks) != len(proposed_ranks):
            # One path is a prefix of the other: the mismatch is the first rank past the shared prefix.
            mismatch_rank = min(len(original_ranks), len(proposed_ranks)) + 1
        rows.append({
            'seq_name': seq_name,
            'original_label': original_path,
            'predicted_label': proposed_path,
            'lwr': float(confidence),
            'original_label_exclusion': exclusion,
            'mismatch_rank': mismatch_rank,
        })

with open(opts.mislabels_tsv, 'w') as fh:
    print('seq_name\toriginal_label\tpredicted_label\tlwr\toriginal_label_exclusion\tmismatch_rank\tmethod', file=fh)
    for row in rows:
        if row['lwr'] >= opts.min_lwr:
            print(f"{row['seq_name']}\t{row['original_label']}\t{row['predicted_label']}\t{row['lwr']}\t{row['original_label_exclusion']}\t{row['mismatch_rank']}\tsativa", file=fh)

with open(opts.manifest_file) as fh:
    n_leaves = json.load(fh)['n_leaves']

with open(opts.summary_txt, 'w') as fh:
    # .mis lists only flagged sequences, so the total scored comes from manifest.json.
    print(f"sequences scored: {n_leaves}", file=fh)
    print(f"min_lwr threshold: {opts.min_lwr}", file=fh)
    print(f"putative mislabels: {sum(1 for r in rows if r['lwr'] >= opts.min_lwr)}", file=fh)
