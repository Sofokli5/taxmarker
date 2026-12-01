#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from Auguste Gardette, and released under the MIT license, as part of nf-core/taxmarker.
import sys
import argparse
from collections import Counter, defaultdict
from Bio import SeqIO


def load_taxonomy(path):
    tax = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            name, _, lineage = line.partition('\t')
            tax[name] = [r.strip() for r in lineage.split(';')]
    return tax


def load_raxtax(path):
    # Group every candidate hit by the query's bare sequence name (raxtax reports the
    # full FASTA header, e.g. "SeqA;tax=...;", as the query identifier for a self-vs-self
    # run since query and database are the same file).
    hits = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            query, lineage, confidences, _local_signal, _global_signal = line.split('\t')
            bare_name = query.split(';', 1)[0]
            predicted = lineage.split(',')
            conf_values = [float(c) for c in confidences.split(',')]
            hits[bare_name].append((predicted, conf_values))
    return hits


parser = argparse.ArgumentParser()
parser.add_argument('raxtax_out')
parser.add_argument('taxonomy')
parser.add_argument('alignment')
parser.add_argument('out_taxonomy')
parser.add_argument('out_alignment')
parser.add_argument('out_mislabels')
parser.add_argument('--filter-rank', type=int, default=1,
                     help='Leaf-counted rank (1 = most specific) at which the best raxtax '
                          'hit must agree with the declared taxonomy; disagreement there '
                          'flags the sequence as a likely mislabel.')
parser.add_argument('--min-confidence', type=float, default=0.0,
                    help='Minimum raxtax confidence at --filter-rank for a disagreement to be flagged.')
opts = parser.parse_args()

tax = load_taxonomy(opts.taxonomy)
hits = load_raxtax(opts.raxtax_out)

# --skip-exact-matches hides a query from its own classification, so a taxon with no
# other member can never be predicted and would always look mislabelled.
members = Counter(tuple(lineage[:i + 1]) for lineage in tax.values() for i in range(len(lineage)))

flagged = {}
for name, candidates in hits.items():
    declared = tax.get(name)
    if declared is None:
        continue

    root_index = len(declared) - opts.filter_rank  # 0-indexed, root-counted position to check
    if root_index < 0:
        continue  # requested rank goes deeper than this lineage; nothing to check
    if members[tuple(declared[:root_index + 1])] < 2:
        continue

    # Best hit = most confident at the checked rank; ties go to the most confident species.
    candidates = [c for c in candidates if len(c[1]) > root_index]
    if not candidates:
        continue
    best_predicted, best_conf = max(candidates, key=lambda c: (c[1][root_index], c[1][-1]))
    confidence = best_conf[root_index]

    if declared[root_index] != best_predicted[root_index] and confidence >= opts.min_confidence:
        flagged[name] = {
            'original': declared,
            'predicted': best_predicted,
            'confidence': confidence,
            'mismatch_rank': root_index + 1,
        }

kept_names = set(tax) - set(flagged)

with open(opts.out_taxonomy, 'w') as fh:
    for name in sorted(kept_names):
        print(f"{name}\t{';'.join(tax[name])}", file=fh)

with open(opts.out_alignment, 'w') as fh:
    for record in SeqIO.parse(opts.alignment, 'fasta'):
        if record.id in kept_names:
            print(f">{record.id}", file=fh)
            print(str(record.seq), file=fh)

with open(opts.out_mislabels, 'w') as fh:
    # original_label_exclusion is sativa-epang's; raxtax has no equivalent, so NA keeps
    # the schema identical for the merged final report.
    print('seq_name\toriginal_label\tpredicted_label\tlwr\toriginal_label_exclusion\tmismatch_rank\tmethod', file=fh)
    for name in sorted(flagged):
        info = flagged[name]
        print(f"{name}\t{';'.join(info['original'])}\t{';'.join(info['predicted'])}\t"
              f"{info['confidence']:.6f}\tNA\t{info['mismatch_rank']}\traxtax", file=fh)
