#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from stev004, and released under the MIT license, as part of nf-core/taxmarker.
import gzip
import re
import sys
from Bio import SeqIO
from Bio.Seq import Seq

taxonomy_in, sequences_in, weights_in, min_weight, out_taxonomy, out_sequences, out_ungapped, out_excluded = sys.argv[1:9]
min_weight = float(min_weight)

def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)

# The caller doesn't guarantee unaligned input at this point (ENSURE_ALIGNED, which
# detects aligned-vs-not, runs later) -- VSEARCH_CLUSTER needs plain sequences, same
# gap/missing character set RAXTAXFORMAT strips for raxtax. Emitted as a SEPARATE
# ungapped copy alongside the untouched original: degapping every kept record in place
# would make already-aligned input look unaligned to ENSURE_ALIGNED's own length-based
# detection once representatives are picked back out downstream.
GAP_CHARS = str.maketrans({c: None for c in '-.?'})

# Must match CHECKNAMECONSISTENCY, which renamed the sequences the weight table names.
UNSAFE_CHARS = re.compile(r'[^A-Za-z0-9_.|/-]')

# Absent --sequence_weights: every sequence defaults to weight 1 (the multiplicative
# identity), not an imposed scale -- see nf-core/taxmarker#15.
weights = {}
if weights_in:
    with opener(weights_in) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            seq_id, weight = line.split('\t')
            weights[UNSAFE_CHARS.sub('_', seq_id)] = float(weight)

tax_rows = []
with open(taxonomy_in) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line:
            continue
        name, _, rest = line.partition('\t')
        tax_rows.append((name, rest))

records = list(SeqIO.parse(sequences_in, 'fasta'))

kept, excluded = [], []
for record in records:
    weight = weights.get(record.id, 1.0)
    if weight >= min_weight:
        kept.append(record)
    else:
        excluded.append((record.id, weight))

if not kept:
    sys.exit(f"No sequence has a weight of at least --min_weight {min_weight}. Sequences without a weight from --sequence_weights or --upstream have weight 1.")

kept_names = {record.id for record in kept}

with open(out_taxonomy, 'w') as fh:
    for name, rest in tax_rows:
        if name in kept_names:
            print(f"{name}\t{rest}", file=fh)

SeqIO.write(kept, out_sequences, 'fasta')

def ungapped(record):
    # Bio.Seq.Seq.translate() means codon->protein translation, not str.translate() --
    # go through str explicitly to just strip gap characters. Copy the record rather
    # than mutating it, since `kept` (with gaps intact) was already written above.
    ungapped_record = record[:]
    ungapped_record.seq = Seq(str(record.seq).translate(GAP_CHARS))
    return ungapped_record

SeqIO.write((ungapped(record) for record in kept), out_ungapped, 'fasta')

with open(out_excluded, 'w') as fh:
    print('seq_name\tweight\tmin_weight_threshold', file=fh)
    for name, weight in sorted(excluded):
        print(f"{name}\t{weight:.6f}\t{min_weight}", file=fh)
