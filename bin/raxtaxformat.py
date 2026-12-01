#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
import sys
from Bio import SeqIO
from taxmarker_common import GAP_CHARS

alignment, taxonomy, out_fasta = sys.argv[1:4]

# Alignment gap/missing characters to strip so k-mer classification isn't
# disrupted by columns that carry no sequence information. Real IUPAC
# ambiguity codes (e.g. N) are kept: they represent an uncertain base call,
# not an alignment gap. U/u (RNA uracil) is normalised to T/t: raxtax's
# parser only understands DNA and panics on 'U' (observed on this pipeline's
# own RNA test data), but U and T represent the same base for classification.
SEQ_TRANSLATION = str.maketrans({c: None for c in GAP_CHARS} | {'U': 'T', 'u': 't'})

tax = {}
with open(taxonomy) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line:
            continue
        name, _, lineage = line.partition('\t')
        tax[name] = lineage

with open(out_fasta, 'w') as out_fh:
    for record in SeqIO.parse(alignment, 'fasta'):
        lineage = tax.get(record.id, '')
        raxtax_tax = ','.join(part.strip() for part in lineage.split(';'))
        seq = str(record.seq).translate(SEQ_TRANSLATION)
        print(f'>{record.id};tax={raxtax_tax};', file=out_fh)
        print(seq, file=out_fh)
