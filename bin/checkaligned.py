#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
import shutil
import sys
from Bio import SeqIO

fasta_in, aligned_out, unaligned_out = sys.argv[1:4]

lengths = {len(record.seq) for record in SeqIO.parse(fasta_in, 'fasta')}

# A single distinct length across every record means the sequences are already
# aligned (or there's only one record, which is trivially "aligned").
shutil.copy(fasta_in, aligned_out if len(lengths) <= 1 else unaligned_out)
