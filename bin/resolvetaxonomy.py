#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from stev004, and released under the MIT license, as part of nf-core/taxmarker.
import gzip
import re
import sys
from Bio import SeqIO
from taxmarker_common import sanitize

taxonomy_in, sequences_in, taxonomy_out, sequences_out, warnings_out, unresolved_pattern = sys.argv[1:7]
try:
    unresolved = re.compile(unresolved_pattern) if unresolved_pattern else None
except re.error as err:
    sys.exit('--unresolved_rank_pattern is not a valid Python regular expression (a (?i) flag must come first): ' + str(err))

def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)

# --sequences may be FASTA, Clustal or PHYLIP; sniffed from content as in CHECKNAMECONSISTENCY.
with opener(sequences_in) as fh:
    first_line = next((l.strip() for l in fh if l.strip()), '')
if first_line.startswith('>'):
    sequences_format = 'fasta'
elif first_line.upper().startswith('CLUSTAL'):
    sequences_format = 'clustal'
else:
    sequences_format = 'phylip-relaxed'

with opener(sequences_in) as fh:
    records = list(SeqIO.parse(fh, sequences_format))
warnings = []

def embedded_taxonomy(record):
    # GTDB puts the taxonomy after the id.
    # A trailing `[key=value]` block (locus_tag, contig_len, ...) is dropped: it varies per record and would give same-taxon records different taxonomies.
    text = record.description[len(record.id):].strip()
    return text.split(' [', 1)[0]

RANK_PREFIX = re.compile('^[A-Za-z]{1,3}__')

def rank_name(rank):
    return RANK_PREFIX.sub('', rank.strip(), count=1)

# SATIVA reads a trailing placeholder or empty rank as a real taxon name, so every
# lineage must end at its last named rank. A rank matching the pattern is never the
# only one left: an annotated sequence keeps its first rank.
def trim_lineage(lineage):
    ranks = lineage.split(';')
    while ranks:
        name = rank_name(ranks[-1])
        if not name or (len(ranks) > 1 and unresolved is not None and unresolved.search(name)):
            ranks.pop()
        else:
            break
    return ';'.join(ranks)

lineages = {}
if taxonomy_in:
    # An explicit --taxonomy wins; warn if the headers also carry taxonomy text.
    if any(embedded_taxonomy(record) for record in records):
        warnings.append(
            '--taxonomy was provided; ignoring embedded taxonomy text found in '
            '--sequences record headers.'
        )
    with opener(taxonomy_in) as fh_in:
        for line in fh_in:
            if not line.strip():
                continue
            name, _, lineage = line.rstrip('\n').partition('\t')
            lineages[name] = trim_lineage(lineage)
    # --taxonomy may cover more than --sequences, e.g. after --seqgrep.
    # Names that differ only in replaced characters are the same sequence to CHECKNAMECONSISTENCY.
    sequence_ids = {sanitize(record.id) for record in records}
    without_sequence = [name for name in lineages if sanitize(name) not in sequence_ids]
    if without_sequence:
        warnings.append(
            'Ignored ' + str(len(without_sequence)) + ' --taxonomy row(s) whose sequence is not in --sequences.'
        )
        lineages = {name: lineage for name, lineage in lineages.items() if sanitize(name) in sequence_ids}
else:
    missing = [record.id for record in records if not embedded_taxonomy(record)]
    if missing:
        sys.exit(
            'No --taxonomy file was provided, and these --sequences records have no '
            'embedded taxonomy in their header either: ' + ', '.join(missing)
        )
    for record in records:
        lineages[record.id] = trim_lineage(embedded_taxonomy(record))

# A sequence with no annotation cannot be mislabelled, and SATIVA fails on an empty lineage.
unannotated = sorted(name for name, lineage in lineages.items() if not lineage)
if unannotated:
    warnings.append(
        'Dropped ' + str(len(unannotated)) + ' sequence(s) without any taxonomic annotation: '
        + ', '.join(unannotated)
    )
    dropped = {sanitize(name) for name in unannotated}
    records = [record for record in records if sanitize(record.id) not in dropped]
    if not records:
        sys.exit('No sequence has a taxonomic annotation.')

with open(taxonomy_out, 'w') as fh:
    for name, lineage in lineages.items():
        if lineage:
            print(name + '\t' + lineage, file=fh)

# Tree tools such as RAxML-NG and EPA-ng can take the whole header line as the leaf name, so strip headers to the bare id.
for record in records:
    record.description = record.id
SeqIO.write(records, sequences_out, sequences_format)

with open(warnings_out, 'w') as fh:
    for warning in warnings:
        print(warning, file=fh)
