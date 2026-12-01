#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from stev004, and released under the MIT license, as part of nf-core/taxmarker.
import gzip
import re
import sys
from Bio import SeqIO

taxonomy_in, sequences_in, taxonomy_out, sequences_out, warnings_out, unresolved_pattern = sys.argv[1:7]
try:
    unresolved = re.compile(unresolved_pattern) if unresolved_pattern else None
except re.error as err:
    sys.exit('--unresolved_rank_pattern is not a valid Python regular expression (a (?i) flag must come first): ' + str(err))

def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)

# Format sniffed from content (FASTA, Clustal or PHYLIP -- --sequences can be any of
# these; this runs before the pipeline's own EMBOSS_SEQRET normalisation to FASTA).
# Matches CHECKNAMECONSISTENCY's own sniffing logic, which runs right after this.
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
    # record.description is the *whole* header line (id + any trailing text);
    # record.id is just its first token -- GTDB's own single-file convention puts
    # the taxonomy string right after the id, space-separated. A trailing
    # `[key=value] [key=value] ...` block (e.g. GTDB's own ssu_all distribution
    # appends locus_tag/location/ssu_len/contig_len this way) is dropped too --
    # otherwise two records of the same taxon end up with different declared
    # taxonomy, since this metadata varies per record.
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
    # An explicit --taxonomy file always wins. Warn (not fail) -- surfaced by the
    # caller via log.warn, not just buried in this task's own stderr -- rather than
    # silently using the wrong source if the sequences also happen to carry
    # embedded text.
    if any(embedded_taxonomy(record) for record in records):
        warnings.append(
            '--taxonomy was provided; ignoring embedded taxonomy text found in '
            '--sequences record headers.'
        )
    with opener(taxonomy_in) as fh_in:
        for line in fh_in:
            name, _, lineage = line.rstrip('\n').partition('\t')
            lineages[name] = trim_lineage(lineage)
    # --taxonomy may cover more than --sequences, e.g. after --seqgrep.
    sequence_ids = {record.id for record in records}
    without_sequence = [name for name in lineages if name not in sequence_ids]
    if without_sequence:
        warnings.append(
            'Ignored ' + str(len(without_sequence)) + ' --taxonomy row(s) whose sequence is not in --sequences.'
        )
        lineages = {name: lineage for name, lineage in lineages.items() if name in sequence_ids}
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
    dropped = set(unannotated)
    records = [record for record in records if record.id not in dropped]
    if not records:
        sys.exit('No sequence has a taxonomic annotation.')

with open(taxonomy_out, 'w') as fh:
    for name, lineage in lineages.items():
        if lineage:
            print(name + '\t' + lineage, file=fh)

# Always strip headers down to a bare id -- downstream tools (IQTREE, EPA-ng) keep
# the whole header line as the leaf name, not just the first token, so leftover
# embedded-taxonomy text risks the same kind of name-mangling bug already fixed for
# '~'/'#' characters in CHECKNAMECONSISTENCY.
for record in records:
    record.description = record.id
SeqIO.write(records, sequences_out, sequences_format)

with open(warnings_out, 'w') as fh:
    for warning in warnings:
        print(warning, file=fh)
