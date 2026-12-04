#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
import csv
import gzip
import re
import sys
from Bio import SeqIO
from taxmarker_common import sanitize, GAP_CHARS

sequences_in, taxonomy_in, selection_in, verified_in, mislabels_in, prefix, warnings_out = sys.argv[1:8]
species_rank = int(sys.argv[8]) if sys.argv[8] else None
counts = [None if n == 'all' else int(n) for n in sys.argv[9:]]


def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)

def sniff_format(path):
    with opener(path) as fh:
        first_line = next((l.strip() for l in fh if l.strip()), '')
    if first_line.startswith('>'):
        return 'fasta'
    if first_line.upper().startswith('CLUSTAL'):
        return 'clustal'
    return 'phylip-relaxed'

def read_names(path):
    with open(path) as fh:
        return {line.split('\t', 1)[0] for line in fh if line.strip()}

records = {}
with opener(sequences_in) as fh:
    for record in SeqIO.parse(fh, sniff_format(sequences_in)):
        seq = str(record.seq)
        for ch in GAP_CHARS:
            seq = seq.replace(ch, '')
        records[sanitize(record.id)] = (record.description, seq)

verified = read_names(verified_in)
flagged = set()
if mislabels_in:
    with open(mislabels_in) as fh:
        flagged = {row['seq_name'] for row in csv.DictReader(fh, delimiter='\t')}

# (name, taxon, length, weight, representative)
rows = []
if selection_in:
    with open(selection_in) as fh:
        selection = list(csv.DictReader(fh, delimiter='\t'))
    rep_of = {(r['cluster_id'], r['taxon']): r['seq_name'] for r in selection if r['is_representative'] == 'True'}
    for r in selection:
        rows.append((r['seq_name'], r['taxon'], int(r['length']), float(r['weight']), rep_of[(r['cluster_id'], r['taxon'])]))
else:
    with open(taxonomy_in) as fh:
        for line in fh:
            if line.strip():
                name, taxon = line.rstrip('\n').split('\t', 1)
                rows.append((name, taxon, len(records[name][1]), 1.0, name))

# Rounded weights can lift a member above the representative CLUSTERSELECT chose on the
# unrounded values, so a member never scores above its representative.
score = {name: round(weight * length, 3) for name, _, length, weight, _ in rows}
by_taxon = {}
for name, taxon, length, weight, rep in rows:
    if rep in verified and rep not in flagged:
        by_taxon.setdefault(taxon, []).append((-min(score[name], score[rep]), name != rep, name))
for candidates in by_taxon.values():
    candidates.sort()

def labels(taxon):
    return [re.sub(r'^[a-z]__', '', rank) for rank in taxon.split(';')]

# No rank prefixes: the species is the rank at --species_rank, default the deepest lineage's depth (a lineage may stop at the genus).
species_depth = species_rank or max((len(taxon.split(';')) for taxon in by_taxon), default=0)

def has_rank_prefixes(taxon):
    return any(re.match(r'^[a-z]__', r) for r in taxon.split(';'))

with open(warnings_out, 'w') as fh:
    if not species_rank and by_taxon and not any(map(has_rank_prefixes, by_taxon)):
        print(f"No lineage has rank prefixes, so addSpecies() takes rank {species_depth}, the last rank of the deepest lineage, as the species. "
              "Set --export_species_rank if the deepest lineage stops above the species.", file=fh)

def species_name(taxon):
    ranks = taxon.split(';')
    if has_rank_prefixes(taxon):
        by_rank = {r[0]: r[3:] for r in ranks if re.match(r'^[a-z]__', r)}
        genus, species = by_rank.get('g', ''), by_rank.get('s', '')
    elif len(ranks) >= max(2, species_depth):
        genus, species = ranks[species_depth - 2], ranks[species_depth - 1]
    else:
        return None
    if not genus.strip() or not species.strip():
        return None
    return species if species.startswith(genus + ' ') else f"{genus} {species}"

for n in counts:
    label = 'all' if n is None else f"n{n}"
    with gzip.open(f"{prefix}.{label}.general.fna.gz", 'wt') as general, \
         gzip.open(f"{prefix}.{label}.addSpecies.fna.gz", 'wt') as add_species, \
         gzip.open(f"{prefix}.{label}.assignTaxonomy.fna.gz", 'wt') as assign_taxonomy, \
         open(f"{prefix}.{label}.names.txt", 'w') as names:
        for taxon in sorted(by_taxon):
            for *_, name in by_taxon[taxon][:n]:
                description, seq = records[name]
                seq_id = description.split()[0]
                print(f">{description}\n{seq}", file=general)
                if species_name(taxon):
                    print(f">{seq_id} {species_name(taxon)}\n{seq}", file=add_species)
                # Trailing ';': DADA2 appends the padding for a shorter lineage straight onto the header.
                print(f">{';'.join(labels(taxon))};\n{seq}", file=assign_taxonomy)
                print(name, file=names)
