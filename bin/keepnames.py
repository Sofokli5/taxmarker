#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
import sys

taxonomy_in, alignment_in, names_in, taxonomy_out, alignment_out = sys.argv[1:6]

with open(names_in) as fh:
    wanted = {line.strip() for line in fh if line.strip()}

with open(taxonomy_in) as fh, open(taxonomy_out, 'w') as out:
    for line in fh:
        if line.strip() and line.split('\t', 1)[0] in wanted:
            out.write(line)

keep = False
seen = set()
with open(alignment_in) as fh, open(alignment_out, 'w') as out:
    for line in fh:
        if line.startswith('>'):
            name = line[1:].split()[0]
            keep = name in wanted
            if keep:
                seen.add(name)
        if keep:
            out.write(line)

if seen != wanted:
    sys.exit('Not in the alignment: ' + ', '.join(sorted(wanted - seen)))
