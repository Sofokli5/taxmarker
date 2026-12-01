# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Constants shared by the bin/ scripts, so that all of them treat names and gaps the same way."""
import re

# IQTREE's own tree-writer silently replaces almost every non-alphanumeric
# character with '_' when writing leaf names (empirically confirmed: parens,
# '~', '#', and everything else tried except '|' and '/' get mangled this
# way). Left alone here, that would desync alignment/taxonomy names from the
# tree's leaf names downstream, so match IQTREE's own behaviour up front
# rather than chasing individual problem characters as they turn up.
UNSAFE_CHARS = re.compile(r'[^A-Za-z0-9_.|/-]')


def sanitize(name):
    return UNSAFE_CHARS.sub('_', name)


# Alignment gap and missing-data characters. IUPAC ambiguity codes such as N count as
# sequence: they are an uncertain base call, not an absent one.
GAP_CHARS = '-.?'
