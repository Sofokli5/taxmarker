# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Constants shared by the bin/ scripts, so that all of them treat names and gaps the same way."""
import re

# Tree tools such as RAxML-NG and EPA-ng can mangle other characters in leaf names,
# which would desync the alignment and taxonomy names from the tree's.
# Replacing them up front keeps all three identical.
UNSAFE_CHARS = re.compile(r'[^A-Za-z0-9_.|/-]')


def sanitize(name):
    return UNSAFE_CHARS.sub('_', name)


# Alignment gap and missing-data characters. IUPAC ambiguity codes such as N count as
# sequence: they are an uncertain base call, not an absent one.
GAP_CHARS = '-.?'
