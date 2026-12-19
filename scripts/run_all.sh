#!/bin/sh
# Runs the exact checks of Section 5 of the paper (Python 3 with sympy; a few minutes).
cd "$(dirname "$0")"
python check_identities.py || exit 1
for m in n3 n4odd n5a; do python check_petkov_identities.py $m || exit 1; done
