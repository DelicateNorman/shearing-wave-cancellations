#!/bin/sh
set -eu
cd "$(dirname "$0")"
for name in identities signs reverse
do
    python3 -B "$name.py"
done
