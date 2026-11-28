#!/bin/bash
# run from classify/normal_forms (Magma): all normal-form certificates -> nfcert.out
cd "$(dirname "$0")/.."
ls cert/F*.m | xargs -P 8 -I{} sh -c "magma -b {} < /dev/null > {}.log 2>&1"
grep -h "^NFCERT" cert/F*.m.log | sort -V > nfcert.out; cat nfcert.out
