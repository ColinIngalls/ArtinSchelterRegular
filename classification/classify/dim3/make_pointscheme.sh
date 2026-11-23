#!/bin/bash
# Build dim-3 point-scheme jobs: stage-C job (no Hilbert check, no random
# specialisation, trailing quit dropped) + pointscheme_tail.m.
# Run in ~/scratch/classify_dim3 on m2box; writes pointscheme/stNNN_*_ps.m.
set -e
mkdir -p pointscheme
cp stageC/SolvePipeline.m pointscheme/
for f in stageC/st*_*.m; do
    b=$(basename "$f" .m)
    sed -e 's/^DoHilbert := true;/DoHilbert := false;/' \
        -e 's/^MaxGenericParams := .*/MaxGenericParams := 10^6;/' "$f" \
        | sed '$d' > "pointscheme/${b}_ps.m"
    tail -1 "$f" | grep -qx 'quit;' || { echo "$f: last line is not quit;" >&2; exit 1; }
    cat pointscheme_tail.m >> "pointscheme/${b}_ps.m"
done
ls pointscheme/*_ps.m | wc -l
