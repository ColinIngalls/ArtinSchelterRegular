#!/bin/bash
# run_m2b.sh stNNN_cK : decompose one stage-B combo via Macaulay2 (run locally; Magma on m2box).
# Writes m2box ~/scratch/classify/stageB/stNNN_cK.log in stage-B format (old log kept as .magma_timeout.log).
set -e
J=$1; OUT=${2:-$J.log}; H=$(cd "$(dirname "$0")" && pwd); W=$H/work; mkdir -p $W
{ echo "D := 4; NR := 16; NRel := 6;"; ssh m2box "cd ~/scratch/classify/stageB && sed '/^\/\/ Stage B: fibre/,\$d' $J.m" | grep -v '^D := '; } > $W/$J.hdr
{ cat $W/$J.hdr; cat $H/m2b_gens_tail.m; } > $W/${J}_gens.m
scp -q $W/${J}_gens.m m2box:scratch/classify/m2B/
ssh m2box "cd ~/scratch/classify/m2B && magma -b ${J}_gens.m < /dev/null" > $W/$J.magmaout
grep -q '^M2VARS' $W/$J.magmaout && grep -q '^M2GEN' $W/$J.magmaout && ! grep -q 'error' $W/$J.magmaout || { echo "$J: gens step failed"; grep -m3 -A2 error $W/$J.magmaout; exit 1; }
{ grep '^M2VARS' $W/$J.magmaout; grep '^M2CYC' $W/$J.magmaout | sed 's/^M2CYC /CYC /; s/\$\.1/zz/g'; grep '^M2GEN' $W/$J.magmaout | sed 's/^M2GEN //'; } \
  | sed 's/v\[\([0-9]*\)\]/v_\1/g; s/\bz\b/zz/g' > $W/$J.gens
t0=$(date +%s)
M2 --script $H/m2b_primes.m2 $W/$J.gens $W/$J.primes > $W/$J.m2log 2>&1 || { echo "$J: M2 failed"; tail -5 $W/$J.m2log; exit 1; }
echo "$J: M2 $(tail -1 $W/$J.primes) wall $(( $(date +%s) - t0 ))s"
# primes -> Magma list
python3 - "$W/$J.primes" > $W/$J.primes.m <<'PY'
import sys, re
ps, cur = [], None
for l in open(sys.argv[1]):
    l = l.rstrip('\n')
    if l == 'PRIME': cur = []; ps.append(cur)
    elif l.startswith('PG '): cur.append(re.sub(r'v_(\d+)', r'v[\1]', l[3:]).replace('zz', 'z'))
print('M2Primes := [ ' + ', '.join('[ PR | ' + ', '.join(p) + ' ]' for p in ps) + ' ];')
PY
python3 - "$W/$J.hdr" "$H/m2b_import_tail.m" "$W/$J.primes.m" > $W/${J}_import.m <<'PY'
import sys
hdr, tail, pr = (open(f).read() for f in sys.argv[1:])
i = tail.index('r := OnlyCombo;\nt1')   # insert the primes after PR is defined
print(hdr + tail[:i] + pr + '\n' + tail[i:])
PY
scp -q $W/${J}_import.m m2box:scratch/classify/m2B/
if [ "$OUT" = "$J.log" ]; then ssh m2box "cd ~/scratch/classify && [ -f stageB/$J.log ] && [ ! -f stageB/$J.magma_timeout.log ] && mv stageB/$J.log stageB/$J.magma_timeout.log || true"; fi
ssh m2box "cd ~/scratch/classify/m2B && timeout 7200 magma ${J}_import.m < /dev/null > ../stageB/$OUT 2>&1; grep -E '^(COMBO|STRATUM .* DONE)' ../stageB/$OUT"
