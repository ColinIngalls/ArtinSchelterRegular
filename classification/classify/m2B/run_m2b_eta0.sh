#!/bin/bash
# run_m2b_eta0.sh stNNN_cK [outlog] : rank-3 stage-B combo via twist homogeneity (paper Cor. 5.4):
# Macaulay2 minimalPrimes at the torsion point eta0 (s = 1, no s variable), then Magma on m2box
# adds the two-generator minors, filters at eta0 and twists the kept primes to the generic fibre.
# Default output: m2box stageB/stNNN_cK.eta0.log (does not touch the stage-B log; copy it over
# stageB/stNNN_cK.log once validated).
set -e
J=$1; S0=${S0:-1}; X=$J; [ "$S0" != 1 ] && X=${J}_s$S0; OUT=${2:-$X.eta0.log}; H=$(cd "$(dirname "$0")" && pwd); W=$H/work; mkdir -p $W
if [ ! -s $W/$J.gens ]; then
  { echo "D := 4; NR := 16; NRel := 6;"; ssh m2box "cd ~/scratch/classify/stageB && sed '/^\/\/ Stage B: fibre/,\$d' $J.m" | grep -v '^D := '; } > $W/$J.hdr
  { cat $W/$J.hdr; cat $H/m2b_gens_tail.m; } > $W/${J}_gens.m
  scp -q $W/${J}_gens.m m2box:scratch/classify/m2B/
  ssh m2box "cd ~/scratch/classify/m2B && magma -b ${J}_gens.m < /dev/null" > $W/$J.magmaout
  grep -q '^M2VARS' $W/$J.magmaout && grep -q '^M2GEN' $W/$J.magmaout && ! grep -q 'error' $W/$J.magmaout || { echo "$J: gens step failed"; exit 1; }
  { grep '^M2VARS' $W/$J.magmaout; grep '^M2CYC' $W/$J.magmaout | sed 's/^M2CYC /CYC /; s/\$\.1/zz/g'; grep '^M2GEN' $W/$J.magmaout | sed 's/^M2GEN //'; } \
    | sed 's/v\[\([0-9]*\)\]/v_\1/g; s/\bz\b/zz/g' > $W/$J.gens
fi
t0=$(date +%s)
[ -n "$SKIPM2" ] && [ -s $W/$X.eta0.primes ] || M2 --script $H/m2b_primes_eta0.m2 $W/$J.gens $W/$X.eta0.primes $S0 > $W/$X.eta0.m2log 2>&1 || { echo "$J: M2 failed"; tail -5 $W/$X.eta0.m2log; exit 1; }
echo "$J: M2(eta0) $(tail -1 $W/$X.eta0.primes) (s0=$S0) wall $(( $(date +%s) - t0 ))s"
python3 - "$W/$X.eta0.primes" > $W/$X.eta0.primes.m <<'PY'
import sys, re
ps, cur = [], None
for l in open(sys.argv[1]):
    l = l.rstrip('\n')
    if l == 'PRIME': cur = []; ps.append(cur)
    elif l.startswith('PG '): cur.append(re.sub(r'v_(\d+)', r'v[\1]', l[3:]).replace('zz', 'z'))
print('M2Primes := [ ' + ', '.join('[ PR | ' + ', '.join(p) + ' ]' for p in ps) + ' ];')
PY
python3 - "$W/$J.hdr" "$H/m2b_import_tail.m" "$W/$X.eta0.primes.m" "$H/m2b_import_eta0_tail.m" "$S0" > $W/${X}_import_eta0.m <<'PY'
import sys
hdr, tail, pr, tail0 = (open(f).read() for f in sys.argv[1:5])
setup = tail[:tail.index('// ---- m2B step 3')]
# PR must exist before the primes are parsed
print(hdr + 'S0 := %s;\n' % sys.argv[5] + setup + 'PR<[v]> := PolynomialRing(K, m + NC);\n' + pr + '\n' + tail0)
PY
scp -q $W/${X}_import_eta0.m m2box:scratch/classify/m2B/
ssh m2box "cd ~/scratch/classify/m2B && timeout 7200 magma ${X}_import_eta0.m < /dev/null > ../stageB/$OUT 2>&1; grep -E '^(ETA0|COMBO|STRATUM .* DONE)|rror' ../stageB/$OUT"
