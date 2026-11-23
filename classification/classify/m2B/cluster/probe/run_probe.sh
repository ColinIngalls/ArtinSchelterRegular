#!/bin/bash
# run_probe.sh LIST P TIMEOUT: mod-p timing/structure probe (direct minors, no kernel charts) per combo.
# m = 0 (no s): "-"; m = 1: s = 3. p = smallest prime > 30000 with p = 1 mod N.
cd ~/as-regular-project/classify/m2B/cluster
L=$1; P=${2:-4}; T=${3:-3600}
probe_one() {
  J=$1; T=$2
  read _ m nc N < <(head -1 mats/$J.mat)
  p=$(python3 -c "
N=$N; p=30001
isp=lambda n: n>1 and all(n%d for d in range(2,int(n**.5)+1))
while not (isp(p) and (p-1)%N==0): p+=1
print(p)")
  S=$([ "$m" = 0 ] && echo - || echo 3)
  echo "$(date +%m-%d_%H:%M) start $J p=$p S=$S" >> probe/probe.log
  ( ulimit -v 40000000; /usr/bin/time -v timeout $T M2 --script m2b_primes_kernel.m2 mats/$J.mat probe/$J.p$p.primes $S none decomp $p ) > probe/$J.out 2> probe/$J.err
  echo "$(date +%m-%d_%H:%M) end $J rc=$? $(grep -c '^PRIME' probe/$J.p$p.primes 2>/dev/null) primes, $(grep -E 'Elapsed|Maximum resident' probe/$J.err | tr -s ' ' | tr '\n' ' ')" >> probe/probe.log
}
export -f probe_one
xargs -a $L -P $P -I{} bash -c "probe_one {} $T"
echo "$(date +%m-%d_%H:%M) ALL DONE" >> probe/probe.log
