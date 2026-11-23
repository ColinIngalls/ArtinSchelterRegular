#!/bin/bash
# common_nodes.sh J SRC DST p:k,... : symlink into DST only the node files finished on ALL listed trees (a partial
# assembly must use the same node pieces on every (p, root), else the interpolation sees different component sets).
cd ~/as-regular-project/classify/m2B/cluster
J=$1; SRC=$2; DST=$3; TREES=$4
mkdir -p $DST; rm -f $DST/*
python3 - $SRC $DST $TREES <<'PY'
import sys,os,glob,re
src,dst,trees=sys.argv[1],sys.argv[2],sys.argv[3].split(',')
sets={}
for t in trees:
    p,k=t.split(':')
    s=set()
    for f in glob.glob(f'{src}/p{p}_r{k}_Z*.primes'):
        if open(f).read().rstrip().split('\n')[-1].startswith('DONE'):
            s.add(os.path.basename(f)[len(f'p{p}_r{k}_'):])
    sets[t]=s
common=set.intersection(*sets.values())
print({t:len(s) for t,s in sets.items()}, 'common', len(common))
for t in trees:
    p,k=t.split(':')
    for z in common:
        os.symlink(os.path.abspath(f'{src}/p{p}_r{k}_{z}'), f'{dst}/p{p}_r{k}_{z}')
PY
