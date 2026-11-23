#!/bin/bash
# make_stageUg.sh A B [PI] [K]   (run in ~/scratch/classify on m2box)
# stageUg/<A>__<B>.ug.m = the ub2 job stageU/<A>__<B>.ub2.m up to its OB2 block (stage-C part of A + target block of
# stratum B) + UGPI/UGK + stageUg_tail.m.  Run from stageUg/ (needs SolvePipeline.m, param_elim.m there).
A=$1; B=$(printf %03d $2); PI=$3; KK=$4
mkdir -p stageUg; cp -n stageU/SolvePipeline.m stageU/param_elim.m stageUg/ 2>/dev/null
src=stageU/${A}__${B}.ub2.m; out=stageUg/${A}__${B}.ug${PI:+_$(echo $PI | tr -d '[] ' | tr , _)}.m
n=$(grep -n '^OBSEED := ' $src | head -1 | cut -d: -f1)
head -n $((n-1)) $src > $out
[ -n "$PI" ] && echo "UGPI := $PI;" >> $out
[ -n "$KK" ] && echo "UGK := $KK;" >> $out
cat stageUg_tail.m >> $out
echo $out
