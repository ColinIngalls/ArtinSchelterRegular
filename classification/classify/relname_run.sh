# usage: relname_run.sh LABEL J SRCDIR   (from ~/scratch/classify)
L=$1; J=$2; D=$3
cd ~/scratch/classify && mkdir -p relname
f=$D/$J.m; [ -f $f ] || { echo "NOJOB $L $J $D" > relname/$L.out; exit; }
awk '/^if DoHilbert then/{exit} {print}' $f > relname/$L.m
cat relname/relname_tail.m >> relname/$L.m
cd $D && timeout 7200 nice -n 10 magma ../relname/$L.m < /dev/null > ../relname/$L.log 2>&1
grep -E "^(RELN|FIELD|SIMG|METHOD)" ../relname/$L.log | sed "s/^/$L /" > ../relname/$L.out
