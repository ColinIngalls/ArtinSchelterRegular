#!/bin/bash
# run_one.sh NAME : exact twist+diagonalisation (20 min), else random specialisation;
# then verify the written file in a fresh session.  Logs in logs/NAME.log.
n=$1; mkdir -p logs out work/$n
( timeout 1200 magma -b name:=$n twist_diag.m < /dev/null > logs/$n.log 2>&1 ) 
if ! grep -q "^TW $n DONE" logs/$n.log; then
    mv logs/$n.log logs/$n.exact_failed.log
    timeout 1200 magma -b name:=$n spec:=1 twist_diag.m < /dev/null > logs/$n.log 2>&1
fi
if grep -q "^TW $n DONE" logs/$n.log; then
    cp out/$n.m work/$n/CUR.m; cp verify.m NakayamaQuiet.m work/$n/
    ( cd work/$n && timeout 1200 magma -b name:=$n verify.m < /dev/null > verify.log 2>&1 )
    grep "^VERIFY" work/$n/verify.log >> logs/$n.log || echo "VERIFY $n ERROR" >> logs/$n.log
fi
grep "^TW $n DONE\|^VERIFY" logs/$n.log || echo "TW $n FAILED"
