#!/bin/bash
# eta0_batch.sh <listfile> [P]: run_m2b_eta0.sh on each combo of the list, P at a time (default 2).
# Env S0 is passed through (base point of the branch, default 1). Output in work/<job>[_s<S0>].eta0.run
cd "$(dirname "$0")"
P=${2:-2}
xargs -P $P -I{} sh -c 'X={}; [ "${S0:-1}" != 1 ] && X={}_s$S0; ./run_m2b_eta0.sh {} > work/$X.eta0.run 2>&1' < $1
