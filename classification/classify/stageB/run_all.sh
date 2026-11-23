#!/bin/bash
# Stage B runner: every stratum in queue.txt, JOBS at a time, TIMEOUT seconds each;
# resumable (--resume).  Per-stratum output -> stNNN.log; joblog.tsv records exit
# status (timeouts show as signal 15 / exit -1).
cd "$(dirname "$0")"
parallel --jobs "${JOBS:-14}" --joblog joblog.tsv --resume --timeout "${TIMEOUT:-7200}" \
    'nice -n 5 magma {} < /dev/null > {.}.log 2>&1' :::: queue.txt
echo "ALL DONE $(date)" > ALL_DONE
