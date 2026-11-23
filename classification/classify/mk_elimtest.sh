#!/bin/bash
# mk_elimtest.sh names... (m2box ~/scratch/classify): stage-C job with the new template -> elimtest/<name>.m
cd ~/scratch/classify; mkdir -p elimtest
cp stageC/SolvePipeline.m param_elim.m elimtest/
for n in "$@"; do
  awk '/^\/\/ Stage C: one fibre component\./{exit} {print}' stageC/$n.m > elimtest/$n.m
  cat elimtest/stageC_template.new.m >> elimtest/$n.m
done
