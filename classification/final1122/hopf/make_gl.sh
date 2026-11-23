#!/bin/bash
# make_gl.sh J SEED DMAX [SRC]  (m2box, ~/scratch/classify): GL_4(e_poly,f) test at an exact random point
# (spec_block SPSEED = SEED) of family J -> final1122/hopf/jobs/J.sSEED.gl.m
J=$1; SEED=$2; DM=$3; S=${4:-stageK/$J.m}; cd ~/scratch/classify; mkdir -p final1122/hopf/jobs
[ -f $S ] || S=stageRC/${J}_KS.m
n=$(grep -n "^// ---- stage K tail" $S | cut -d: -f1)
O=final1122/hopf/jobs/$J.s$SEED
{ head -$((n-1)) $S | sed '2s/^DoHilbert := true;.*/DoHilbert := false;/'; echo "SPSEED := $SEED;"; cat final1122/item3/spec_block.m;
  echo "GLP := 10000; GLDMAX := $DM; GLLOG := \"../$O.gl.progress\";"; cat final1122/hopf/stageGL_tail.m; } > $O.gl.m
