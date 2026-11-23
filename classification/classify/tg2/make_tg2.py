"""make_tg2.py NAME...: two-generator filter (tg_filter.m TwoGenDeficit) on the stage-B PRIME of a component, for
components whose stage C never reached a generic point (timeouts).  Writes stageTG2/NAME.m = stratum data header of
stageB/stNNN.m + K, F, eta, R, M as in stageB_template.m + Q = ideal of the stageC job's Gens; prints
TG2VERDICT sid combo comp TWO_GEN_OK|DEAD_TWO_GENERATOR pair deficit.  Run on m2box in ~/scratch/classify."""
import sys, re, os
LOAD = 'load "/home/cingalls/scratch/classify/tg_filter.m";'
os.makedirs('stageTG2', exist_ok=True)
for name in sys.argv[1:]:
    sid, combo, ci = re.match(r'st(\d+)_(\d+)_(\d+)$', name).groups()
    src = open(f'stageB/st{sid}.m').read()
    hdr = src[:src.index('// Stage B: fibre')].replace(LOAD, '')
    Pm = re.search(r'\bP := (\[.*?\]);', hdr).group(1)
    mm = 0 if Pm == '[]' else Pm.count('[') - 1
    snames = ','.join(f's{j}' for j in range(1, mm + 1))
    gens = re.search(r'^Gens := \[ R \|(.*)\];$', open(f'stageC/{name}.m').read(), re.M).group(1)
    tail = f'''{LOAD}
SetColumns(0);
K<z> := CyclotomicField(N);
m := #P;
if m gt 0 then
    F<{snames}> := RationalFunctionField(K, m);
    eta := [ F!(z^E[i]) * &*[ F | F.j^P[j][i] : j in [1..m] ] : i in [1..D] ];
else
    F := K;
    eta := [ z^E[i] : i in [1..D] ];
end if;
R<[c]> := PolynomialRing(F, NC);
M := ZeroMatrix(R, NR, D^2);
for t in Entries do M[t[1], t[2]] +:= c[t[3]] * &*[ eta[i]^t[4][i] : i in [1..D] ]; end for;
Q := ideal< R | {gens} >;
r := {[int(x) for x in combo]};
t0 := Realtime();
tgd, tgp := TwoGenDeficit(M, Blocks, r, Q);
printf "TG2VERDICT {int(sid)} {combo} {ci} %o pair=%o deficit=%o (%.1os)\\n", tgd ge 2 select "DEAD_TWO_GENERATOR" else "TWO_GEN_OK", tgp, tgd, Realtime(t0);
quit;
'''
    if mm == 0:   # F<> is a syntax error even in a dead branch
        tail = re.sub(r'if m gt 0 then.*?else\n(.*?)end if;\n', r'\1', tail, flags=re.S)
    open(f'stageTG2/{name}.m', 'w').write('D := 4; NR := 16; NRel := 6;\n' + hdr + tail)
