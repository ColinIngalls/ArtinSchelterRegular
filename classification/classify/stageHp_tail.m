// ---- Hilbert series at a random specialisation (appended to the stage-C part of a stage-K / stageRC _KS job, like
// stageKSp_tail.m; make_stageHp.sh J SEED).  The generic relations Eg (over Ft) are specialised at random integers
// (every level of Ft), and dim A_d is computed by a noncommutative GB over the base field for d = 3..HPMAX.
// Evidence only: generic dim A_d <= dim at the point (semicontinuity), equality for a random point with high
// probability.  Output: HPHILB lines and HPVERDICT label CORRECT_TO_DEGREE d | WRONG_AT_DEGREE d.
if not assigned HPSEED then HPSEED := 1; end if;
if not assigned HPMAX then HPMAX := 8; end if;
if not assigned HPRANGE then HPRANGE := 50; end if;
tS := Realtime();
SetSeed(HPSEED);
function SpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do
        Append(~vs, [ BaseRing(L)!Random([1..HPRANGE]) : j in [1..Rank(L)] ]);
        L := BaseRing(L);
    end while;
    return vs, L;
end function;
vals, KK := SpecVals(Ft);
function Spec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), vals[lev]);
        error if d eq 0, "HP: specialisation hits a denominator (change HPSEED)";
        x := Evaluate(Numerator(x), vals[lev]) / d;
        lev +:= 1;
    end while;
    return KK!x;
end function;
Es :=Matrix(KK, [ [ Spec(Eg[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
hpverdict := "CORRECT_TO_DEGREE";
if Rank(Es) lt NRel then
    printf "HPVERDICT %o RANK_DROP rank %o (%.1os)\n", label, Rank(Es), Realtime(tS); quit;
end if;
FK := FreeAlgebra(KK, D);
ys := [ FK.i : i in [1..D] ];
relsK := [ &+[ FK | Es[i,j] * ys[(j-1) div D + 1] * ys[(j-1) mod D + 1] : j in [1..D^2] | Es[i,j] ne 0 ] : i in [1..NRel] ];
lastd := 2;
for d in [3..HPMAX] do
    GB := GroebnerBasis(relsK, d);
    act := GPD([ ElementToSequence(LeadingMonomial(g)) : g in GB ], d);
    ex := Binomial(d+D-1, D-1);
    printf "HPHILB %o degree %o dim %o expected %o seed=%o (%.1os)\n", label, d, act, ex, HPSEED, Realtime(tS);
    if act ne ex then hpverdict := "WRONG_AT_DEGREE"; lastd := d; break; end if;
    lastd := d;
end for;
printf "HPVERDICT %o %o %o seed=%o (%.1os)\n", label, hpverdict, lastd, HPSEED, Realtime(tS);
quit;
