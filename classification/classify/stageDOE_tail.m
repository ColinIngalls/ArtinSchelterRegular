// ---- stage DOE tail (after stageK_tail + stageR_tail without quit): double Ore extension test (doe_lib.m) at a
// random specialisation (DOESEED), as in stageNE_tail.m.
if not assigned DOESEED then DOESEED := 1; end if;
SetSeed(DOESEED);
w2 := func< a, b | (a-1)*D + b >;
function DSpecVals(L)
    vs := [* *];
    while Type(L) eq FldFunRat do Append(~vs, [ BaseRing(L)!Random([1..50]) : j in [1..Rank(L)] ]); L := BaseRing(L); end while;
    return vs, L;
end function;
dvals, KD := DSpecVals(Ft);
function DSpec(x)
    lev := 1;
    while Type(Parent(x)) eq FldFunRat do
        d := Evaluate(Denominator(x), dvals[lev]); error if d eq 0, "DOE: denominator";
        x := Evaluate(Numerator(x), dvals[lev]) / d; lev +:= 1;
    end while;
    return KD!x;
end function;
load "../doe_lib.m";
RbD := EchelonForm(Mg); RbD := Submatrix(RbD, 1, 1, NRel, D^2);
RpD := Matrix(KD, NRel, D^2, [ [ DSpec(RbD[i, j]) : j in [1..D^2] ] : i in [1..NRel] ]);
okD2, shD, whyD2 := DOETest(RpD, LamMax);
printf "DOETEST %o %o\n", label, Join(whyD2, " | ");
printf "DOEVERDICT %o %o shape=%o (total %.1os)\n", label, okD2 select "CERTIFIED_REGULAR_BY_DOUBLE_EXT" else "DOE_FAIL", shD, Realtime(t0);
quit;
