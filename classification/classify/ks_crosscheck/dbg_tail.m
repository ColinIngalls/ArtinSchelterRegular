SetSeed(7);
function SpecFt(x, v1, v2, FF)
    y := #v1 eq 0 select x else Evaluate(Numerator(x), v1) / Evaluate(Denominator(x), v1);
    if #v2 gt 0 and Parent(y) cmpeq FF then
        y := Evaluate(Numerator(y), v2) / Evaluate(Denominator(y), v2);
    end if;
    return y;
end function;
v1 := [ Random([2..30]) * (-1)^Random([0,1]) : i in [1..#params] ];
v2 := [ Random([2..30]) * (-1)^Random([0,1]) : j in [1..m] ];
print v1, v2;
MgK := Matrix(NR, D^2, [ SpecFt(Mg[i,j], v1, v2, F) : i in [1..NR], j in [1..D^2] ]);
print BaseRing(MgK);
print EchelonForm(MgK);
print [ SpecFt(Eg[i,j], v1, v2, F) : j in [12,15], i in [6] ];
print etaF, [SpecFt(e, v1, v2, F) : e in etaF];
for i in [1..NR] do if Mg[i,12] ne 0 or Mg[i,15] ne 0 then print i, Mg[i,12], Mg[i,15], "->", SpecFt(Mg[i,12], v1, v2, F), SpecFt(Mg[i,15], v1, v2, F); end if; end for;
print pt;
EgS := Matrix(NRel, D^2, [ SpecFt(Eg[i,j], v1, v2, F) : i in [1..NRel], j in [1..D^2] ]);
print Rank(VerticalJoin(MgK, EgS));
quit;
