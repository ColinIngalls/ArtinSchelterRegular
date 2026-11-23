// export the relations at a random rational point (RATIONAL/TORIC methods) as GAP code
SetSeed(7);
function SpecFt(x, v1, v2, FF)
    y := #v1 eq 0 select x else Evaluate(Numerator(x), v1) / Evaluate(Denominator(x), v1);
    if #v2 gt 0 and Parent(y) cmpeq FF then
        sv := v2;
        y := Evaluate(Numerator(y), sv) / Evaluate(Denominator(y), sv);
    end if;
    return y;
end function;
for attempt in [1..20] do
    v1 := [ Random([2..30]) * (-1)^Random([0,1]) : i in [1..#params] ];
    v2 := [ Random([2..30]) * (-1)^Random([0,1]) : j in [1..m] ];
    ok := true;
    try MgK := Matrix(NR, D^2, [ SpecFt(Mg[i,j], v1, v2, F) : j in [1..D^2], i in [1..NR] ]);
    catch err ok := false; if attempt eq 1 then print err`Object; end if; end try;
    if ok and Rank(MgK) eq NRel then break; end if;
end for;
EgK := EchelonForm(MgK);
gapc := function(x)
    cs := Eltseq(K!x);
    return "(" cat &cat[ Sprintf("+(%o)*E(%o)^%o", cs[i], N, i-1) : i in [1..#cs] | cs[i] ne 0 ] cat ")";
end function;
printf "GAPREL rels:= [\n";
for i in [1..NRel] do
    printf "  %o%o\n", &cat[ Sprintf("+%o*kQ.x%o*kQ.x%o", gapc(EgK[i,j]), (j-1) div D + 1, (j-1) mod D + 1) : j in [1..D^2] | EgK[i,j] ne 0 ],
        i lt NRel select "," else "";
end for;
printf "GAPREL ];\n";
quit;
