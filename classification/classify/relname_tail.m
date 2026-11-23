// ---- relname tail (11-21): print the generic relations with every generator named
//  top level of Ft: if its base is a number field, the first m variables are the branch coordinates
//  (s_j if sImg[j] = Ft.j, else u_j with s_j = sImg[j]); the other variables are free parameters p_k.
B0 := BaseRing(Ft);
nfirst := (Type(B0) eq FldFunRat) select 0 else m;
nm := [];
for j in [1..Rank(Ft)] do
    if j le nfirst then Append(~nm, (sImg[j] eq Ft.j select "s" else "u") cat IntegerToString(j));
    else Append(~nm, "p" cat IntegerToString(j - nfirst)); end if;
end for;
AssignNames(~Ft, nm);
for j in [1..nfirst] do printf "SIMG %o s%o = %o\n", label, j, sImg[j]; end for;
B := B0;
if Type(B) eq FldFunRat then
    if Rank(B) gt 0 and Sprint(B.1)[1] eq "$" then AssignNames(~B, [ "s" cat IntegerToString(j) : j in [1..Rank(B)] ]); end if;
    B := BaseRing(B);
end if;
fn := ["r", "a", "b", "c"]; k := 1;
while Type(B) eq FldNum do
    AssignNames(~B, [ fn[k] ]);
    printf "FIELD %o %o : %o = 0 over %o\n", label, fn[k], DefiningPolynomial(B), BaseField(B);
    k +:= 1; B := BaseField(B);
end while;
printf "METHOD %o %o\n", label, method;
rels := [ &+[ FA | Eg[i,j] * xs[(j-1) div D + 1] * xs[(j-1) mod D + 1] : j in [1..D^2] | Eg[i,j] ne 0 ] : i in [1..NRel] ];
for rl in rels do printf "RELN %o %o\n", label, rl; end for;
quit;
