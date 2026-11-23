p = 10009; F = ZZ/p; S = F[c_1..c_17];
w = (for a from 2 to p-1 do if (a^4 % p) == p-1 then break a); z = w;
I = ideal value get "gens21.m2";
J = jacobian I;
setRandomSeed 1;
for mode in {"coord", "general"} do (
  ranks := {};
  for tr from 1 to 40 do (
    L := if mode == "coord" then (
        ks := take(random toList(1..15), 6);
        ideal apply(ks, k -> c_k - random(1,9)))
      else ideal apply(6, i -> sum(17, k -> random(F) * c_(k+1)) - (if i == 0 then 1 else 0));
    I0 := I + L;
    if dim I0 == 0 then for P in decompose I0 do if degree P == 1 then (
      pt := apply(17, k -> (c_(k+1) % P));
      sub0 := map(F, S, apply(pt, e -> sub(e, F)));
      ranks = append(ranks, rank sub0 J);
    ));
  stderr << mode << " " << toString tally ranks << endl;
  print(mode | ": Jacobian ranks at F_p-points " | toString tally ranks));
