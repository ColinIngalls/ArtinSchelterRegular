-- generic helpers for normal forms of 4-generator quadratic families
idx = (i,j) -> 4*(i-1)+(j-1);
monName = c -> "x" | toString(c//4+1) | "x" | toString(c%4+1);
substM = (M, Q) -> matrix apply(numrows M, r -> apply(16, nw -> (
     k := nw // 4; l := nw % 4;
     sum(16, old -> (i := old // 4; j := old % 4; if M_(r,old) == 0 then 0 else M_(r,old) * Q_(i,k) * Q_(j,l))))));
rrefRows = M -> (
  A := new MutableList from apply(numrows M, i -> new MutableList from flatten entries M^{i});
  nr := numrows M; r := 0;
  scan(16, c -> (
    if r < nr then (
      p := position(toList(r..nr-1), i -> (A#i)#c != 0);
      if p =!= null then (
        p = p + r; tmp := A#r; A#r = A#p; A#p = tmp;
        a := (A#r)#c; A#r = new MutableList from apply(toList(A#r), x -> x/a);
        scan(nr, i -> if i != r and (A#i)#c != 0 then (b := (A#i)#c; A#i = new MutableList from apply(16, j -> (A#i)#j - b*(A#r)#j)));
        r = r + 1))));
  matrix apply(r, i -> toList(A#i)));
showRows = M -> scan(numrows M, r -> print concatenate between(" + ", apply(select(16, c -> M_(r,c) != 0), c -> "(" | toString M_(r,c) | ")" | monName c)));
-- load a family at a point: returns 6x16 matrix over K. vals: hash param -> value
famMatrix = (file, K, zK, vals) -> (
  Y := K[y11,y12,y13,y14,y21,y22,y23,y24,y31,y32,y33,y34,y41,y42,y43,y44];
  use Y; z = zK;
  scan(keys vals, k -> (getSymbol k) <- vals#k);
  load file;
  rels := famRels();
  matrix apply(rels, r -> apply(gens Y, m -> coefficient(m, r))));
