-- final1122 item 6: locus of 2-dim Y in V with R cap (Y (x) Y) != 0 for F71 / F72 (rigid), exact over Q(zeta_8).
-- Necessary for a twisted tensor product (U, W) and for a double Ore extension over B = k<Y>/(r).
K = toField(QQ[z]/(z^4+1));
zK = promote(z, K);
fams = {
 ("F71", (p1,p2,p3,p4) -> {
   {(1,1,1), (3,3, 1/2*p1*p2^4/(p3^3*p4^2)), (4,2, 1/2*(zK^3-zK)*p1*p2^3/(p3^2*p4^2))},
   {(1,3,1), (3,1,-zK), (4,4,-p1*p2/(p3*p4))},
   {(1,4,1), (3,2, 1/2*(zK^2-1)*p2^2/(p3*p4))},
   {(2,2,1), (3,1,(-zK^3+zK)*p4/p2), (4,4,p1/p3)},
   {(2,3,1), (4,1,(-zK^2-1)*p3*p4/p2^2)},
   {(2,4,1), (3,3,p2/p3), (4,2,zK^3)}}),
 ("F72", (p1,p2,p3,p4) -> {
   {(1,1,1), (3,3, 1/2*zK^2*p1^4*p3/(p2^3*p4^2)), (4,2, 1/2*(zK^3+zK)*p1^3*p3/(p2^2*p4^2))},
   {(1,2,1), (3,4, 1/2*(-zK^3+zK)*p1^2/(p2*p4))},
   {(1,3,1), (3,1,-zK^3), (4,4,zK^2*p1/p4)},
   {(2,1,1), (4,3, 1/2*(zK^3-zK)*p1^2/(p2*p4))},
   {(2,2,1), (3,1,(-zK^3+zK)*p2*p4/(p1*p3)), (4,4,zK^2*p2/p3)},
   {(2,4,1), (3,3,p1/p2), (4,2,zK)}})};
-- (F72 has 6 relations; its 6th printed relation is used as given in maximal_families.csv)
S = QQ[a,b,c,d,z];

toS = e -> value toString e;
for fam in fams do for pv in {(1,1,1,1), (2,3,5,7)} do (
  rels := (fam_1) pv;
  Rm := matrix apply(rels, r -> (v := new MutableList from 16:0_K; for t in r do v#(4*(t_0-1)+t_1-1) = v#(4*(t_0-1)+t_1-1) + promote(t_2,K); toList v));
  assert(rank Rm == 6);
  Ann := transpose gens ker Rm;          -- 10 x 16, Ann * v = 0 iff v in R
  Ann = matrix applyTable(entries Ann, toS);
  total := 0;
  for piv in subsets(4, 2) do (
    free := select(4, i -> not member(i, piv));
    -- Y = row space of Y0 (2 x 4): identity at piv, (a b ; c d) at free
    Y0 := mutableMatrix(S, 2, 4);
    Y0_(0, piv_0) = 1; Y0_(1, piv_1) = 1;
    Y0_(0, free_0) = a; Y0_(0, free_1) = b; Y0_(1, free_0) = c; Y0_(1, free_1) = d;
    Y0 = matrix Y0;
    UU := matrix apply(16, j -> apply(4, k -> Y0_(k//2, j//4) * Y0_(k%2, j%4)));   -- 16 x 4
    N := Ann * UU;                        -- 10 x 4
    I := minors(4, N) + ideal(z^4+1);
    dI := dim I - 0;
    print(fam_0 | " p=" | toString pv | " chart " | toString piv | " dim(locus) = " | toString dI);
    if dI >= 0 then for P in decompose I do (
      -- quotient map q: V -> V/Y (2 x 4), kernel Y: v |-> v_free - v_piv * M
      M := matrix{{a,b},{c,d}};
      q := mutableMatrix(S, 2, 4);
      for k from 0 to 1 do (q_(k, free_k) = 1; for l from 0 to 1 do q_(k, piv_l) = -M_(l,k));
      q = matrix q;
      RmS := matrix applyTable(entries Rm, toS);                      -- 6 x 16
      -- left: (q (x) id)(R) in k^2 (x) k^4 ; right: (id (x) q)(R) in k^4 (x) k^2
      piL := RmS * transpose(q ** id_(S^4));                          -- 6 x 8
      piR := RmS * transpose(id_(S^4) ** q);                          -- 6 x 8
      EYL := (id_(S^2)) ** Y0;                                          -- 4 x 8 : e_k (x) y_l
      EYR := Y0 ** (id_(S^2));                                          -- 4 x 8 : y_l (x) e_k
      condL := P + minors(6, piL || EYL) + minors(6, piL);
      condR := P + minors(6, piR || EYR) + minors(6, piR);
      -- also: the relation in Y(x)Y nondegenerate (B regular of dim 2) is checked only if a condition survives
      print("   comp deg " | toString degree P | ": DOE/TTP-left dim " | toString dim condL | ", right dim " | toString dim condR | "; rank pi(R) generic: " | toString(dim(P + minors(5, piL)), dim(P + minors(5, piR))));
    );
  ));
