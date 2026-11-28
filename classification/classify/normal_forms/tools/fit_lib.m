// fit T = Num(X)/Den(X) (X = list of coordinate values), total degree <= d; returns kernel basis (polys) or []
function FitRat(Xs, Ts, d)
  F := Parent(Ts[1]); n := #Xs[1];
  P := PolynomialRing(F, n);
  mons := &cat[ SetToSequence(MonomialsOfDegree(P, k)) : k in [0..d] ];
  A := Matrix(F, #Ts, 2*#mons, [ [ Evaluate(m, Xs[p]) : m in mons ] cat [ -Ts[p]*Evaluate(m, Xs[p]) : m in mons ] : p in [1..#Ts] ]);
  Kr := NullspaceOfTranspose(A);
  res := [];
  for v in Basis(Kr) do
    num := &+[ v[k]*mons[k] : k in [1..#mons] ]; den := &+[ v[#mons+k]*mons[k] : k in [1..#mons] ];
    Append(~res, <num, den>);
  end for;
  return res, P;
end function;
