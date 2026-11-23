-- st111_222_21 (K = Q(zeta_8)): number of minimal primes of Q mod p for primes p = 1 mod 8 (zeta_8 -> each primitive root)
for p in {17, 41, 73} do (
  F := ZZ/p;
  w := (for a from 2 to p-1 do if (a^4 % p) == p-1 then break a);
  for e in {1,3,5,7} do (
    S = F[c_1..c_17];
    z = (w^e) % p;
    G := value get "gens21.m2";
    I := ideal G;
    t := cpuTime();
    mp := minimalPrimes I;
    print("p=" | toString p | " zeta->" | toString z | " dim " | toString dim I | " deg " | toString degree I | " #minprimes " | toString(#mp) | " dims " | toString apply(mp, dim) | " degs " | toString apply(mp, degree) | " (" | toString(cpuTime()-t) | "s)");
  ));
