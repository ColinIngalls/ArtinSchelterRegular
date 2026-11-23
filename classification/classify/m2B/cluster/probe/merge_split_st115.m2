-- merge the two mod-p pieces (45 gens, containing v_20) of a K-prime that splits mod p into their intersection
-- (used 10-10 for st115_c222; superseded: the split component is now just dropped as UNRESOLVED, trees1p3/)
args = drop(commandLine, 3); fin = args#0; fout = args#1; p = value args#2;
R = (ZZ/p)[(getSymbol "v")_1..(getSymbol "v")_20]; use R;
cs = {}; cur = null;
for l in lines get fin do (
    if l == "PRIME" then (if cur =!= null then cs = append(cs, cur); cur = {})
    else if match("^PG ", l) then cur = append(cur, substring(3, l)));
if cur =!= null then cs = append(cs, cur);
isSplit = c -> #c == 45 and member("v_20", c);
sp = select(cs, isSplit); rest = select(cs, c -> not isSplit c);
if #sp != 2 then error("expected 2 split pieces, got " | toString(#sp));
P = intersect apply(sp, c -> ideal apply(c, value));
G = flatten entries gens gb P;
G = apply(G, g -> g * (1 / leadCoefficient g));
f = openOut fout;
for c in rest do (f << "PRIME" << endl; for g in c do f << "PG " << g << endl);
f << "PRIME" << endl; for g in G do f << "PG " << toString g << endl;
f << "DONE " << #rest + 1 << " (2 split pieces merged by intersection)" << endl; close f;
stderr << fout << ": merged piece has " << #G << " gens, codim " << codim P << endl;
