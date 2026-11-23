R = QQ[v_1..v_13];
L = lines get "/tmp/claude-1000/-home-cingalls-as-regular-project/68686f23-6d83-46e2-89b0-868e0864e1da/scratchpad/k/gens073.txt";
I = ideal apply(L, l -> value l);
I = saturate(I, v_1);
t = cpuTime();
P = minimalPrimes I;
print(#P, apply(P, p -> dim p), cpuTime() - t);
exit 0
