default(parisize, "2G");
p255 = 2^255 - 19; l255 = 2^252 + 27742317777372353535851937790883648493; N255 = 8*l255; t255 = p255 + 1 - N255;
D = t255^2 - 4*p255; C = abs(D) / (2^4 * 16451);
print("Curve25519: |Delta_pi| = ", abs(D)); print("cofactor C' = |Delta_pi|/(2^4*16451) = ", C, "  (", #binary(C), " bits, ", #Str(C), " digits)  ispseudoprime: ", ispseudoprime(C), "  issquare: ", issquare(C));
T0 = getabstime(); F = factorint(C); T1 = getabstime();
print("factorint(C') = ", F); print("product check: ", factorback(F) == C, "   isprime each: ", apply(isprime, F[,1]~), "   squarefree: ", vecmax(F[,2]) == 1);
print("time_ms: ", T1 - T0);
print("D_K = coredisc(Delta_pi) = ", coredisc(D), "   f_pi = ", sqrtint(D / coredisc(D)), "   D_K mod 8 = ", coredisc(D) % 8, "   bits: ", #binary(abs(coredisc(D))));
quit;
