default(parisize, "1G");
p256 = 2^256 - 2^224 + 2^192 + 2^96 - 1; n256 = 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551; t256 = p256 + 1 - n256; D256 = t256^2 - 4*p256;
\\ P-256: factorization recorded in research/p224_class_number_20261022/README.md
F = [3, 5, 456597257999, 1428624589419343516204097, 46523541035814968339936406074986559003387];
print("P-256 |Delta_pi| == 3*5*456597257999*1428624589419343516204097*46523541035814968339936406074986559003387: ", vecprod(F) == abs(D256));
print("  isprime each: ", apply(isprime, F), "   bits each: ", apply(x->#binary(x), F));
print("  squarefree, Delta_pi == 1 mod 4: ", D256 % 4 == 1, "  => D_K = Delta_pi (fundamental), f_pi = 1; coredisc check: ", coredisc(D256) == D256);
print("  omega(D_K) = ", #F, " prime factors => prime discriminants t = ", #F, ", 2-rank of Cl(D_K) = t - 1 = ", #F - 1);
\\ twist of P-256
Nt = p256 + 1 + t256; q = 3317349640749355357762425066592395746459685764401801118712075735758936647;
print("P-256 twist order = 3*5*13*179*q: ", 3*5*13*179*q == Nt, "   isprime(q): ", isprime(q), "   bits(q): ", #binary(q), "   log2 sqrt(q) = ", log(q)/log(2)/2);
\\ Curve25519 twist
p255 = 2^255 - 19; l255 = 2^252 + 27742317777372353535851937790883648493; N255 = 8*l255; t255 = p255 + 1 - N255; Nt2 = p255 + 1 + t255;
print("Curve25519 twist order N' = ", Nt2, "  v_2 = ", valuation(Nt2,2), "  N'/4 = ", Nt2/4, "  isprime(N'/4): ", isprime(Nt2/4), "  bits: ", #binary(Nt2/4));
print("Curve25519 group order N = 8*l, isprime(l): ", isprime(l255), "   l bits: ", #binary(l255));
\\ P-256 n prime
print("P-256 isprime(n): ", isprime(n256));
\\ P-256 n-1 factorization vs DiSSECT (-) list
dis = [2,2,2,2,3,0x47,0x83,0x175,0xd4f,0x4429,0x952d,0xb25b1dd,0x251a76f7,0xe95f681f97,0x87b23e9d09d3e637b2aa341];
print("DiSSECT kn(k=1)(-) product == n256 - 1: ", vecprod(dis) == n256 - 1);
dis2 = [0x13, 0x267989, 0x3d1e595b7, 0xbbc0d57b651af9770bf4c5c686d490234e42764d3093394f3];
print("DiSSECT Curve25519 kn(k=1)(-) product vs l-1: ratio (l-1)/prod = ", (l255-1)/vecprod(dis2));
print("Curve25519 embedding degree check: (l-1)/6 is the order of p mod l: ", znorder(Mod(p255,l255)) == (l255-1)/6, "   DiSSECT k hex matches (l-1)/6: ", (l255-1)/6 == 0x2aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaae2529a51b2944ce6403108464d3a352);
print("P-256 embedding degree (n-1)/3 hex matches DiSSECT: ", (n256-1)/3 == 0x555555550000000055555555555555553ef7a8e48d07df81a693439654210c70);
print("DiSSECT CM disc for Curve25519 == Delta_pi/4: ", (t255^2-4*p255)/4 == -0x64c66bee483cf65c231138c2de80a413a110920000d1b1d90bf4b83b29b3ce64, "   for P-256 == Delta_pi: ", D256 == -0x3ee69e4c05512a2feb42c40318a014ae4c618ec481b963d8454f2455ea5e97c5b);
\\ appended: hex/decimal identities of the DiSSECT and std-curves values
print("P-256 trace hex 0x4319055358e8617b0c46353d039cdaaf == t: ", 0x4319055358e8617b0c46353d039cdaaf == 89188191154553853111372247798585809583);
print("Curve25519 trace hex -0xa6f7cef517bce6b2c09318d2e7ae9f7a == t: ", -0xa6f7cef517bce6b2c09318d2e7ae9f7a == -221938542218978828286815502327069187962);
print("P-256 twist order hex 0xffffffff0000000100000000000000004319055458e8617b0c46353d039cdaaf == p+1+t: ", 0xffffffff0000000100000000000000004319055458e8617b0c46353d039cdaaf == 2^256 - 2^224 + 2^192 + 2^96 - 1 + 1 + 89188191154553853111372247798585809583);
print("Curve25519 twist order hex 0x7fffffffffffffffffffffffffffffff5908310ae843194d3f6ce72d18516074 == p+1+t: ", 0x7fffffffffffffffffffffffffffffff5908310ae843194d3f6ce72d18516074 == 2^255 - 19 + 1 - 221938542218978828286815502327069187962);
print("std-curves P-256 model discriminant 47064476442213300654454205837611899485069387829947879813735601543372794627813 == -16(4a^3+27b^2) mod p: ", Mod(47064476442213300654454205837611899485069387829947879813735601543372794627813, 2^256 - 2^224 + 2^192 + 2^96 - 1) == Mod(-16*(4*(-3)^3 + 27*0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b^2), 2^256 - 2^224 + 2^192 + 2^96 - 1));
print("std-curves Curve25519 'Discriminant' 3789438435840 == 16 A^2 (A^2-4) (Montgomery model, over Z): ", 3789438435840 == 16*486662^2*(486662^2-4), "   == 2^4 (A^2-4)^... check 16*(A^2-4): ", 3789438435840 == 16*(486662^2-4), "   == (A^2-4)*16*... ratio: ", 3789438435840 / (486662^2-4));
quit;
