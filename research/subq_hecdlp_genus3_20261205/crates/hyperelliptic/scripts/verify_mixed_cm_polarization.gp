/*
 * Exact PARI/GP replay for the fixed p=1993 mixed Z[i]-CM candidate.
 *
 * Requires PARI/GP >= 2.19.  Together with Deligne--Howe's polarization
 * dictionary and Oort--Ueno/strong Torelli, these checks certify one finite
 * existential absolutely simple hyperelliptic-Jacobian class of order 64*r.
 * They do not construct a curve equation, prove an infinite family, establish
 * novelty, or improve the HECDLP exponent.
 *
 * Run from the repository root with:
 *   gp -fq crates/hyperelliptic/scripts/verify_mixed_cm_polarization.gp
 */

check(c, s) = if (!c, error(s));

default(realprecision, 100);

p = 1993;
q = p^2;
H = x^3 - 11124*x^2 + 23917*x + 74575;
P = x^6 + 9462*x^5 + 40675663*x^4 + 102798724692*x^3 \
    + 161565726543487*x^2 + 149283613370990262*x \
    + 62667705263858433649;

nfF = nfinit(H);
bnfF = bnfinit(H, 1);
check(nfF.index == p, "unexpected index [O_F:Z[t]]");
check(nfF.disc == 121093254713, "unexpected F discriminant");
check(bnfF.no == 1 && bnfcertify(bnfF), "F class-number proof failed");

/* Exact O_F-basis coordinates of a generator d of the different of F. */
dv = [ \
  84185794853204723815158658846717422731178287113241815034304502425102161936370203843144866240227117037621407127134783433816938122558504795828, \
  98253188187600936794285278714593424578420166149975334057822115896695653845358737091847771911214481180369971259581103654130946464283659308, \
 -362240070434068207155905825295121348131187665078048371685115849547217110754232240602043080576396121140452002345248412006683131326514162805 \
]~;
d = nfbasistoalg(nfF, dv);
check(idealhnf(nfF, d) == nfF.diff, "d does not generate D_F");
check(nfeltnorm(nfF, d) == nfF.disc, "wrong norm for d");
check(nfeltsign(nfF, d) == [-1, 1, -1], "wrong signs for d");

/* K=F(i); the coprime discriminants imply O_K=O_F[i]. */
C = polcompositum(H, x^2 + 1, 1)[1];
Kpol = C[1];
tk = C[2];
ik = C[3];
nfK = nfinit(Kpol);
check(nfK.disc == -64*nfF.disc^2, "unexpected K discriminant");
check(ik^2 == -1, "bad image of i");

/* pi = p(1+i*t)/(1-i*t), expressed integrally in O_F[i]. */
reF = Mod(24/p*x^2 - 134*x - 2441401/p, H);
imF = Mod(-86/p*x^2 + 480*x - 1789800/p, H);
check(nfalgtobasis(nfF, reF) == [-1577, -2, 0]~, "Re(pi) not integral");
check(nfalgtobasis(nfF, imF) == [-254, 4, -2]~, "Im(pi) not integral");
re = subst(lift(reF), x, tk);
im = subst(lift(imF), x, tk);
pi = re + ik*im;
bp = re - ik*im;
check(nfalgtobasis(nfK, pi) == [-1577, -254, 2, 4, 0, 2]~, "pi basis coordinates changed");
check(nfalgtobasis(nfK, bp) == [-1577, 254, 2, -4, 0, -2]~, "bar(pi) basis coordinates changed");
check(pi*bp == q, "pi*bar(pi) != q");
check(minpoly(pi) == P, "wrong Weil polynomial");

/* D_K=(2*i*d); both signs of its reciprocal generate the codifferent. */
dk = subst(lift(d), x, tk);
Dgen = 2*ik*dk;
xi0 = 1/Dgen;
/* Howe's CM type uses the p-adic places with v(pi)>0.  Label the degree-one
 * place by the second real embedding; its i-sign pattern is [-,+,-].
 * Since sign(d)=[-,+,-], xi=+i/(2d)=-xi0 is Phi-positive. */
xi = -xi0;
check(idealhnf(nfK, Dgen) == nfK.diff, "2*i*d does not generate D_K");
check(idealhnf(nfK, xi) == nfK.codiff, "xi does not generate the codifferent");

/* In basis (e_1,e_2,e_3,i*e_1,i*e_2,i*e_3), E_xi has blocks
 * [0 -B; B 0], B_jk=Tr_F(e_j*e_k/d).  det(B)=1 proves principal. */
z = nfF.zk;
B = matrix(3, 3, j, k, nfelttrace(nfF, z[j]*z[k]/d));
check(matdet(B) == 1, "trace pairing is not unimodular");

/* Replay the full integral alternating form and Frobenius similitude in the
 * tensor basis.  This is the Deligne-module compatibility that places the
 * principal polarization over F_q rather than only over an algebraic closure. */
zk = vector(3, j, subst(lift(z[j]), x, tk));
lat = concat(zk, vector(3, j, ik*zk[j]));
clat = concat(zk, vector(3, j, -ik*zk[j]));
E = matrix(6, 6, j, k, nfelttrace(nfK, xi*clat[j]*lat[k]));
check(matdet(E) == 1, "full alternating form is not unimodular");
change_basis = matconcat(vector(6, j, nfalgtobasis(nfK, lat[j])));
pi_matrix = change_basis^-1 \
    * matconcat(vector(6, j, nfalgtobasis(nfK, pi*lat[j])));
check(denominator(pi_matrix) == 1, "Frobenius is not integral in the tensor basis");
check(mattranspose(pi_matrix)*E*pi_matrix == q*E, "Frobenius is not a q-similitude");

/* Ordinary p-adic type: residue degrees 1,1,2,2 and slopes 1,0,1,0. */
PD = idealprimedec(nfK, p);
check(vector(#PD, j, PD[j].f) == [1, 1, 2, 2], "wrong residue degrees above p");
check(vector(#PD, j, idealval(nfK, pi, PD[j])) == [2, 0, 2, 0], "wrong pi-valuations above p");

/* Absolute-simplicity certificate.  Gal(F^gal/Q)=S3 and adjoining i
 * gives only mu_4; the three nontrivial mu_4 root ratios are absent. */
check(polgalois(H)[4] == "S3", "F does not have S3 closure");
ii = Mod(y, y^2 + 1);
check(gcd(P, subst(P, x, -x)) == 1, "two roots differ by -1");
check(gcd(P, subst(P, x, ii*x)) == 1, "two roots differ by i");
check(gcd(P, subst(P, x, -ii*x)) == 1, "two roots differ by -i");

print("F index/discriminant/class number = ", nfF.index, " / ", nfF.disc, " / ", bnfF.no);
print("F integral basis = ", nfF.zk);
print("different generator coordinates = ", dv);
print("different-generator signs = ", nfeltsign(nfF, d));
print("K polynomial = ", Kpol);
print("K discriminant = ", nfK.disc);
print("pi / bar(pi) O_K coordinates = ", nfalgtobasis(nfK, pi), " / ", nfalgtobasis(nfK, bp));
print("trace block B = ", B);
print("det(B) = ", matdet(B));
print("det(E) / Frobenius q-similitude = ", matdet(E), " / verified");
print("p residue degrees = ", vector(#PD, j, PD[j].f));
print("pi valuations = ", vector(#PD, j, idealval(nfK, pi, PD[j])));
print("P(1) = ", subst(P, x, 1));
print("all exact polarization checks passed");
