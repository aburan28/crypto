// Scratch numeric checks (v2, corrected) of formulas derived in slot_coppersmith.md.
// Finite sums only; no lattice reduction. Run: node reach_checks_v2.js
// Shift model (triangular, one row per monomial beta in M): g = x^gamma prod_j f_j^{k_j} p^{ell-K}, K = sum k_j,
// LM(g) = beta, supp(g) subset M. Leading monomial of f_j at the far corner (deg d_{j,i} in variable i):
//   constraints  sum_j k_j d_{j,i} <= beta_i for every i.  Howgrave-Graham: sum_beta K(beta) > sum_beta lambda.beta.
'use strict';
const f = (x, d = 6) => Number(x).toFixed(d);

// ---------- A. S_3 in (e1,e2): triangle |beta| <= 2ell, weights (delta, 2 delta); G has total degree 2.
// constant vertex a=0: k = ell - ceil(|beta|/2).  vertex a=(0,2): k = floor(j/2).  vertex a=(2,0): k=floor(i/2).
function encTri(ell, mode) {
  let sk = 0, cost = 0, n = 0;
  for (let i = 0; i <= 2 * ell; i++) for (let j = 0; i + j <= 2 * ell; j++) {
    const k = mode === 0 ? ell - Math.ceil((i + j) / 2) : mode === 1 ? Math.floor(j / 2) : Math.floor(i / 2);
    sk += k; cost += i + 2 * j; n++;
  }
  return { dim: n, delta: sk / cost };
}
console.log('A. S_3 in (e1,e2), triangle |beta|<=2*ell, bounds (B,B^2): reach delta_ell (one row per monomial, ONE vertex)');
for (const [m, name] of [[0, 'a=0 (constant)'], [1, 'a=(0,2)'], [2, 'a=(2,0)']]) {
  console.log(`  ${name}: ` + [1, 2, 3, 5, 10, 20, 50, 200].map(ell => `ell=${ell}:${f(encTri(ell, m).delta)}`).join('  '));
}
console.log('  predicted limit for each single vertex: 1/6 =', f(1 / 6), '(Galbraith Thm 19.2.1: X1*X2 < M^{1/d}, d=2 => 2*B^3 < p^{1/2})');
// x-encoding reference: box [0,2ell]^2, k=floor(min(i,j)/2), weights (delta,delta)
(function () { for (const ell of [1, 2, 3, 10, 50, 200]) { let sk = 0, c = 0; for (let i = 0; i <= 2 * ell; i++) for (let j = 0; j <= 2 * ell; j++) { sk += Math.floor(Math.min(i, j) / 2); c += i + j; } if ([1, 3, 200].includes(ell)) console.log(`  x-encoding box reference ell=${ell}: delta=${f(sk / c)}`); } })();

// ---------- B. Two-target S_3(x1,x2,t1)=0, S_3(x1,x3,t2)=0 mod p; joint shifts; box [0,4s*ell]x[0,2ell]x[0,2ell].
// K = max k1+k2 s.t. 2(k1+k2) <= b1, 2 k1 <= b2, 2 k2 <= b3  = min(floor(b1/2), floor(b2/2)+floor(b3/2)).
function twoTarget(ell, s) {
  let sk = 0, cost = 0, n = 0; const L1 = Math.round(4 * s * ell);
  for (let b1 = 0; b1 <= L1; b1++) for (let b2 = 0; b2 <= 2 * ell; b2++) for (let b3 = 0; b3 <= 2 * ell; b3++) {
    sk += Math.min(Math.floor(b1 / 2), Math.floor(b2 / 2) + Math.floor(b3 / 2)); cost += b1 + b2 + b3; n++;
  }
  return { dim: n, delta: sk / cost };
}
console.log('\nB. Two-target S_3 sharing x1: joint-shift box lattice, reach per unknown (single S_3: 1/6 = 0.166667)');
for (const s of [0.5, 0.75, 1, 1.25, 1.5, 2]) console.log(`  s=${s}: ` + [3, 6, 10, 15].map(ell => `ell=${ell}:${f(twoTarget(ell, s).delta)}(dim ${twoTarget(ell, s).dim})`).join('  '));
console.log('  closed form (s=1, ell->inf): E[min(A,B)]/(4) with A~U[0,2], B triangular: (17/24)/4 = 17/96 =', f(17 / 96));

// ---------- C. Chain f_j(y_{j-1},y_j), j=1..n (S_3-type, degree 2 per var), n+1 unknowns, box u in [0,ell]^{n+1}, beta_i = 2 u_i.
// constraints: k_1 <= u_0, k_j + k_{j+1} <= u_j, k_n <= u_n  => K = max flow = min-weight vertex cover of the path (DP).
function chain(n, ell) {
  const N = n + 1; let sk = 0, cost = 0, cnt = 0; const u = new Array(N).fill(0);
  const cover = (w) => { // min weight vertex cover on path 0..n
    let a = 0, b = 0; // a: node not in cover (prev in cover), b: prev in cover
    for (let i = 0; i < w.length; i++) { const nb = w[i] + Math.min(a, b), na = b; a = na; b = nb; }
    return Math.min(a, b);
  };
  (function rec(i) { if (i === N) { sk += cover(u); cost += 2 * u.reduce((x, y) => x + y, 0); cnt++; return; } for (let v = 0; v <= ell; v++) { u[i] = v; rec(i + 1); } })(0);
  return { dim: cnt, delta: sk / cost };
}
console.log('\nC. Chain of n S_3-type polynomials on a path (n+1 shared unknowns), joint shifts, box monomial set');
for (const [n, ell] of [[1, 12], [2, 10], [3, 8], [4, 7], [5, 6], [6, 5], [8, 4]]) console.log(`  n=${n} ell=${ell} dim=${chain(n, ell).dim} reach=${f(chain(n, ell).delta)}   (single S_3: 1/8 = 0.125 at n=1 in this box; MV closed form n/(4(n+1)) = ${f(n / (4 * (n + 1)))})`);
console.log('  note: the n=1 box value 1/8 is MV Theorem 5; the JM-optimal monomial set gives 1/6.');

// ---------- D. Closed forms (derived here): star of k S_5 targets sharing 3 of 4 points; two S_5 targets sharing 3.
function starS5(k) { // K = min(k*m3, T_k), m3=min of 3 U[0,1], T_k = sum of k U[0,1]; Monte Carlo-free: numerically integrate
  // E[K] = int_0^k P(k*m3 > z) P(T_k > z) dz ; P(m3 > x) = (1-x)^3 ; Irwin-Hall for T_k
  const cdf = (z) => { let s = 0; for (let m = 0; m <= Math.floor(z); m++) s += Math.pow(-1, m) * choose(k, m) * Math.pow(z - m, k); return s / fact(k); };
  let E = 0; const steps = 20000, h = k / steps;
  for (let i = 0; i < steps; i++) { const z = (i + 0.5) * h; E += Math.pow(1 - z / k, 3) * (1 - cdf(z)) * h; }
  return E / (4 * (k + 3)); // cost = 8*delta*(k+3)/2
}
function fact(n) { let r = 1; for (let i = 2; i <= n; i++) r *= i; return r; }
function choose(n, m) { return fact(n) / (fact(m) * fact(n - m)); }
console.log('\nD. S_5 multi-target joint lattices (closed forms derived here): reach per unknown vs single 1/80 = 0.0125');
console.log('  two S_5 targets sharing 3 of 4 points: analytic 0.2177/20 =', f((17 / 80 + 1 / 192) / 20));
for (const k of [4, 8, 16, 32, 64, 128]) console.log(`  star, k=${k} targets sharing 3 points: ${f(starS5(k))}   (limit k/(16(k+3)) -> 1/16 = 0.0625)`);

// ---------- E. Cost of an S_5 JM lattice even if it reached delta=1/5
console.log('\nE. S_5 JM-basic lattice: dim=(8ell+1)^4; diagonal entry <= p^ell*B^(32ell) = ell*(1+32*delta)*n bits; 256-bit p');
const nbits = 256, delta = 0.2;
for (const ell of [1, 2, 3]) {
  const D = Math.pow(8 * ell + 1, 4), bits = ell * (1 + 32 * delta) * nbits;
  const l2 = Math.log2(Math.pow(D, 4) * bits / 64), classical = 6 * Math.log2(D) + 3 * Math.log2(bits);
  console.log(`  ell=${ell} dim=${D} entrybits~${Math.round(bits)} log2(D^4*logB/64 words)=${f(l2, 1)} log2(D^6*log^3 B bits)=${f(classical, 1)}`);
}
console.log('  per-decomposition budget T_dec < p^((m-1)delta-1/2): m=4: delta=1/6 -> p^0, 1/5 -> p^0.1 (2^25.6 field ops at 256 bits), 1/4 -> p^0.25');
console.log('  delta for p^(3delta-1/2) to cover 2^56 word ops at 256 bits: delta >=', f((56 / 256 + 0.5) / 3));
