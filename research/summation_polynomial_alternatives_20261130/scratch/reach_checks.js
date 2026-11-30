// Scratch numeric checks of formulas derived in slot_coppersmith.md.
// Finite sums only; no lattice reduction. Run: node reach_checks.js
'use strict';
const f = (x, d = 6) => Number(x).toFixed(d);

// ---------- A. S_3 in (e1,e2): triangle |beta| <= 2*ell, weights (delta, 2 delta).
// One row per monomial, leading vertex a=(2,0) -> k=floor(i/2); a=(0,2) -> k=floor(j/2); take the best per monomial.
function encTriangle(ell) {
  let sk = 0, cost = 0, n = 0;
  for (let i = 0; i <= 2 * ell; i++) for (let j = 0; i + j <= 2 * ell; j++) {
    const k = Math.max(Math.floor(i / 2), Math.floor(j / 2)); // best of the two vertices
    sk += k; cost += i + 2 * j; n++;
  }
  return { dim: n, delta: sk / cost };
}
console.log('A. S_3 (e1,e2) triangle, bounds (B,B^2): reach delta_ell (one row per monomial, best vertex)');
for (const ell of [1, 2, 3, 5, 10, 20, 50, 100, 200, 400]) { const r = encTriangle(ell); console.log(`  ell=${ell} dim=${r.dim} delta=${f(r.delta)}  (x^delta)^3 bound: lambda1+lambda2=${f(3 * r.delta)} -> 1/2`); }
console.log('  limit predicted: 1/6 =', f(1 / 6));

// ---------- B. Two-target S_3 sharing x1, joint shifts, box M=[0,4s*ell]x[0,2ell]x[0,2ell].
// k(beta) = max k1+k2 s.t. k1<=min(u2,ell-u2), k2<=min(u3,ell-u3), 2(k1+k2) <= min(beta1, L1-beta1).
function twoTarget(ell, s) {
  let sk = 0, cost = 0, n = 0;
  const L1 = Math.round(4 * s * ell);
  for (let b1 = 0; b1 <= L1; b1++) for (let u2 = 0; u2 <= ell; u2++) for (let u3 = 0; u3 <= ell; u3++) {
    const c1 = Math.min(u2, ell - u2), c2 = Math.min(u3, ell - u3), c12 = Math.floor(Math.min(b1, L1 - b1) / 2);
    sk += Math.min(c1 + c2, c12); cost += b1 + 2 * u2 + 2 * u3; n++;
  }
  return { dim: n, delta: sk / cost };
}
console.log('\nB. Two-target S_3(x1,x2,t1)=0, S_3(x1,x3,t2)=0 mod p, joint-shift box lattice: reach per unknown');
for (const s of [0.5, 0.75, 1, 1.25, 1.5]) {
  const row = [];
  for (const ell of [5, 10, 20, 30]) row.push(`ell=${ell}:${f(twoTarget(ell, s).delta)}`);
  console.log(`  s=${s}  ${row.join('  ')}`);
}
console.log('  predicted (s=1, ell->inf): 17/96 =', f(17 / 96), '; single-polynomial S_3: 1/6 =', f(1 / 6), '; ratio 17/96 / (1/6) =', f(17 / 16));

// ---------- C. Chain of n S_3's sharing unknowns (MV Thm 6 shape): f_k(y_{k-1},y_k), simplex |beta|<4t.
// one row per monomial: k(beta)= floor(max_k min(beta_{k-1},beta_k)/2). Also report the all-rows sum (MV accounting).
function chain(n, t) {
  const N = n + 1, L = 4 * t - 1; let sk = 0, cost = 0, cnt = 0, skAll = 0;
  const b = new Array(N).fill(0);
  let sum = 0, idx = 0;
  // iterate all compositions with |beta|<=L (recursive)
  (function rec(i) {
    if (i === N) {
      let mx = 0, all = 0;
      for (let k = 1; k <= n; k++) { const m = Math.min(b[k - 1], b[k]) / 2; if (m > mx) mx = m; all += m; }
      sk += mx; skAll += all; cost += sum; cnt++; return;
    }
    for (let v = 0; v <= L - sum; v++) { b[i] = v; sum += v; rec(i + 1); sum -= v; }
  })(0);
  return { dim: cnt, deltaOneRow: sk / cost, deltaAllRows: skAll / cost };
}
console.log('\nC. Chain f_k(y_{k-1},y_k)=S3-type, n polynomials, n+1 shared unknowns, simplex |beta|<4t');
for (const [n, t] of [[1, 30], [2, 20], [3, 14], [4, 11], [5, 9], [6, 8], [8, 6]]) {
  const r = chain(n, t);
  console.log(`  n=${n} t=${t} dim=${r.dim}  one-row-per-monomial reach=${f(r.deltaOneRow)}   all-rows (MV accounting)=${f(r.deltaAllRows)}   MV closed form n/(4(n+1))=${f(n / (4 * (n + 1)))}`);
}

// ---------- D. Product-polynomial family: delta* = 2w / ((N+1) * sum_i D_i)
const prod = (w, N, D) => 2 * w / ((N + 1) * D.reduce((a, b) => a + b, 0));
console.log('\nD. Product-polynomial (JM basic on prod f_j mod p^w): delta* = 2w/((N+1) sum D_i)');
const rowsD = [
  ['S3 single (reference)', 1, 2, [2, 2]],
  ['S4 single (reference)', 1, 3, [4, 4, 4]],
  ['S5 single (reference)', 1, 4, [8, 8, 8, 8]],
  ['S3 two-target, share x1', 2, 3, [4, 2, 2]],
  ['S5 two-target, share x1', 2, 7, [16, 8, 8, 8, 8, 8, 8]],
  ['S5 two-target, share 3', 2, 5, [16, 16, 16, 8, 8]],
  ['S5 star k targets share 3 (k=4)', 4, 7, [32, 32, 32, 8, 8, 8, 8]],
  ['S3 + 2 curve eqs (y_i full-size: lambda=1)', 3, 4, null],
  ['S4(x1,x2,x3,u)*S3(u,x4,t), u full-size', 2, 5, null],
];
for (const [name, w, N, D] of rowsD) {
  if (D) { console.log(`  ${name}: delta*=${f(prod(w, N, D))}`); continue; }
  if (name.startsWith('S3')) { // 10 delta + 4 < 2*3/5
    console.log(`  ${name}: condition 10*delta + 4 < 2*3/5 = ${f(6 / 5)} -> infeasible (4 > 1.2)`); }
  else { console.log(`  ${name}: condition 14*delta + 4 < 2*2/6 = ${f(2 / 3)} -> infeasible`); }
}
console.log('  S3 chain x1,x2,u1,x3,u2,x4 all small, product of 3 S3 (N=6,w=3, sumD=16):', f(prod(3, 6, [2, 2, 4, 2, 4, 2])));

// ---------- E. Cost: dimension and entry size of the JM-basic lattice for S5 even if it reached delta=1/5.
console.log('\nE. S5 JM-basic lattice: dim=(8ell+1)^4; diagonal entry <= p^ell * B^(32 ell) bits = ell*(1+32*delta)*n bits');
const nbits = 256, delta = 0.2;
for (const ell of [1, 2, 3]) {
  const D = Math.pow(8 * ell + 1, 4), bits = ell * (1 + 32 * delta) * nbits;
  const l2 = Math.log2(Math.pow(D, 4) * bits / 64), classical = 6 * Math.log2(D) + 3 * Math.log2(bits);
  const budget = 256 * (3 * delta - 0.5); // log2 p^{3 delta - 1/2} in units of log2 p -> bits of p-power
  console.log(`  ell=${ell} dim=${D} entrybits~${Math.round(bits)}  log2(D^4*logB/64 words)=${f(l2, 1)}  log2(classical D^6 log^3B bits)=${f(classical, 1)}  budget at delta=1/5, 256-bit p: p^0.1 = 2^${f(budget, 1)} field ops`);
}
console.log('  delta needed so that p^(3 delta-1/2) covers 2^56 word ops at 256 bits: delta >=', f((56 / 256 + 0.5) / 3));
console.log('  relation-cost gate: T_dec < p^((m-1) delta - 1/2); m=4: delta=1/6 -> p^0, delta=1/5 -> p^0.1, delta=1/4 -> p^0.25');
