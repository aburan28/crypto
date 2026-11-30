// Corrected D (v3): star of k S_5 targets sharing 3 of the 4 points, joint shifts, far-corner leading monomials.
// constraints: sum_j k_j <= u_s for each shared variable s (8*(sum) <= beta_s = 8 u_s); k_j <= u_j for each private variable.
// K = min(m3, T_k), m3 = min of 3 U[0,ell], T_k = sum of k U[0,ell].  E[K] = int_0^1 (1-z)^3 * P(T_k > z) dz (ell=1).
// cost = 8*delta * E[sum of (k+3) coordinates] = 8*delta*(k+3)/2 = 4*delta*(k+3).   delta* = E[K] / (4(k+3)).
'use strict';
function fact(n){let r=1;for(let i=2;i<=n;i++)r*=i;return r}
function cdfT(z,k){let s=0;for(let m=0;m<=Math.floor(z);m++){let c=1;for(let t=0;t<m;t++)c=c*(k-t)/(t+1);s+=(m%2?-1:1)*c*Math.pow(z-m,k)}return s/fact(k)}
function star(k){let E=0,h=1/20000;for(let i=0;i<20000;i++){const z=(i+0.5)*h;E+=Math.pow(1-z,3)*(1-cdfT(z,k))*h}return [E,E/(4*(k+3))]}
for(const k of [1,2,4,8,16,64]){const [E,d]=star(k);console.log(`k=${k}: E[K]=${E.toFixed(5)}  delta*=${d.toFixed(6)}   closed-form k=1: 1/80=0.0125; k=2: (17/80+1/192)/20=0.010885; limit ~ 1/(16(k+3)) -> 0`)}
// two S_5 targets sharing ONE of four points: K = min(2 u1, m3 + m3'); E[K] = 2*(17/80+1/192) = 0.43542; cost = 8*delta*8/2 = 32 delta
console.log('two S_5 targets sharing one point: delta* =', (2*(17/80+1/192)/32).toFixed(6), '(ratio to 1/80:', (2*(17/80+1/192)/32*80).toFixed(3)+')');
