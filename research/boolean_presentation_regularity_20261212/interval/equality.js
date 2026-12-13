// Independent finite check of the equality table using the uncovered vertices.
// One bit per vertex. Each two-bit edge mask gives its two endpoints.
"use strict";

const size = Array.from({ length: 32 }, (_, i) => i.toString(2).replaceAll("0", "").length);
let graphs = 0, patterns = 0, budgets = 0, stars = 0;
const sharpCounts = [0, 0, 0];

function check(edges) {
    graphs++;
    const m = edges.length;
    const active = edges.reduce((a, b) => a | b, 0);
    const q = size[active];
    let leaves = 0;
    for (let v = 1; v <= active; v *= 2) {
        if (edges.filter(e => e & v).length === 1) leaves |= v;
    }
    const p = edges.filter(e => e & leaves).length;

    // Maximum independent set and minimum vertex cover of each induced graph.
    const alpha = [], tau = [];
    for (let s = 0; s <= active; s++) {
        if (s & ~active) continue;
        let best = 0;
        for (let i = s; i; i = (i - 1) & s) {
            if (edges.every(e => (i & e) !== e)) best = Math.max(best, size[i]);
        }
        alpha[s] = best;
        tau[s] = size[s] - best;
    }
    let t = q;
    for (let s = 0; s <= active; s++) {
        if (tau[s] === tau[active]) t = Math.min(t, size[s]);
    }

    // Each edge retains a subset of its two incidences.
    const lo = Array(2 * m + 1).fill(Infinity);
    const hi = Array(2 * m + 1).fill(-1);
    function enumerate(index, covered, k) {
        if (index === m) {
            patterns++;
            const score = alpha[active ^ covered];
            lo[k] = Math.min(lo[k], score);
            hi[k] = Math.max(hi[k], score);
            return;
        }
        const e = edges[index];
        for (let keep = e; ; keep = (keep - 1) & e) {
            enumerate(index + 1, covered | keep, k + 2 - size[keep]);
            if (!keep) break;
        }
    }
    enumerate(0, 0, 0);
    if (!m) return;

    let all = true;
    for (let k = 0; k <= 2 * m; k++) {
        budgets++;
        const width = hi[k] - lo[k];
        const bound = Math.min(k, 2 * m - k, m - 1);
        const sharp = width === bound;
        const predicted = k < m ? k <= Math.min(p, 2 * m - q)
            : k === m ? p === m && q <= m + 2
            : 2 * m - k <= q - t;
        if (sharp !== predicted || width > bound) {
            throw Error(JSON.stringify({ edges, k, width, bound, predicted }));
        }
        if (sharp) sharpCounts[Math.sign(k - m) + 1]++;
        all &&= sharp;
    }
    const commonCenter = edges.reduce((a, b) => a & b);
    if (all !== Boolean(commonCenter)) throw Error("Star criterion failed for " + edges);
    if (all) stars++;
}

for (let n = 0; n <= 5; n++) {
    const pairs = [];
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < i; j++) pairs.push((1 << i) | (1 << j));
    }
    for (let mask = 0; mask < (1 << pairs.length); mask++) {
        check(pairs.filter((_, i) => (mask >> i) & 1));
    }
}
if (graphs !== 1100 || patterns !== 9781382 || budgets !== 11744) {
    throw Error("Incomplete enumeration");
}
console.log(JSON.stringify({ graphs, patterns, budgets, stars, sharpCounts }));
