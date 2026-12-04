#!/usr/bin/env python3
"""Cold table-free isogeny map and leaf labels on one frozen toy field."""

import json
import time

P, T, N, SEED = 383, 4, 16, 20261204
MASK = (1 << 64) - 1


class Count:
    def __init__(self):
        self.data = dict(field_products=0, inversions=0, sqrt_calls=0,
                         random_words=0, group_adds=0, group_doubles=0)

    def snapshot(self):
        return self.data.copy()


count = Count()


def mul(a, b):
    count.data['field_products'] += 1
    return a * b % P


def power(a, e):
    out = 1
    while e:
        if e & 1:
            out = mul(out, a)
        e >>= 1
        if e:
            a = mul(a, a)
    return out


def inv(a):
    assert a % P
    count.data['inversions'] += 1
    return power(a % P, P - 2)


def rhs(x, a, b):
    return (mul(mul(x, x), x) + mul(a, x) + b) % P


def sqrt(a):
    count.data['sqrt_calls'] += 1
    if a == 0:
        return 0
    if power(a, (P - 1) // 2) != 1:
        return None
    y = power(a, (P + 1) // 4)
    assert mul(y, y) == a
    return y


def negate(q):
    return None if q is None else (q[0], (-q[1]) % P)


def add(u, v, a):
    if u is None:
        return v
    if v is None:
        return u
    x1, y1 = u
    x2, y2 = v
    if u == v:
        count.data['group_doubles'] += 1
    else:
        count.data['group_adds'] += 1
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if u == v:
        slope = mul((3 * mul(x1, x1) + a) % P, inv((2 * y1) % P))
    else:
        slope = mul((y2 - y1) % P, inv((x2 - x1) % P))
    x3 = (mul(slope, slope) - x1 - x2) % P
    y3 = (mul(slope, (x1 - x3) % P) - y1) % P
    return x3, y3


def scalar(q, k, a):
    out = None
    while k:
        if k & 1:
            out = add(out, q, a)
        k >>= 1
        if k:
            q = add(q, q, a)
    return out


class SplitMix:
    def __init__(self, seed):
        self.state = seed & MASK

    def word(self):
        count.data['random_words'] += 1
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)

    def range(self, n):
        limit = (1 << 64) - ((1 << 64) % n)
        while True:
            x = self.word()
            if x < limit:
                return x % n


def sample_point(rng):
    while True:
        x = rng.range(P)
        y = sqrt(rhs(x, 1, 0))
        if y is None:
            continue
        if y and rng.word() & 1:
            y = P - y
        return x, y


def velu(q, xi, tau):
    if q is None or q[0] == xi:
        return None
    d = inv((q[0] - xi) % P)
    td = mul(tau, d)
    x = (q[0] + td) % P
    y = mul(q[1], (1 - mul(td, d)) % P)
    return x, y


def build():
    rng = SplitMix(SEED)
    order = P + 1
    v = (order & -order).bit_length() - 1
    odd = order >> v
    q_draws = 0
    while True:
        q_draws += 1
        q0 = scalar(sample_point(rng), odd, 1)
        k, acc = 0, q0
        while acc is not None:
            acc = add(acc, acc, 1)
            k += 1
        if k >= T:
            q = scalar(q0, 1 << (k - T), 1)
            break
    assert scalar(q, N, 1) is None
    assert scalar(q, N // 2, 1) is not None
    r_draws = 0
    while True:
        r_draws += 1
        r = sample_point(rng)
        if scalar(add(r, r, 1), N, 1) is not None:
            break
    a, b, qj, rj = 1, 0, q, r
    steps = []
    for j in range(T):
        kernel = scalar(qj, 1 << (T - j - 1), a)
        assert kernel is not None and kernel[1] == 0
        xi = kernel[0]
        tau = (mul(3, mul(xi, xi)) + a) % P
        steps.append(dict(xi=xi, tau=tau, a=a, b=b))
        qj, rj = velu(qj, xi, tau), velu(rj, xi, tau)
        a = (a - mul(5, tau)) % P
        b = (b - mul(7, mul(xi, tau))) % P
        assert rj is not None and rj[1] * rj[1] % P == rhs(rj[0], a, b)
    assert qj is None and rj is not None and rj[1] != 0
    return q, r, rj, steps, q_draws, r_draws


def image_point(q, steps):
    for s in steps:
        q = velu(q, s['xi'], s['tau'])
    return q


def image_x(x, steps):
    for s in steps:
        if x == s['xi']:
            return None
        x = (x + mul(s['tau'], inv((x - s['xi']) % P))) % P
    return x


def label(x, q, r, image_r, steps):
    if image_x(x, steps) != image_r[0]:
        return None
    y = sqrt(rhs(x, 1, 0))
    if y is None:
        return None
    pt = (x, y)
    if image_point(pt, steps) != image_r:
        pt = negate(pt)
        assert image_point(pt, steps) == image_r
    residual = add(pt, negate(r), 1)
    bits, qi = 0, q
    top = scalar(q, N // 2, 1)
    for i in range(T):
        test = scalar(residual, 1 << (T - 1 - i), 1)
        if test == top:
            bits |= 1 << i
            residual = add(residual, negate(qi), 1)
        else:
            assert test is None
        if i + 1 < T:
            qi = add(qi, qi, 1)
    assert residual is None
    return bits


def run():
    started = time.perf_counter_ns()
    q, r, image_r, steps, q_draws, r_draws = build()
    setup = count.snapshot()
    labels, query_max = [], {k: 0 for k in setup}
    for x in range(P):
        before = count.snapshot()
        labels.append(label(x, q, r, image_r, steps))
        for key, after in count.data.items():
            query_max[key] = max(query_max[key], after - before[key])
    assert sum(x is not None for x in labels) == N
    query_total = {k: count.data[k] - setup[k] for k in setup}
    return dict(schema='pdp-implicit-supersingular-toy/v1', p=P, t=T, n=N,
                auxiliary=[1, 0], seed=SEED, q=list(q), r=list(r),
                image_r=list(image_r), steps=steps, labels=labels,
                q_draws=q_draws, r_draws=r_draws, setup=setup,
                query_total=query_total, query_max=query_max,
                wall_ns=time.perf_counter_ns() - started)


if __name__ == '__main__':
    print(json.dumps(run(), sort_keys=True, separators=(',', ':')))
