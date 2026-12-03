def check(p, a, b, low):
    F = GF(p); E = EllipticCurve(F, [a,b])
    pts = []
    for x in range(1 << low):
        v = F(x**3 + a*x + b)
        if v == 0 and v.is_square():
            pts.append(E(F(x), 0))
        elif v.is_square():
            y = v.sqrt()
            pts.append(E(F(x), y)); pts.append(E(F(x), -y))
    pts = list(dict.fromkeys(pts))
    allpts = list(E.points())
    index = {P: k for k, P in enumerate(allpts)}
    print(f"b={low*2} p={p} fb_points={len(pts)} group={len(allpts)}")
    rows = []
    for P1 in pts:
        bits = 0
        for j, P2 in enumerate(pts):
            s = P1 + P2
            if s.is_zero(): continue
            col = j * len(allpts) + index[s]
            bits |= (1 << col)
        rows.append(bits)
    basis = {}
    rank = 0
    for row in rows:
        while row:
            piv = row.bit_length() - 1
            if piv in basis:
                row ^= basis[piv]
            else:
                basis[piv] = row
                rank += 1
                break
    print(f"  rank={rank} / {len(pts)}")

check(223, 138, 1, 4)
check(2371, 194, 612, 6)
