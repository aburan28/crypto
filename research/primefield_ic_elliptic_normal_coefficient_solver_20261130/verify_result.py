#!/usr/bin/env python3
"""Certificate verifier for Protocol 005; does not invoke the producer."""

import argparse
import hashlib
import importlib.util
import itertools
import json
import math
from pathlib import Path


def geometry():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_secant_20261130" / "verify.py"
    spec = importlib.util.spec_from_file_location("geometry004", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


G = geometry()
MASTER = bytes.fromhex("8b1f13d64c6d44db2fba5a1e07516e51172ba0f54fdb713155815b49f3a4d5a4")


def multiply(left, right, p):
    result = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            result[i+j] = (result[i+j] + u*v) % p
    return result


def norm(p, a, b, c):
    a0,a1,a2,b0 = c
    aa = multiply([a0,a1,a2], [a0,a1,a2], p) + [0]
    fb = multiply([b,a,0,1], multiply([b0,1],[b0,1],p), p)
    return [(aa[i]-fb[i]) % p for i in range(6)]


def inverse_sections(p,a,b,target,q):
    r,s=target; k=[(-x)%p for x in multiply([(-r)%p,1],q,p)]
    out=[]; inv2=pow(2,-1,p)
    for a2 in range(p):
        b0=(a2*a2-k[4])*inv2%p
        candidates=[]
        if a2:
            a1=(k[3]+b0*b0+a)*pow(2*a2,-1,p)%p
            a0=(k[2]-a1*a1+2*a*b0+b)*pow(2*a2,-1,p)%p
            candidates=[(a0,a1,a2,b0)]
        elif k[3]==(-(b0*b0+a))%p:
            for a1 in range(p):
                if a1*a1%p!=(k[2]+2*a*b0+b)%p: continue
                if a1:
                    candidates.append(((k[1]+a*b0*b0+2*b*b0)*pow(2*a1,-1,p)%p,a1,0,b0))
                else:
                    candidates.extend((a0,0,0,b0) for a0 in range(p)
                                      if a0*a0%p==(k[0]+b*b0*b0)%p)
        for c in candidates:
            a0,a1,a2c,b0c=c
            if norm(p,a,b,c)==k and (a0+a1*r+a2c*r*r-s*(r+b0c))%p==0: out.append(c)
    return sorted(set(out))


def random_summary(p,a,b,n,arm,count,target):
    seed=hashlib.sha256(MASTER+f"/{p}/{n}/{arm}".encode()).digest()
    rng=G.SplitMix64(int.from_bytes(seed[:8],"big")); rows=[]; hits=0
    for index in range(count):
        q=[rng.next()%p for _ in range(4)]+[1]
        sections=inverse_sections(p,a,b,target,q)
        if sections:
            hits+=1; rows.append(f"{index}:"+";".join(",".join(map(str,c)) for c in sections))
    digest=hashlib.sha256(("\n".join(rows)+("\n" if rows else "")).encode()).hexdigest()
    return hits,digest


def verify(path):
    data = json.loads(Path(path).read_text())
    assert data["protocol_id"] == "PRIMEFIELD-IC-ELLIPTIC-NORMAL-TRIANGULAR-005"
    assert len(data["cells"]) == 12
    identities = set()
    all_exact = True
    for cell in data["cells"]:
        p,a,b,n,arm = (cell[k] for k in ("p","a","b","n","arm"))
        assert (p,n,arm) not in identities
        identities.add((p,n,arm))
        base, valid_x = G.factor_base(p,a,b,n)
        target, planted, seed = G.derive_target(p,a,b,n,arm,base)
        assert cell["target"] == list(target) and cell["planted_ids"] == planted
        assert cell["target_seed"] == seed
        mu = [x for x in range(1,p) if pow(x,n,p)==1]
        quartics = math.comb(len(mu),4)
        assert cell["quartics"] == quartics
        assert cell["inverse_trials"] == quartics*p
        assert cell["projective_sections_control"] == p**3+p**2+p+1
        generic = G.generic_witnesses(base,target,p,a)
        assert cell["generic_hash"] == G.solution_hash(generic)
        retained = []
        for cert in cell["certificates"]:
            roots = cert["roots"]
            assert roots == sorted(roots) and len(set(roots)) == 4
            q = [1]
            for root in roots:
                assert root in mu
                q = multiply(q,[(-root)%p,1],p)
            assert q == cert["quartic"]
            product = multiply([(-target[0])%p,1],q,p)
            k = [(-x)%p for x in product]
            coeff = cert["coeff"]
            assert norm(p,a,b,coeff) == k
            a0,a1,a2,b0 = coeff
            assert (a0+a1*target[0]+a2*target[0]**2-target[1]*(target[0]+b0))%p == 0
            ids = cert["ids"]
            assert len(ids)==4 and len({base[i][0] for i in ids})==4
            assert G.point_sum(base,ids,p,a)==target
            for i in ids:
                x,y=base[i]
                assert x in roots and (a0+a1*x+a2*x*x+(x+b0)*y)%p==0
            retained.append(tuple(ids))
        retained = sorted(set(retained))
        assert cell["candidate_count"] == len(retained)
        assert cell["candidate_hash"] == G.solution_hash(retained)
        exact = retained == generic
        all_exact &= exact
        assert (cell["candidate_hash"] == cell["generic_hash"]) == exact
        assert cell["random_quartics"] == quartics
        assert cell["random_inverse_trials"] == quartics*p
        random_hits,random_hash=random_summary(p,a,b,n,arm,quartics,target)
        assert cell["random_representation_hits"]==random_hits
        assert cell["random_hash"]==random_hash
    assert len(identities)==12
    assert data["all_witness_sets_equal"] == all_exact
    advance = all(c["inverse_trials"] < c["projective_sections_control"] for c in data["cells"])
    expected = ("TRIANGULAR_INVERSION_ADVANCE+QUARTIC_ENUMERATION_STOP"
                if all_exact and advance else "QUARTIC_ENUMERATION_STOP" if all_exact else "INVALID")
    assert data["decision"] == expected
    return {"cells":12,"decision":expected,"status":"VERIFIED"}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(); parser.add_argument("result"); args=parser.parse_args()
    report=verify(args.result)
    print(json.dumps(report,sort_keys=True,separators=(",",":")))
