#!/usr/bin/env python3
"""Independent Protocol 017 arm verifier; does not import the producer."""

import argparse
import copy
import hashlib
import hmac
import importlib.util
import json
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-SIGNED-MUMFORD-LIFT-017"
SCHEMA = "primefield-ic-signed-mumford-arm/v1"
MASTER = bytes.fromhex("4ebe419cf1c8f0d18534ef294b21c6df0f9945bbd618f7aa6cd52b9560445c30")
ROOT = Path(__file__).resolve().parents[1]
FIXTURES = {31: (5, 10), 61: (6, 29), 101: (8, 15)}


class Reject(Exception):
    pass


def require(value, message):
    if not value:
        raise Reject(message)


def load_base():
    path = ROOT / "primefield_ic_multiplication_rankdrop_20261130/verify_result.py"
    spec = importlib.util.spec_from_file_location("protocol016_independent_geometry", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BASE = load_base()


def mul(left, right, p):
    out = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] = (out[i + j] + u * v) % p
    return out


def add(left, right, p):
    out = [0] * max(len(left), len(right))
    for i in range(len(out)):
        out[i] = ((left[i] if i < len(left) else 0)
                  + (right[i] if i < len(right) else 0)) % p
    return out


def scale(values, scalar, p):
    return [scalar * value % p for value in values]


def evaluate(values, x, p):
    total = 0
    for value in reversed(values):
        total = (total * x + value) % p
    return total


def divide_monic(dividend, divisor, p):
    work = [value % p for value in dividend]
    quotient = [0] * max(0, len(work) - len(divisor) + 1)
    while len(work) >= len(divisor):
        degree = len(work) - len(divisor)
        leading = work[-1] % p
        quotient[degree] = leading
        for j, value in enumerate(divisor):
            work[degree + j] = (work[degree + j] - leading * value) % p
        while work and work[-1] == 0:
            work.pop()
    return quotient, work


def interpolate(points, p):
    result = [0]
    for i, (xi, yi) in enumerate(points):
        numerator = [1]
        denominator = 1
        for j, (xj, _) in enumerate(points):
            if i == j:
                continue
            numerator = mul(numerator, [-xj % p, 1], p)
            denominator = denominator * (xi - xj) % p
        result = add(result, scale(numerator, yi * pow(denominator, -1, p), p), p)
    return result + [0] * (4 - len(result))


def q_from_roots(roots, p):
    q = [1]
    for root in roots:
        q = mul(q, [-root % p, 1], p)
    return q


def chart_values(q, y, b0, target, p):
    r, s = target
    y0, y1, y2, y3 = y
    q0, q1, q2, q3, _ = q
    if b0 is None:
        return [y3 % p, (evaluate(y, r, p) + s) % p]
    c0 = (b0 * y0 - y3 * q0) % p
    c1 = (y0 + b0 * y1 - y3 * q1) % p
    c2 = (y1 + b0 * y2 - y3 * q2) % p
    c3 = (y2 + b0 * y3 - y3 * q3) % p
    return [c3, (c0 + r * c1 + r * r * c2 + s * (r + b0)) % p]


def variable_order(n, chart):
    names = [f"h{i}" for i in range(n - 4)]
    names += ["k0", "k1", "k2", "y0", "y1", "y2", "y3", "q0", "q1", "q2", "q3"]
    if chart == "main":
        names.append("b0")
    return names


def exponent(names, **powers):
    return tuple(powers.get(name, 0) for name in names)


def chart_supports(p, n, chart, target):
    names = variable_order(n, chart)
    r, s = target
    if chart == "main":
        first = {
            exponent(names, y2=1): 1,
            exponent(names, b0=1, y3=1): 1,
            exponent(names, y3=1, q3=1): -1,
        }
        second = {}

        def put(coefficient, **powers):
            key = exponent(names, **powers)
            second[key] = (second.get(key, 0) + coefficient) % p

        put(1, b0=1, y0=1)
        put(-1, y3=1, q0=1)
        put(r, y0=1)
        put(r, b0=1, y1=1)
        put(-r, y3=1, q1=1)
        put(r * r, y1=1)
        put(r * r, b0=1, y2=1)
        put(-r * r, y3=1, q2=1)
        put(s * r)
        put(s, b0=1)
        supports = [first, second]
    else:
        first = {exponent(names, y3=1): 1}
        second = {}
        for coefficient, powers in (
            (1, {"y0": 1}), (r, {"y1": 1}), (r * r, {"y2": 1}),
            (r**3, {"y3": 1}), (s, {}),
        ):
            key = exponent(names, **powers)
            second[key] = (second.get(key, 0) + coefficient) % p
        supports = [first, second]
    return [sorted((key for key, value in support.items() if value % p), reverse=True)
            for support in supports]


def stream_nonzero(p, n, arm, chart, equation, monomial):
    encoded = ",".join(map(str, monomial))
    message = (
        f"primefield-ic-signed-mumford-lift/v1\0{p}/{n}/{arm}/{chart}/"
        f"support_matched/{equation}/{encoded}"
    ).encode()
    return 1 + int.from_bytes(hmac.new(MASTER, message, hashlib.sha256).digest(), "big") % (p - 1)


def expected_random_receipt(p, n, arm, chart, target):
    return [[{"monomial": list(monomial),
              "coefficient": stream_nonzero(p, n, arm, chart, equation, monomial)}
             for monomial in support]
            for equation, support in enumerate(chart_supports(p, n, chart, target))]


def evaluate_random_chart(solution, receipt, n, chart, p):
    names = variable_order(n, chart)
    values = {}
    for i, value in enumerate(solution["h"][:-1]):
        values[f"h{i}"] = value
    for i, value in enumerate(solution["k"]):
        values[f"k{i}"] = value
    for i, value in enumerate(solution["Y"]):
        values[f"y{i}"] = value
    for i, value in enumerate(solution["q"][:-1]):
        values[f"q{i}"] = value
    if chart == "main":
        values["b0"] = solution["b0"]
    equations = []
    for terms in receipt:
        total = 0
        for term in terms:
            product = term["coefficient"]
            for name, power in zip(names, term["monomial"]):
                product = product * pow(values[name], power, p) % p
            total = (total + product) % p
        equations.append(total)
    return equations


def verify_solution(solution, p, a, b, n, target, base, chart, kind, random_receipt):
    q, y, h, k = solution["q"], solution["Y"], solution["h"], solution["k"]
    require(len(q) == 5 and q[-1] == 1, "q")
    require(len(y) == 4 and len(h) == n - 3 and h[-1] == 1 and len(k) == 3, "shapes")
    require(all(isinstance(value, int) and 0 <= value < p for values in (q, y, h, k)
                for value in values), "field values")
    require((solution["b0"] is None) == (chart == "boundary"), "b0 chart")
    if chart == "main":
        require(isinstance(solution["b0"], int) and 0 <= solution["b0"] < p, "b0")
    expected = [p - 1] + [0] * (n - 1) + [1]
    require(mul(q, h, p) == expected, "quotient identity")
    left = add(mul(y, y, p), [-b % p, -a % p, 0, -1 % p], p)
    left += [0] * (7 - len(left))
    right = mul(q, k, p)
    right += [0] * (7 - len(right))
    require(left == right, "Mumford identity")
    roots = [x for x in range(p) if evaluate(q, x, p) == 0]
    require(len(roots) == 4 and all(pow(x, n, p) == 1 for x in roots), "quartic roots")
    points = [(x, evaluate(y, x, p)) for x in roots]
    require(all(point[1] * point[1] % p == BASE.rhs(point[0], p, a, b) for point in points),
            "curve points")
    index = {point: i for i, point in enumerate(base)}
    require(all(point in index for point in points), "factor base")
    ids = tuple(sorted(index[point] for point in points))
    if kind == "candidate":
        require(chart_values(q, y, solution["b0"], target, p) == [0, 0], "chart equations")
        require(BASE.point_sum(base, ids, p, a) == target, "target replay")
    else:
        require(evaluate_random_chart(solution, random_receipt, n, chart, p) == [0, 0],
                "random chart equations")
    return ids


def planted_receipt(p, a, b, n, target, base, planted):
    if not planted:
        return None
    points = [base[index] for index in planted]
    q = q_from_roots([point[0] for point in points], p)
    y = interpolate(points, p)
    dividend = [p - 1] + [0] * (n - 1) + [1]
    h, remainder = divide_monic(dividend, q, p)
    require(not remainder, "plant quotient")
    curve = add(mul(y, y, p), [-b % p, -a % p, 0, -1 % p], p)
    k, remainder = divide_monic(curve, q, p)
    require(not remainder, "plant Mumford")
    charts = []
    if chart_values(q, y, None, target, p) == [0, 0]:
        charts.append({"chart": "boundary", "b0": None})
    for b0 in range(p):
        if chart_values(q, y, b0, target, p) == [0, 0]:
            charts.append({"chart": "main", "b0": b0})
    require(charts, "plant chart")
    return {"ids": list(planted), "q": q, "Y": y, "h": h, "k": k, "charts": charts}


def verify_document(document):
    require(document["schema"] == SCHEMA and document["protocol_id"] == PROTOCOL, "identity")
    cell = document["cell"]
    p, a, b, n, arm = cell["p"], cell["a"], cell["b"], cell["n"], cell["arm"]
    chart, kind = document["chart"], document["kind"]
    require(p in FIXTURES and (a, b) == FIXTURES[p] and n in (5, 10), "cell")
    require(arm in ("fresh", "planted") and chart in ("main", "boundary"), "arm/chart")
    require(kind in ("candidate", "random"), "kind")
    base, roots = BASE.factor_base(p, a, b, n)
    require(len(base) == 2 * len(roots), "factor base")
    target, planted, seed = BASE.derive_target(p, a, b, n, arm, base)
    require(document["target"] == list(target) and document["target_seed"] == seed, "target")
    require(document["planted_ids"] == planted, "planted IDs")
    require(document["planted_control"] == planted_receipt(p, a, b, n, target, base, planted),
            "planted control")
    generic = BASE.generic_witnesses(base, target, p, a)
    require(document["generic_witness_count"] == len(generic), "generic count")
    require(document["generic_witness_hash"] == BASE.solution_hash(generic), "generic hash")

    solver = document["solver"]
    expected_order = variable_order(n, chart)
    require(solver["chart"] == chart and solver["kind"] == kind, "solver identity")
    require(solver["variable_order"] == expected_order and solver["variables"] == len(expected_order),
            "variable order")
    require(solver["equations"] == n + 10, "equation count")
    require(len(solver["input_degrees"]) == solver["equations"], "input degrees")
    require(max(solver["input_degrees"]) <= 2, "quadratic degree")
    require(solver["basis_size"] == len(solver["basis_degrees"]) == len(solver["basis_terms"]),
            "basis stats")
    require(solver["root_evaluations"] >= 0 and solver["rejected_assignments"] >= 0, "counts")
    random_receipt = expected_random_receipt(p, n, arm, chart, target) if kind == "random" else None
    require(solver["random_chart_coefficients"] == random_receipt, "random receipt")

    solution_ids = []
    for solution in solver["solutions"]:
        solution_ids.append(verify_solution(
            solution, p, a, b, n, target, base, chart, kind, random_receipt))
    certificates = document["certificates"]
    if kind == "random":
        require(not certificates and document["arm_witness_count"] == 0, "random witnesses")
        rows = []
    else:
        require(len(certificates) == len(solver["solutions"]), "certificate count")
        rows = []
        for certificate, solution, ids in zip(certificates, solver["solutions"], solution_ids):
            require(certificate == {"ids": list(ids), **solution}, "certificate")
            rows.append(ids)
        rows = sorted(set(rows))
        require(all(row in generic for row in rows), "generic subset")
    require(document["arm_witness_count"] == len(rows), "witness count")
    require(document["arm_witness_hash"] == BASE.solution_hash(rows), "witness hash")
    require(document["arm_is_subset"] == all(row in generic for row in rows), "subset flag")

    bindings = document["bindings"]
    require(bindings["protocol006_source_sha256"] == hashlib.sha256(
        (ROOT / "primefield_ic_elliptic_normal_remainder_ideal_20261130/remainder_solver.py").read_bytes()
    ).hexdigest(), "Protocol 006 binding")
    require(bindings["protocol016_source_sha256"] == hashlib.sha256(
        (ROOT / "primefield_ic_multiplication_rankdrop_20261130/rankdrop_quotient.py").read_bytes()
    ).hexdigest(), "Protocol 016 binding")
    require(bindings["protocol015_result_sha256"] ==
            "e2657f261895fae04fc854b02fd16fdb995e0f5c51fc77e0f09ab26a07e54208",
            "Protocol 015 binding")
    require(bindings["protocol015_direct_charged_field_operations"] == 504122,
            "Protocol 015 cost")
    return {"status": "pass", "cell": f"p{p}-n{n}-{arm}-{chart}-{kind}",
            "solutions": len(solver["solutions"]), "witnesses": len(rows)}


def mutation_suite(document):
    rejected = []

    def reject(name, mutate):
        trial = copy.deepcopy(document)
        mutate(trial)
        try:
            verify_document(trial)
        except Exception:
            rejected.append(name)
            return
        raise Reject("accepted mutation: " + name)

    reject("curve", lambda d: d["cell"].__setitem__("a", d["cell"]["a"] + 1))
    reject("target_sign", lambda d: d["target"].__setitem__(1, -d["target"][1] % d["cell"]["p"]))
    reject("operation", lambda d: d["solver"].__setitem__(
        "root_evaluations", d["solver"]["root_evaluations"] + 1))
    reject("predecessor", lambda d: d["bindings"].__setitem__("protocol015_result_sha256", "0" * 64))
    if document["solver"]["solutions"]:
        for name, field in (("q", "q"), ("Y", "Y"), ("h", "h"), ("k", "k")):
            reject(name, lambda d, field=field: d["solver"]["solutions"][0][field].__setitem__(
                0, (d["solver"]["solutions"][0][field][0] + 1) % d["cell"]["p"]))
        if document["chart"] == "main":
            reject("chart", lambda d: d["solver"]["solutions"][0].__setitem__(
                "b0", (d["solver"]["solutions"][0]["b0"] + 1) % d["cell"]["p"]))
    if document["planted_control"]:
        reject("planted", lambda d: d["planted_control"]["q"].__setitem__(
            0, (d["planted_control"]["q"][0] + 1) % d["cell"]["p"]))
    if document["kind"] == "random":
        reject("random_coefficient", lambda d: d["solver"]["random_chart_coefficients"][0][0].__setitem__(
            "coefficient", d["solver"]["random_chart_coefficients"][0][0]["coefficient"] + 1))
    if document["certificates"]:
        reject("witness_hash", lambda d: d.__setitem__("arm_witness_hash", "0" * 64))
    return rejected


def selftest():
    p, a, b, n = 31, 5, 10, 5
    base, _ = BASE.factor_base(p, a, b, n)
    target, planted, _ = BASE.derive_target(p, a, b, n, "planted", base)
    receipt = planted_receipt(p, a, b, n, target, base, planted)
    require(receipt and receipt["charts"], "planted receipt")
    for chart in ("main", "boundary"):
        expected = expected_random_receipt(p, n, "planted", chart, target)
        require(len(expected) == 2 and all(expected), "random support")
    print("independent signed Mumford verifier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result", nargs="?")
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if not args.result:
        parser.error("result is required")
    document = json.loads(Path(args.result).read_text())
    receipt = verify_document(document)
    if args.mutations:
        receipt["mutations_rejected"] = mutation_suite(document)
    print(json.dumps(receipt, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
