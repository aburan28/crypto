#!/usr/bin/env python3
"""Protocol 017 signed Mumford-pair lift producer."""

import argparse
import hashlib
import hmac
import importlib.util
import json
from pathlib import Path

import sympy as S

PROTOCOL = "PRIMEFIELD-IC-SIGNED-MUMFORD-LIFT-017"
SCHEMA = "primefield-ic-signed-mumford-arm/v1"
MASTER = bytes.fromhex("4ebe419cf1c8f0d18534ef294b21c6df0f9945bbd618f7aa6cd52b9560445c30")
ROOT = Path(__file__).resolve().parents[1]
FIXTURES = {31: (5, 10), 61: (6, 29), 101: (8, 15)}


class Failure(Exception):
    pass


def require(value, message):
    if not value:
        raise Failure(message)


def load_module(name, relative):
    path = ROOT / relative
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


GEOMETRY = load_module(
    "protocol004_geometry",
    "primefield_ic_elliptic_normal_secant_20261130/verify.py",
)


def poly_mul(left, right):
    out = [S.Integer(0)] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] += u * v
    return [S.expand(value) for value in out]


def reduce_expr(value, variables, p):
    return S.Poly(S.expand(value), *variables, modulus=p).as_expr()


def symbols(prefix, count):
    values = S.symbols(" ".join(f"{prefix}{i}" for i in range(count)))
    return (values,) if count == 1 and not isinstance(values, tuple) else tuple(values)


def signed_system(p, a, b, n, target, chart):
    require(chart in ("main", "boundary"), "chart")
    qvars = symbols("q", 4)
    yvars = symbols("y", 4)
    hvars = symbols("h", n - 4)
    kvars = symbols("k", 3)
    bvars = symbols("b", 1) if chart == "main" else ()
    q = qvars + (S.Integer(1),)
    y = yvars
    h = hvars + (S.Integer(1),)
    k = kvars

    quotient_product = poly_mul(q, h)
    quotient_equations = []
    for i, value in enumerate(quotient_product):
        expected = -1 if i == 0 else 1 if i == n else 0
        quotient_equations.append(value - expected)

    yy = poly_mul(y, y)
    f = [S.Integer(b), S.Integer(a), S.Integer(0), S.Integer(1)]
    qk = poly_mul(q, k)
    curve_equations = []
    for i in range(7):
        curve_equations.append(
            (yy[i] if i < len(yy) else 0)
            - (f[i] if i < len(f) else 0)
            - (qk[i] if i < len(qk) else 0)
        )

    r, s = target
    y0, y1, y2, y3 = yvars
    q0, q1, q2, q3 = qvars
    if chart == "main":
        b0 = bvars[0]
        c0 = b0 * y0 - y3 * q0
        c1 = y0 + b0 * y1 - y3 * q1
        c2 = y1 + b0 * y2 - y3 * q2
        c3 = y2 + b0 * y3 - y3 * q3
        chart_equations = [c3, c0 + r * c1 + r * r * c2 + s * (r + b0)]
    else:
        chart_equations = [y3, y0 + r * y1 + r * r * y2 + r**3 * y3 + s]

    order = hvars + kvars + yvars + qvars + bvars
    all_equations = quotient_equations + curve_equations + chart_equations
    equations = tuple(reduce_expr(value, order, p) for value in all_equations)
    charts = tuple(reduce_expr(value, order, p) for value in chart_equations)
    return {
        "order": order,
        "qvars": qvars,
        "yvars": yvars,
        "hvars": hvars,
        "kvars": kvars,
        "bvars": bvars,
        "equations": equations,
        "chart_equations": charts,
    }


def stream_nonzero(p, n, arm, chart, equation, monomial):
    encoded = ",".join(map(str, monomial))
    message = (
        f"primefield-ic-signed-mumford-lift/v1\0{p}/{n}/{arm}/{chart}/"
        f"support_matched/{equation}/{encoded}"
    ).encode()
    return 1 + int.from_bytes(hmac.new(MASTER, message, hashlib.sha256).digest(), "big") % (p - 1)


def support_matched_random(system, p, n, arm, chart):
    order = system["order"]
    randomized = []
    receipts = []
    for equation_index, expression in enumerate(system["chart_equations"]):
        poly = S.Poly(expression, *order, modulus=p)
        terms = []
        result = S.Integer(0)
        for monomial, _ in poly.terms():
            coefficient = stream_nonzero(p, n, arm, chart, equation_index, monomial)
            term = S.Integer(coefficient)
            for variable, exponent in zip(order, monomial):
                term *= variable**exponent
            result += term
            terms.append({"monomial": list(monomial), "coefficient": coefficient})
        randomized.append(reduce_expr(result, order, p))
        receipts.append(terms)
    equations = system["equations"][:-2] + tuple(randomized)
    return equations, receipts


def roots_from_basis(polynomials, variable, p, substitutions):
    usable = []
    for expression in polynomials:
        candidate = S.expand(expression.subs(substitutions))
        if candidate != 0 and candidate.free_symbols <= {variable}:
            usable.append(candidate)
    if not usable:
        return None, 0
    roots = []
    for value in range(p):
        if all(int(expression.subs(variable, value)) % p == 0 for expression in usable):
            roots.append(value)
    return roots, p * len(usable)


def staged_solutions(polynomials, order, p):
    states = [dict()]
    evaluations = 0
    shape = True
    stage_widths = []
    for variable in reversed(order):
        next_states = []
        roots_at_stage = 0
        for state in states:
            roots, count = roots_from_basis(polynomials, variable, p, state)
            evaluations += count
            if roots is None:
                shape = False
                continue
            roots_at_stage += len(roots)
            for root in roots:
                extended = dict(state)
                extended[variable] = root
                next_states.append(extended)
        stage_widths.append({
            "variable": str(variable),
            "input_branches": len(states),
            "output_branches": len(next_states),
            "roots": roots_at_stage,
        })
        states = next_states
        if not states:
            break
    return shape, evaluations, stage_widths, states


def evaluate_equations(equations, assignment, p):
    return [int(expression.subs(assignment)) % p for expression in equations]


def numeric_solution(system, assignment, chart):
    values = lambda variables: [int(assignment[v]) for v in variables]
    return {
        "q": values(system["qvars"]) + [1],
        "Y": values(system["yvars"]),
        "h": values(system["hvars"]) + [1],
        "k": values(system["kvars"]),
        "b0": int(assignment[system["bvars"][0]]) if chart == "main" else None,
    }


def solve_system(p, a, b, n, arm, target, chart, kind):
    system = signed_system(p, a, b, n, target, chart)
    if kind == "candidate":
        equations = system["equations"]
        random_receipt = None
    else:
        equations, random_receipt = support_matched_random(system, p, n, arm, chart)
    order = system["order"]
    basis = S.groebner(equations, *order, modulus=p, order="lex", method="f5b")
    polynomials = [item.as_expr() for item in basis.polys]
    shape, evaluations, stage_widths, assignments = staged_solutions(polynomials, order, p)
    solutions = []
    rejected = 0
    for assignment in assignments:
        if any(evaluate_equations(equations, assignment, p)):
            rejected += 1
            continue
        solutions.append(numeric_solution(system, assignment, chart))
    solutions.sort(key=lambda row: (
        tuple(row["q"]), tuple(row["Y"]), tuple(row["h"]),
        tuple(row["k"]), -1 if row["b0"] is None else row["b0"],
    ))
    return {
        "chart": chart,
        "kind": kind,
        "variables": len(order),
        "variable_order": [str(variable) for variable in order],
        "equations": len(equations),
        "input_degrees": [S.Poly(value, *order, modulus=p).total_degree() for value in equations],
        "input_terms": [len(S.Poly(value, *order, modulus=p).terms()) for value in equations],
        "basis_size": len(basis.polys),
        "basis_degrees": [item.total_degree() for item in basis.polys],
        "basis_terms": [len(item.terms()) for item in basis.polys],
        "shape": shape,
        "root_evaluations": evaluations,
        "stage_widths": stage_widths,
        "rejected_assignments": rejected,
        "solutions": solutions,
        "random_chart_coefficients": random_receipt,
    }


def mul_num(left, right, p):
    out = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] = (out[i + j] + u * v) % p
    return out


def add_num(left, right, p):
    out = [0] * max(len(left), len(right))
    for i in range(len(out)):
        out[i] = ((left[i] if i < len(left) else 0)
                  + (right[i] if i < len(right) else 0)) % p
    return out


def scale_num(values, scalar, p):
    return [scalar * value % p for value in values]


def div_monic(dividend, divisor, p):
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


def eval_poly(values, x, p):
    total = 0
    for value in reversed(values):
        total = (total * x + value) % p
    return total


def interpolate(points, p):
    result = [0]
    for i, (xi, yi) in enumerate(points):
        numerator = [1]
        denominator = 1
        for j, (xj, _) in enumerate(points):
            if i == j:
                continue
            numerator = mul_num(numerator, [-xj % p, 1], p)
            denominator = denominator * (xi - xj) % p
        result = add_num(result, scale_num(numerator, yi * pow(denominator, -1, p), p), p)
    return result + [0] * (4 - len(result))


def q_from_roots(roots, p):
    q = [1]
    for root in roots:
        q = mul_num(q, [-root % p, 1], p)
    return q


def chart_values(q, y, b0, target, p):
    r, s = target
    y0, y1, y2, y3 = y
    q0, q1, q2, q3, _ = q
    if b0 is None:
        return [y3 % p, (eval_poly(y, r, p) + s) % p]
    c0 = (b0 * y0 - y3 * q0) % p
    c1 = (y0 + b0 * y1 - y3 * q1) % p
    c2 = (y1 + b0 * y2 - y3 * q2) % p
    c3 = (y2 + b0 * y3 - y3 * q3) % p
    return [c3, (c0 + r * c1 + r * r * c2 + s * (r + b0)) % p]


def verify_solution(solution, p, a, b, n, target, base, chart, require_target):
    q, y, h, k = solution["q"], solution["Y"], solution["h"], solution["k"]
    expected = [p - 1] + [0] * (n - 1) + [1]
    require(mul_num(q, h, p) == expected, "quotient identity")
    curve_left = add_num(mul_num(y, y, p), [-b % p, -a % p, 0, -1 % p], p)
    curve_left += [0] * (7 - len(curve_left))
    curve_right = mul_num(q, k, p)
    curve_right += [0] * (7 - len(curve_right))
    require(curve_left == curve_right, "Mumford identity")
    roots = [x for x in range(p) if eval_poly(q, x, p) == 0]
    require(len(roots) == 4 and all(pow(x, n, p) == 1 for x in roots), "quartic roots")
    points = [(x, eval_poly(y, x, p)) for x in roots]
    require(all(point[1] * point[1] % p == (point[0]**3 + a * point[0] + b) % p
                for point in points), "signed curve points")
    index = {point: i for i, point in enumerate(base)}
    require(all(point in index for point in points), "factor-base points")
    ids = tuple(sorted(index[point] for point in points))
    if require_target:
        require(chart_values(q, y, solution["b0"], target, p) == [0, 0], "chart")
        require(GEOMETRY.point_sum(base, ids, p, a) == target, "target replay")
    return ids


def planted_receipt(p, a, b, n, target, base, planted):
    if not planted:
        return None
    points = [base[index] for index in planted]
    q = q_from_roots([point[0] for point in points], p)
    y = interpolate(points, p)
    dividend = [p - 1] + [0] * (n - 1) + [1]
    h, remainder = div_monic(dividend, q, p)
    require(not remainder, "planted quotient")
    curve = add_num(mul_num(y, y, p), [-b % p, -a % p, 0, -1 % p], p)
    k, remainder = div_monic(curve, q, p)
    require(not remainder, "planted Mumford")
    charts = []
    if chart_values(q, y, None, target, p) == [0, 0]:
        charts.append({"chart": "boundary", "b0": None})
    for b0 in range(p):
        if chart_values(q, y, b0, target, p) == [0, 0]:
            charts.append({"chart": "main", "b0": b0})
    require(charts, "planted chart coverage")
    return {"ids": list(planted), "q": q, "Y": y, "h": h, "k": k, "charts": charts}


def solution_hash(rows):
    return GEOMETRY.solution_hash(rows)


def solve_arm(p, n, arm, chart, kind):
    require(p in FIXTURES and n in (5, 10) and arm in ("fresh", "planted"), "cell")
    require(chart in ("main", "boundary") and kind in ("candidate", "random"), "arm")
    a, b = FIXTURES[p]
    base, valid_x = GEOMETRY.factor_base(p, a, b, n)
    require(len(base) == 2 * len(valid_x), "factor base")
    target, planted, target_seed = GEOMETRY.derive_target(p, a, b, n, arm, base)
    solver = solve_system(p, a, b, n, arm, target, chart, kind)
    generic = GEOMETRY.generic_witnesses(base, target, p, a)
    rows = set()
    certificates = []
    for solution in solver["solutions"]:
        ids = verify_solution(solution, p, a, b, n, target, base, chart, kind == "candidate")
        if kind == "candidate":
            rows.add(ids)
            certificates.append({"ids": list(ids), **solution})
    rows = sorted(rows)
    return {
        "schema": SCHEMA,
        "protocol_id": PROTOCOL,
        "cell": {"p": p, "a": a, "b": b, "n": n, "arm": arm},
        "chart": chart,
        "kind": kind,
        "base_points": len(base),
        "base_x": len(valid_x),
        "target": list(target),
        "target_seed": target_seed,
        "planted_ids": planted,
        "planted_control": planted_receipt(p, a, b, n, target, base, planted),
        "solver": solver,
        "certificates": certificates,
        "arm_witness_count": len(rows),
        "arm_witness_hash": solution_hash(rows),
        "generic_witness_count": len(generic),
        "generic_witness_hash": solution_hash(generic),
        "arm_is_subset": all(row in generic for row in rows),
        "bindings": {
            "protocol006_source_sha256": hashlib.sha256(
                (ROOT / "primefield_ic_elliptic_normal_remainder_ideal_20261130/remainder_solver.py").read_bytes()
            ).hexdigest(),
            "protocol016_source_sha256": hashlib.sha256(
                (ROOT / "primefield_ic_multiplication_rankdrop_20261130/rankdrop_quotient.py").read_bytes()
            ).hexdigest(),
            "protocol015_result_sha256": "e2657f261895fae04fc854b02fd16fdb995e0f5c51fc77e0f09ab26a07e54208",
            "protocol015_direct_charged_field_operations": 504122,
        },
    }


def selftest():
    p, a, b, n = 31, 5, 10, 5
    base, _ = GEOMETRY.factor_base(p, a, b, n)
    target, planted, _ = GEOMETRY.derive_target(p, a, b, n, "planted", base)
    receipt = planted_receipt(p, a, b, n, target, base, planted)
    require(receipt and receipt["charts"], "planted receipt")
    for chart in ("main", "boundary"):
        system = signed_system(p, a, b, n, target, chart)
        require(max(S.Poly(eq, *system["order"], modulus=p).total_degree()
                    for eq in system["equations"]) <= 2, "quadratic system")
        random_equations, random_receipt = support_matched_random(system, p, n, "planted", chart)
        require(len(random_equations) == len(system["equations"]), "random equations")
        require(len(random_receipt) == 2, "random receipt")
    print("signed Mumford producer selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--p", type=int)
    parser.add_argument("--n", type=int)
    parser.add_argument("--arm", choices=("fresh", "planted"))
    parser.add_argument("--chart", choices=("main", "boundary"))
    parser.add_argument("--kind", choices=("candidate", "random"))
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if None in (args.p, args.n, args.arm, args.chart, args.kind):
        parser.error("--p, --n, --arm, --chart, and --kind are required")
    print(json.dumps(solve_arm(args.p, args.n, args.arm, args.chart, args.kind),
                     sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
