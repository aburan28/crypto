"""Enumerate 2-primary profiles using independent counts of killed elements."""
from itertools import combinations_with_replacement, product


def profiles(limit, dim, obstruction):
    result = []
    for orders in combinations_with_replacement((2, 4, 8), dim):
        if max(orders) > limit:
            continue
        elements = product(*(range(a) for a in orders))
        killed = {x for x in elements if all(4*t % a == 0 for t, a in zip(x, orders))}
        doubles = {tuple(2*t % a for t, a in zip(x, orders)) for x in killed}
        two = {x for x in killed if all(2*t % a == 0 for t, a in zip(x, orders))}
        if len(two) == 2**dim and len(two) == len(doubles) * 2**obstruction:
            result.append(orders)
    return result


source = profiles(4, 6-2, 2)
target = profiles(4, 6-2, 4)
relaxed = profiles(8, 6-2, 2)
if source != [(2, 2, 4, 4)] or target != [(2, 2, 2, 2)]:
    raise ValueError((source, target))
if (2, 2, 8, 8) not in relaxed:
    raise ValueError("Missing order-eight control")
print("Source", source, "target", target, "without exponent transfer up to 8", relaxed)
