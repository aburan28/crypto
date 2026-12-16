"""Four-tag classification when a matching has disconnected tag graph."""
from collections import Counter
from itertools import combinations, product
from pairs import perms, I, reduce_rows


def words():
    # Two active pairs in the component graph. The numbers of edges in
    # them and the positive orientations fix all twelve tag positions.
    for a in range(1, 4):
        b = 6-a
        for c, d in product(range(a+1), range(b+1)):
            if c*2 == a or d*2 == b:
                continue
            x = (0,)*c+(1,)*(a-c)+(2,)*d+(3,)*(b-d)
            yield x+tuple(i^1 for i in x)


def component_count(w, p):
    labels = list(range(4))
    for i in I:
        a, b = labels[w[i]], labels[w[6+p[i]]]
        labels = [a if j == b else j for j in labels]
    return len(set(labels))


def cycles(p, q):
    seen = set()
    for i in I:
        if i not in seen:
            part = []
            while i not in seen:
                seen.add(i)
                part.extend((i, 6+p[i]))
                i = q.index(p[i])
            yield part


def pair_rank(w, p, q):
    alt = [[sum((1 if i < 6 else -1) for i in C if w[i] == j) for j in range(4)]
           for C in cycles(p, q)]
    return 12-len(alt)-4+len(reduce_rows(alt, 10007)[0])


def screen(count):
    for w in words():
        opts = {}
        for p in perms:
            if p == I or any(w[i] == w[p[i]+6] for i in I):
                continue
            a = 6-component_count(w, p)
            # Necessary rank if no mixed order and a2=a3=a.
            first_rank = pair_rank(w, I, p)
            count['first', a, first_rank] += 1
            if first_rank == 6:
                opts[p] = a
        for p, q in combinations(opts, 2):
            if opts[p] != opts[q]:
                continue
            seen = {0}
            for _ in I:
                seen.update({g[j] for j in seen for g in (p, q)})
            if len(seen) != 6:
                continue
            last_rank = pair_rank(w, p, q)
            count['last', opts[p], last_rank] += 1
            if last_rank != 2+opts[p]:
                continue
            yield w, (I, p, q)


def main():
    print('orientation choices', len(list(words())), flush=True)
    count = Counter()
    missing = list(screen(count))
    print('pair type, single rank, combined rank, count')
    for key, size in sorted(count.items()):
        print(*key, size)
    print('unresolved', len(missing))
    assert not missing and count['last', 4, 8] == 264


if __name__ == '__main__':
    main()
