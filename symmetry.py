"""Independent orbit count and exact projective checks using the Python standard library."""
from collections import Counter
from itertools import permutations
from math import factorial, gcd, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

# A five-component vector denotes sum a_i w^i with w^5=1.
# Two vectors are equal at a primitive fifth root iff their difference is constant.
zero = (0,) * 5


def w(n):
    return tuple(int(k == n % 5) for k in range(5))


def times(a, b):
    return tuple(sum(a[i] * b[(j - i) % 5] for i in range(5)) for j in range(5))


def equal(a, b):
    return len(set(x - y for x, y in zip(a, b))) == 1


def ray(m, j):
    if m == 5:  # Here the computational basis comes last.
        return [w(0) if x == j else zero for x in range(5)]
    return [w(m*x*x + j*x) for x in range(5)]


def transform(g, v):
    if g == 'X':
        return v[-1:] + v[:-1]
    if g in 'ZC':
        return [times(t, w(i if g == 'Z' else i*i)) for i, t in enumerate(v)]
    if g == 'D':
        return [v[(3*i) % 5] for i in range(5)]
    if g == 'K':
        return [(x[0],) + x[:0:-1] for x in v]
    assert g == 'F'
    return [tuple(map(sum, zip(*(times(w(i*j), t) for i, t in enumerate(v)))))
            for j in range(5)]


def same_line(a, b):
    i = next(i for i, x in enumerate(a) if not equal(x, zero))
    return not equal(b[i], zero) and all(equal(times(x, b[i]), times(y, a[i]))
                                         for x, y in zip(a, b))


def generators():
    rays = [ray(*divmod(i, 5)) for i in range(30)]
    for g in 'XZCDKF':
        image = []
        for v in rays:
            a = transform(g, v)
            target, = [i for i, b in enumerate(rays) if same_line(a, b)]
            image.append(target)
        assert sorted(image) == list(range(30))
        yield tuple(image)


def closure(gen):
    start = tuple(range(30))
    seen = {start}
    todo = [start]
    while todo:
        g = todo.pop()
        for h in gen:
            p = tuple(h[i] for i in g)
            if p not in seen:
                seen.add(p)
                todo.append(p)
    return seen


def cycle_type(p):
    unseen = set(range(len(p)))
    lengths = []
    while unseen:
        j = i = min(unseen)
        length = 0
        while True:
            unseen.remove(i)
            i = p[i]
            length += 1
            if i == j:
                break
        lengths.append(length)
    return tuple(sorted(lengths))


def signature(g):
    todo = set(range(6))
    result = []
    while todo:
        start = min(todo)
        v = tuple(range(5*start, 5*start + 5))
        n = 0
        while True:
            todo.remove(v[0] // 5)
            v = tuple(g[i] for i in v)
            assert len({i // 5 for i in v}) == 1
            n += 1
            if v[0] // 5 == start:
                break
        result.append((n, cycle_type([i % 5 for i in v])))
    return tuple(sorted(result))


def centralizer(t):
    return prod(k**m * factorial(m) for k, m in Counter(t).items())


def power(t, n):
    return tuple(sorted(a // gcd(a, n) for a in t for _ in range(gcd(a, n))))


def fixed(sig):
    total = 0
    for p in permutations(range(5)):
        t = cycle_type(p)
        if all(power(t, n) == c for n, c in sig):
            total += prod(centralizer(c) for _, c in sig)
    assert total % 120 == 0
    return total // 120


if __name__ == '__main__':
    group = closure(list(generators()))
    classes = Counter(signature(g) for g in group)
    total = sum(size * fixed(sig) for sig, size in classes.items())
    print('exact ray actions', 6 * 30, 'group', len(group))
    print('fixed-point sum', total, 'orbits', total // len(group))
    assert len(group) == 6000 and total == 6000 * 4147602
