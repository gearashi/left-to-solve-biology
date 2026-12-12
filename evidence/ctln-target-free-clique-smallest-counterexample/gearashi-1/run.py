"""Exact CTLN exclusions and witnesses. Python standard library only."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb
import json


def check(condition, info):
    if not condition:
        raise ArithmeticError(info)


def cores(m, limit):
    """Rows of size >=2 first, then singleton rows in breadth-first order."""
    for r in range(1, min(m, limit - m) + 1):
        for tail in combinations_with_replacement(range(m - 1), m - r):
            if any(j >= i for i, j in enumerate(tail, r)):
                continue
            forest = tuple((j,) for j in tail)
            for sizes in combinations_with_replacement(range(2, m), r):
                if sum(sizes) + m - r > limit:
                    continue
                choices = [tuple(combinations([j for j in range(m) if j != i], d))
                           for i, d in enumerate(reversed(sizes))]
                for head in product(*choices):
                    yield head + forest


def possible(rows):
    # If i misses k and every input missing at k, row i strictly dominates k.
    bits = [sum(1 << j for j in r) for r in rows]
    for i, row in enumerate(rows):
        if len(row) == 1:
            break
        for k in row:
            if (bits[k] & ~bits[i]) == 0:
                return False
    used = set(j for row in rows for j in row)
    large = {row[0] for i, row in enumerate(rows) if len(row) == 1 and i in used}
    return all(sum(j in large for j in row) <= 1 for row in rows if len(row) > 1)


def walks(rows):
    """Traces of N^1,...,N^m and row sums of N^0,...,N^(m-1)."""
    m = len(rows)
    # A row of N^k is stored in base 2^40, least significant column first.
    # Even the row sum is at most 9^10, so no carries or modular wrap.
    powers = [1 << (40*i) for i in range(m)]
    mask = (1 << 40)-1
    traces, sums = [], []
    for k in range(m):
        sums.append([p % mask for p in powers])
        powers = [powers[r[0]] if len(r) == 1 else
                  powers[r[0]] + powers[r[1]] if len(r) == 2 else
                  sum(powers[j] for j in r) for r in rows]
        traces.append(sum((p >> (40*i)) & mask for i, p in enumerate(powers)))
    return tuple(traces), tuple(sorted(zip(*sums)))


def data(traces, walks_by_vertex):
    """det(I+tN) and adj(I+tN)1, ascending in t."""
    m = len(traces)
    a = [1]
    for k in range(1, m+1):
        value = sum((-1)**j * traces[j] * a[k-1-j] for j in range(k))
        ak, rem = divmod(value, k)
        check(rem == 0, traces)
        a.append(ak)
    v = [tuple(sum((-1)**j * row[j] * a[k-j] for j in range(k+1))
               for k in range(m)) for row in walks_by_vertex]
    return tuple(a), tuple(v)


def shift(p, x):
    """Coefficients of p(x+u), ascending."""
    q = list(p)
    for i in range(1, len(q)):
        for j in range(len(q) - 1, i - 1, -1):
            q[j-1] += x * q[j]
    return q


def pencil(a, v, d):
    """The residual characteristic polynomial, affine in b and c=b*K."""
    h = tuple(map(sum, zip(*v)))
    # In y=z+1 use y*A(y)+b*y*H(y)+c*A(y), stripping common powers of y.
    triples = [(ak*d**k, h[k-1]*d**(k-1) if 0 < k <= len(h) else 0,
                a[k-1]*d**(k-1) if k else 0)
               for k, ak in enumerate(a + (0,))]
    while triples[-1] == (0, 0, 0):
        triples.pop()
    return tuple(zip(*(shift(t[::-1], 1)[::-1] for t in zip(*triples))))


def addto(dst, src, f, di=0, dj=0):
    if f:
        for (i, j), a in src.items():
            k = i+di, j+dj
            dst[k] = dst.get(k, 0) + f*a


def hurwitz(p):
    """Leading minors of [p_(2*j+1-i)], represented as sparse polynomials."""
    @lru_cache(None)
    def det(rows):
        if not rows:
            return {(0, 0): 1}
        result = {}
        col = len(rows)-1
        for pos, i in enumerate(rows):
            ix = 2*col + 1 - i
            if 0 <= ix < len(p):
                sub = det(rows[:pos] + rows[pos+1:])
                a, b, c = p[ix]
                sign = (-1)**(pos+col)
                addto(result, sub, sign*a)
                addto(result, sub, sign*b, 1)
                addto(result, sub, sign*c, 0, 1)
        return {k: v for k, v in result.items() if v}

    for k in range(2, len(p)-1):
        yield det(tuple(range(k)))


def impossible(ray, depth=8):
    """Exclude (0,infinity) using two maps. Fail closed at the depth limit."""
    if any(max(p) <= 0 for p in ray):
        return True
    if not depth or all(sum(p) > 0 for p in ray):
        return False
    return (impossible([shift(p, 1) for p in ray], depth-1) and
            impossible([shift(p[::-1], 1) for p in ray], depth-1))


def exclude(pencil_rows):
    # c=b*K. For each polynomial collect [b^i] as an ascending polynomial in K.
    def tests():
        for a, b, c in pencil_rows:
            yield {(0, 0): a, (1, 0): b, (0, 1): c}
        yield from hurwitz(pencil_rows)

    by_b = []
    for poly in tests():
        if not any(v > 0 for v in poly.values()):
            return "direct"
        if any(v < 0 for v in poly.values()):
            degree = max(i+j for i,j in poly)
            by_b.append([[poly.get((i-j, j), 0) for j in range(i+1)]
                         for i in range(degree+1)])

    # For K>=25 some necessary polynomial is nonpositive over the whole quadrant.
    check(any(all(max(shift(r, 25)) <= 0 for r in h) for h in by_b), pencil_rows)
    for k in range(25):
        ray = [[sum(a*k**j for j, a in enumerate(r)) for r in h] for h in by_b]
        check(impossible(ray), (k, pencil_rows))
    return "split"


def lower_bound():
    total = Counter()
    for m in range(2, 11):
        count = Counter()
        seen = set()
        checked = set()
        for rows in cores(m, 10):
            count["generated"] += 1
            if not possible(rows):
                continue
            count["structural"] += 1
            key = walks(rows)
            if key in seen:
                continue
            seen.add(key)
            a, v = data(*key)
            if any(max(shift(p, 2)) <= 0 for p in (a,) + v):
                continue
            p = pencil(a, v, 2)
            if p in checked:
                continue
            checked.add(p)
            count[exclude(p)] += 1
        print("core", m, dict(count), flush=True)
        total.update(count)
    print("total", dict(total))
    check(total["generated"] == 867224 and total["structural"] == 409498, total)
    # For stable supports e < n*(n-1)/2. We have just proved e >= 11.
    return next(n for n in range(2, 12) if comb(n, 2) > 10)


def determinant(a):
    """Fraction-free elimination, with row pivoting."""
    a = [list(r) for r in a]
    n = len(a)
    sign = prev = 1
    for k in range(n-1):
        if not a[k][k]:
            i = next((i for i in range(k+1, n) if a[i][k]), None)
            if i is None:
                return 0
            a[k], a[i] = a[i], a[k]
            sign *= -1
        for i in range(k+1, n):
            for j in range(k+1, n):
                val = a[i][j]*a[k][k] - a[i][k]*a[k][j]
                a[i][j], rem = divmod(val, prev)
                check(rem == 0, "non-exact elimination")
        prev = a[k][k]
    return sign*a[-1][-1]


def witness(masks, scale, e, d):
    # Drive 1, epsilon=e/scale and delta=d/scale, support = all vertices.
    n = len(masks)
    check(e > 0 and d > 0 and e*(scale+d) < d*scale, "illegal")
    check(any(masks) and all(0 <= r < 2**n and not (r >> i & 1)
                            for i, r in enumerate(masks)), "graph")
    a = [[scale if i == j else scale+d if row >> j & 1 else scale-e
          for j in range(n)] for i, row in enumerate(masks)]
    p = [1]
    for k in range(1, n+1):
        coeff = 0
        for subset in combinations(range(n), k):
            sub = [[a[i][j] for j in subset] for i in subset]
            det = determinant(sub)
            coeff += det
            nums = [determinant([r[:j] + [scale] + r[j+1:] for r in sub])
                    for j in range(k)]
            check(det and all(nums), ("degenerate", subset))
            if k == n:
                x = [Fraction(v, det) for v in nums]
                check(min(x) > 0, x)
                check(all(sum(t*y for t, y in zip(r, x)) == scale for r in a), x)
        p.append(coeff)
    h = [[p[k] if 0 <= (k := 2*j+1-i) <= n else 0 for j in range(n)]
         for i in range(n)]
    minors = [determinant([r[:j] for r in h[:j]]) for j in range(1, n+1)]
    check(min(minors) > 0, minors)
    print("n =", n, "missing =", sum(r.bit_count() for r in masks),
          "x =", list(map(str, x)))
    print("scaled characteristic coefficients", p)
    print("Hurwitz determinants", minors)
    return n


def main():
    # Geneson topology and legal weights from #252. Standard witness from #54.
    small = (8, 8, 24, 48, 33, 22)
    upper = witness(small, 615, 15, 16)
    check(sum(r.bit_count() for r in small) == 11, small)
    witness((160, 24, 290, 128, 320, 130, 10, 272, 10), 4, 1, 2)
    lower = lower_bound()
    check(lower == upper, (lower, upper))
    print(json.dumps({"interval": [str(lower), str(upper)]}))


if __name__ == "__main__":
    main()
