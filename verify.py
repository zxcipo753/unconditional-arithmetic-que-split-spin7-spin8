#!/usr/bin/env python3
"""Finite exact regression tests for the orthogonal arguments. No external files."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mul(c, x):
    return tuple(c*a for a in x)


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def roots(n, kind):
    e = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    r = [plus(e[i], mul(t, e[j])) for i, j in combinations(range(n), 2)
         for t in (-1, 1)]
    simple = [plus(e[i], mul(-1, e[i+1])) for i in range(n-1)]
    if kind == 'B':
        r.extend(e)
        simple.append(e[-1])
    else:
        simple.append(plus(e[-2], e[-1]))
    return r, simple


def positive_height_checks():
    comparisons = 0
    for kind in ['B', 'D']:
        for n in range(3 if kind == 'B' else 4, 14):
            m = 2*n + (kind == 'B')
            r, simple = roots(n, kind)
            twice_rho = tuple(map(sum, zip(*r)))
            check(twice_rho == tuple(m-2*i for i in range(1, n+1)), 'rho')
            for k in range(1, n+1):
                v = (1,)*k + (0,)*(n-k)
                check(dot(twice_rho, v) == k*(m-k-1), 'column')
                check(sum(dot(v, a) for a in r if dot(v, a) > 0)
                      == k*(m-2*k) + k*(k-1), 'radical dimension')
            dual = lambda a: mul(2//dot(a, a), a)
            for a in r:
                if dot(twice_rho, dual(a)) != 4:
                    continue
                i, j = next((i, j) for i, j in combinations(range(n), 2)
                            if plus(dual(simple[i]), dual(simple[j])) == dual(a))
                check(plus(simple[i], simple[j]) in r, 'adjacent root')
                missing = j if kind == 'B' and j == n-1 else i
                v = (-2,)*(missing+1) + (0,)*(n-1-missing)
                check(sum(v) % 2 == 0 and dot(v, plus(simple[i], simple[j])) == -2,
                      'shifted wall')
                check([dot(v, x) for x in simple] ==
                      [-2*int(i == missing) for i in range(n)], 'fundamental ray')
                comparisons += 1
    print('Root data and integral height-two tests', comparisons)


def small_orbits():
    counts = []
    for kind, n in [('B', 3), ('D', 4)]:
        for k in range(1, n+1):
            if kind == 'D' and k == 3:
                continue
            v = (1,)*k + (0,)*(n-k)
            signs = [x for x in product((-1, 1), repeat=n)
                     if kind == 'B' or prod(x) == 1]
            orbit = {tuple(s*t for s, t in zip(x, w))
                     for x in signs for w in permutations(v)}
            size = comb(n, k)*2**k//(2 if kind == 'D' and k == n else 1)
            check(len(orbit) == size, 'distinct orbit')
            check({mul(-1, x) for x in orbit} == orbit, 'inverse orbit')
            counts.append(size)
    # A signed Hadamard matrix interchanges the outer coroot rays in D4.
    matrix = [(1,1,1,1), (1,1,-1,-1), (1,-1,1,-1), (1,-1,-1,1)]
    def transform(x):
        return tuple(F(dot(x, row), 2) for row in matrix)
    r, simple = roots(4, 'D')
    check(set(map(transform, simple)) == set(simple), 'pinned automorphism')
    check(transform((1,1,0,0)) == (1,1,0,0), 'central node')
    for x in product(range(-2, 3), repeat=4):
        check(transform(transform(x)) == x, 'involution')
        if sum(x) % 2 == 0:
            check(all(y.denominator == 1 for y in transform(x)) and
                  sum(transform(x)) % 2 == 0, 'Spin parity')
        if len(set(map(abs, x))) == 1 and x[0]:
            z = x[:-1]+(-x[-1],)
            check(any(set(map(abs, transform(a))) == {0, 2*abs(x[0])}
                      for a in [x, z]), 'triality model escapes GL4')
    print('Column orbit lengths and triality', counts)


def elementary(y, j):
    return sum(prod(a) for a in combinations(y, j))


def spin_characters():
    # Laurent characters in square roots. Compare monomial multiplicities exactly.
    zero = (0,)*4
    y = [[tuple(2*t*int(i == j) for j in range(4)) for t in (1, -1)]
         for i in range(4)]
    def elem(j):
        return Counter(tuple(map(sum, zip(*a))) for block in combinations(y, j)
                       for a in product(*block))
    def tensor(x, y):
        return Counter(plus(a, b) for a in x for b in y)
    def cscale(c, a):
        return Counter({k: c*v for k, v in a.items()})
    b, c = ([x for x in product((-1, 1), repeat=4) if prod(x) == s] for s in (1, -1))
    check(tensor(b, c) == elem(3) + cscale(4, elem(1)), 'opposite spin')
    check(tensor(b, b)+tensor(c, c) ==
          elem(4)+cscale(4, elem(2))+Counter({zero: 16}), 'spin squares')
    print('D4 half-spin character products, exact monomial counts OK')


def det(a):
    r = len(a)
    if r == 0:
        return 1
    return sum((-1)**i*t*det([row[:i]+row[i+1:] for row in a[1:]])
               for i, t in enumerate(a[0]) if t)


def eliminations():
    # Verify the resultant constant by the six Sylvester rows.
    rows = []
    for poly, shifts in [([0, 0, -1], 4), ([1, 0, 2, 0, 1], 2)]:
        for j in range(shifts):
            rows.append([0]*j+poly+[0]*(6-j-len(poly)))
    check(det(rows) == 1, 'Sylvester at zero')
    tests = 0
    for z, d, h, B in product(range(-3, 4), repeat=4):
        a, b = z*(1-B**2), B**2*z**2-d*(1+B**2)-B*h
        check(det([[b, -a*d], [a, b+a*z]]) == b*b+a*z*b+a*a*d,
              'quadratic norm')
        if B == 0:
            check(b*b+a*z*b+a*a*d == d*d, 'B3 constant')
        tests += 1
    for a, b, c, e in product((F(1, 2), F(-1, 3), F(1), F(2), F(-3)), repeat=4):
        y = [x+1/x for x in (a, b, c, e)]
        z, d, h, l = (elementary(y, i) for i in range(1, 5))
        B, P = 1/(a*b), 1/a+1/b
        S, T = (1+B)*P, (1-B)**2+P*P
        x, Y = y[2]+y[3], y[2]*y[3]
        check((B*z, B*d, B*h, B*l) == (S+B*x, T+S*x+B*Y, T*x+S*Y, T*Y),
              'two-plane equations')
        check(z*(B*T-S*S)+d*B*S-h*B*B == 2*S*T - S**3/B,
              'two-plane first eliminated error')
        check(z*T*T-h*B*T+l*B*S == (z-x)*T*T, 'second eliminated error')
        tests += 1
    # Linear combination after removing x and Y.
    for B, P, z, d, h, y in product(range(-2, 3), repeat=6):
        S, T = (1+B)*P, (1-B)**2+P*P
        a, b = B*d-S*z-B*y, B*h-T*z-S*y
        check(S*a-B*b == (B*T-S*S)*z+d*B*S-h*B*B, 'formal elimination')
    for n, j in [(3, 1), (3, 2), (4, 1), (4, 2)]:
        for B in range(-3, 4):
            last, now = 0, 1
            for k in range(j+1, n+1):
                last, now = now, -(1+B*B)*now-k*B**(k-j)+(B*B)*last
            if B == 0:
                check(now == (-1)**(n-j), 'line recurrence constant')
    print('Eliminations and two-plane specializations', tests)


def q(v, p):
    return (sum(v[i]*v[i+1] for i in range(0, len(v)-1, 2))
            + (v[-1]**2 if len(v) % 2 else 0)) % p


def polar(x, y, p):
    return (q(plus(x, y), p)-q(x, p)-q(y, p)) % p


def lines(n, p):
    for first in range(n):
        for tail in product(range(p), repeat=n-first-1):
            yield (0,)*first+(1,)+tail


def incidence():
    for p, n in [(3, 5), (5, 5), (3, 6)]:
        iso = [x for x in lines(n, p) if q(x, p) == 0]
        masks = [sum(1 << j for j, y in enumerate(iso) if polar(x, y, p) == 0)
                 for x in iso]
        if n == 5:
            check(len(iso) == (p+1)*(p*p+1), 'Q4 size')
            check({bin(m).count("1") for m in masks} == {p*p+p+1}, 'Q4 degrees')
            check({bin(a & b).count("1") for a, b in combinations(masks, 2)}
                  == {p+1}, 'Q4 incidence')
        else:
            # Full Q5 perpendicularity has a larger eigenvalue away from constants.
            # Take the difference of two generator indicators.
            f = [int(x[1] == x[3] == x[5] == 0) -
                 int(x[0] == x[2] == x[4] == 0) for x in iso]
            check(any(f) and sum(f) == 0, 'Q5 difference')
            check([sum(((mask >> j) & 1)*v for j, v in enumerate(f)) for mask in masks]
                  == [p*p*v for v in f], 'Q5 eigenvalue')
        print('Quadratic line incidence', p, n, len(iso))
    for p in (3, 5, 7):
        v = list(lines(3, p))
        rows = [sum(1 << j for j, y in enumerate(v) if dot(x, y) % p == 0) for x in v]
        check({bin(r).count("1") for r in rows} == {p+1} and
              all(bin(a & b).count("1") == 1 for a, b in combinations(rows, 2)),
              'projective-plane comparison')
        # Reflection square, exponents grouped exactly, without complex arithmetic.
        for x, y in product(range(p), repeat=2):
            count = Counter(((i*y-j*x)*pow(2, -1, p)) % p
                            for i, j in product(range(p), repeat=2))
            check(count == (Counter({0: p*p}) if x == y == 0
                            else Counter({i: p for i in range(p)})), 'reflection')
        # Center rank 2 in dimension three, radical the last coordinate.
        check(sum(t[-1] == 0 for t in v) == p+1, 'alternating isotropic planes')
        check(len(list(lines(3, p))) == p*p+p+1, 'GL4 plane obstruction')


def rref(k, n, p):
    for pivots in combinations(range(n), k):
        free = [(i, j) for i in range(k) for j in range(pivots[i]+1, n)
                if j not in pivots]
        for entries in product(range(p), repeat=len(free)):
            rows = [[int(j == t) for j in range(n)] for t in pivots]
            for (i, j), a in zip(free, entries):
                rows[i][j] = a
            yield tuple(map(tuple, rows))


def flags():
    # Count all maximal isotropic subspaces of a split six-space at 3.
    p = 3
    planes = [a for a in rref(3, 6, p)
              if all(q(x, p) == 0 for x in a)
              and all(polar(x, y, p) == 0 for x, y in combinations(a, 2))]
    check(len(planes) == 2*(p+1)*(p*p+1), 'generators')
    def contained(v, a):
        return all(polar(v, x, p) == 0 for x in a)
    e = [(1, 0, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 0, 1, 0)]
    counts = [sum(all(contained(v, a) for v in e[:i]) for a in planes)
              for i in range(1, 4)]
    check(counts == [2*(p+1), 2, 1], 'extensions')
    # Rank-one image. The quotient by it has split rank two.
    selected = [a for a in planes if contained(e[0], a)]
    def preserves(a, op):
        return all(contained(op(x), a) for x in a)
    def proj2(x):
        return (0, 0, x[2], x[3], 0, 0)
    def proj1(x):
        t = (x[2]+x[3])*pow(2, -1, p) % p
        return (0, 0, t, t, 0, 0)
    check(sum(preserves(a, proj2) for a in selected) == 4, '2+2')
    check(sum(preserves(a, proj1) for a in selected) == 0, '1+3')
    print('D4 maximal singular spaces and extension counts', len(planes), counts)


def extension_blocks():
    # Columns at the last parabolic. Enumerate the allowed extension planes
    # in the annihilator of the primitive covector(s), not all planes of F_p^n.
    # In type D the two rows give a primitive alternating frequency.
    tests = 0
    for p in (3, 5, 7):
        for n, d in [(3, 1), (4, 1), (4, 2), (5, 2)]:
            c = sum(1 for _ in rref(2, n-d, p))
            value = F(c*p**d, p**(n-2))
            expected = 1 if n-d == 2 else p+1+F(1, p)
            check(value == expected, 'primitive GL second column')
            if p == 3:
                rows = [tuple(int(i == j) for i in range(n)) for j in range(d)]
                accepted = 0
                for v in rref(2, n, p):
                    in_kernel = all(dot(x, r) % p == 0 for r in rows for x in v)
                    if d == 2:
                        # Pairing u wedge v against a plane and the entire lattice.
                        against_radical = all(
                            (x[0]*int(j == 1)-x[1]*int(j == 0)) % p == 0
                            for x in v for j in range(n))
                        check(against_radical == in_kernel, 'skew digit condition')
                    accepted += in_kernel
                check(accepted == c, 'direct extension count')
            tests += 1
    print('Primitive GL2-column blocks, B3/B4/D4/D5', tests)


def neutral_costs():
    # Enumerate every signed torus placement, including negative GL entries.
    placements = 0
    for kind, n in [('B', 3), ('D', 4)]:
        m = 2*n+(kind == 'B')
        positive, _ = roots(n, kind)
        for k in range(1, n+1):
            omega = (1,)*k+(0,)*(n-k)
            for a in product((-1, 0, 1), repeat=n):
                l = sum(abs(x) for x in a)
                bare = sum(abs(dot(x, a)) for x in positive if dot(x, omega))
                levi = sum(abs(dot(x, a)) for x in positive if not dot(x, omega))
                check(bare+levi == l*(m-1-l), 'relative column normalization')
                u = a[:k].count(0)
                w = m-2*k-2*sum(abs(t) for t in a[k:])
                for d in range(1+min(u, w//2)):
                    # Free skew entries touching the horizontal image.
                    for e in range(0, u-d+1, 2):
                        extra = 2*d+e
                        if not extra:
                            continue
                        j = l+extra
                        check(j <= n, 'neutral rank')
                        twice_dim = (2*d*(w-d)-d*(d+1)+2*u*d
                                     +d*(2*u-d-1)+e*(2*(u-d)-e-1))
                        remaining = j*(m-1-j)-l*(m-1-l)-twice_dim
                        check(remaining == (w-2*d)*e, 'neutral exponent')
                placements += 1
    print('Bare and neutral exponents', placements)


def gap_tests():
    # Powers of the positive height from the three outer nodes.
    for a, b, c, d in product(range(9), repeat=4):
        t = F(2*a+b+c+2*d, 2)
        if t and 20*a <= t and 10*d <= t:
            check(t+F(max(b, c)-a, 2) >= F(5, 4)*t, 'outer gain')
    # Primitive coefficient separation in the two sign extensions.
    for x in product(range(-3, 4), repeat=3):
        # Build the product Q(B)Q(-B) with constant 1 exactly.
        coefficients = [1]
        for v in x:
            coefficients = [a-v*b for a, b in
                            zip(coefficients+[0], [0]+coefficients)]
        signed = [sum(a*b*(-1)**j
                      for i, a in enumerate(coefficients)
                      for j, b in enumerate(coefficients) if i+j == k)
                  for k in range(7)]
        check(signed[0] == 1 and not any(signed[1::2]), 'square descent')
    print('Outer gap and sign descent tests OK')


def return_counts():
    count = 0
    for n in range(3, 17):
        for odd in (1, 0):
            if n < 4 and not odd:
                continue
            m = 2*n+odd
            for a in range(1, n+1):
                for u in range(1, 10):
                    for v in range(u+1):
                        cap = (m-2)*u+(m-4)*v
                        coeff = min(a-1, n-2+odd)
                        check(2*coeff*(u+v) <= cap-(v == 0), 'GL coefficient')
                        if a < n:
                            check(2*((a-1)*u+(m-2*a-2)*v) <= cap, 'mixed')
                        count += 1
    for p in (3, 5):
        nil = [(x, y, z) for x, y, z in product(range(p), repeat=3)
               if (x*x+y*z) % p == 0]
        for a, b in product(nil, repeat=2):
            if tuple((s+t) % p for s, t in zip(a, b)) not in nil:
                continue
            check(any(all((x*v+y*w) % p == (z*v-x*w) % p == 0
                          for x, y, z in (a, b)) for v, w in lines(2, p)),
                  'two-by-two nilpotent pencils')
    print('Two-length exponent bounds', count)


def shifted_checks():
    for levels in product(range(4), repeat=4):
        for weights in product((1, 2, 4), repeat=3):
            w = (1,)+weights
            b = [sum(t >= i for t in levels) for i in range(4)]
            j = max(range(4), key=lambda t: w[t]*b[t])
            check(b[j] > 0 and (not j or w[j] > 1), 'real vote')
            for i in range(4):
                for t in levels:
                    if t >= j:
                        bnew = b[i]+int(t < i)
                        check(w[i]*bnew <= 2*w[j]*b[j], 'preimage')
                # q^sigma=3/2 and true weights include the positive power.
                power = F(3, 2)
                ratio = (F(w[i])/power**i)/(F(w[j])/power**j)
                check(ratio*power**(i-j) == F(w[i], w[j]), 'sign')
    for p in (3, 5, 7, 11, 101):
        rho = F(1, p**3)
        check(sum((1-rho*rho)*rho**(2*i) for i in range(10)) ==
              1-rho**20, 'geometric shift')
        check(1-p*rho/(1-rho) > F(3, 4), 'boundary')
    print('Weighted shift, sparse boundary and preimages OK')


if __name__ == '__main__':
    positive_height_checks()
    small_orbits()
    spin_characters()
    eliminations()
    incidence()
    flags()
    return_counts()
    extension_blocks()
    neutral_costs()
    gap_tests()
    shifted_checks()
    print('PASS — finite algebra and counts only')
