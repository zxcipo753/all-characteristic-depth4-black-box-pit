#!/usr/bin/env python3
"""Exact finite checks for fixed coordinates and moving affine sections.

Run with assertions enabled. All computations use the standard library.
In the sparse polynomial routines p = 0 denotes the rational field.
The two suites reset their random streams to make each reproducible alone.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from random import Random

rng = Random(8123501)
p = 0  # 0 means the rationals, otherwise a prime


def scalar(x):
    return x % p if p else Fraction(x)


def inverse(x):
    return pow(int(x), -1, p) if p else 1 / Fraction(x)


def add_entry(d, k, c):
    t = d.get(k, 0) + c
    if p:
        t %= p
    if t:
        d[k] = t
    else:
        d.pop(k, None)


class Poly:
    """Sparse polynomials. A monomial is a sorted tuple of variable names."""

    def __init__(self, x=0):
        if isinstance(x, dict):
            self.d = x
        elif isinstance(x, str):
            self.d = {(x,): scalar(1)}
        elif isinstance(x, Poly):
            self.d = x.d
        else:
            a = scalar(x)
            self.d = {(): a} if a else {}

    def __bool__(self):
        return bool(self.d)

    def __eq__(self, other):
        return self.d == Poly(other).d

    def __neg__(self):
        return Poly({k: scalar(-c) for k, c in self.d.items()})

    def __add__(self, other):
        d = self.d.copy()
        for k, c in Poly(other).d.items():
            add_entry(d, k, c)
        return Poly(d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for m, a in self.d.items():
            for t, b in Poly(other).d.items():
                add_entry(d, tuple(sorted(m + t)), a * b)
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        x, answer = self, Poly(1)
        while n:
            if n & 1:
                answer = answer * x
            n //= 2
            if n:
                x = x * x
        return answer

    def sub(self, values):
        out = {}
        for m, a in self.d.items():
            rem = tuple(i for i in m if i not in values)
            part = Poly({rem: a})
            for i in m:
                if i in values:
                    part = part * values[i]
            for t, c in part.d.items():
                add_entry(out, t, c)
        return Poly(out)

    def diff(self, z):
        out = {}
        for m, a in self.d.items():
            if z in m:
                j = m.index(z)
                add_entry(out, m[:j] + m[j + 1 :], a * m.count(z))
        return Poly(out)

    def degree(self, names):
        return max((sum(z in names for z in m) for m in self.d), default=-1)


def var(names):
    return tuple(Poly(c) for c in names)


def mon(m):
    return Poly({tuple(sorted(m)): scalar(1)})


def monomials(names, deg):
    return [a for i in range(deg + 1) for a in combinations_with_replacement(names, i)]


def det(a):
    """Determinant over a commutative ring, by subsets of used columns."""
    states = {0: Poly(1)}
    for row in a:
        nxt = {}
        for mask, v in states.items():
            for j, q in enumerate(row):
                if q and not (mask >> j) & 1:
                    step = q * v
                    if bin(mask >> (j + 1)).count("1") % 2:
                        step = -step
                    m = mask | (1 << j)
                    nxt[m] = nxt.get(m, Poly()) + step
        states = nxt
    return states.get((1 << len(a)) - 1, Poly())


def eliminate(rows, cols):
    """Gauss-Jordan on the first cols columns, retaining extra RHSs."""
    a = [list(map(scalar, row)) for row in rows]
    r = 0
    for j in range(cols):
        q = next((i for i in range(r, len(a)) if a[i][j]), None)
        if q is None:
            continue
        a[r], a[q] = a[q], a[r]
        inv = inverse(a[r][j])
        a[r] = [scalar(v * inv) for v in a[r]]
        for i, row in enumerate(a):
            if i != r and row[j]:
                c = row[j]
                a[i] = [scalar(v - c * w) for v, w in zip(row, a[r])]
        r += 1
        if r == len(a):
            break
    return r, a


def rank_polys(items):
    """Ground-field rank, treating every indeterminate as a variable."""
    mons = sorted(set().union(*(q.d.keys() for q in items)))
    return eliminate([[q.d.get(t, 0) for t in mons] for q in items], len(mons))[0]


def check_joint_values():
    """Evaluate joint counts directly after collecting all monomials, even modulo p."""
    global p
    count = 0
    for p in [0, 2, 3, 5]:
        Z, S, t = var("ZSt")
        for trial in range(16):
            size, s = rng.randrange(1, 6), rng.randrange(1, 4)
            Y = var("ABC"[:s])
            rows = [
                [
                    S ** rng.randrange(3) * t ** rng.randrange(3) * (1 + t * rng.randrange(4))
                    for _ in Y
                ]
                for _ in range(size)
            ]
            if trial % 3 == 0:
                rows[-1] = rows[0]
            if trial in (1, 2):
                Y, s = var("AB"), 2
                rows = (
                    [[Poly(1), Poly(1)], [t, t]] if trial == 1 else [[Poly(1), t], [t, Poly(1)]]
                )
            if trial == 3:
                rows = [rows[0]] * (p or 3)
            vals = [
                tuple(min((-m.count("S"), m.count("t")) for m in f.d) for f in row)
                for row in rows
            ]
            N = prod((Z + sum(a * b for a, b in zip(Y, row)) for row in rows), start=Poly(1))
            weights = coefficient_values(N, "ZABC", lambda m: (-m.count("S"), m.count("t")))
            grid = [sorted({row[i] for row in vals} | {(0, 4)}) for i in range(s)]
            for b in product(*grid):
                expected = sum(all(q >= h for q, h in zip(w, b)) for w in vals)
                assert orthant(weights, b) == expected
                count += 1
    print("Joint valuation upper-orthant counts:", count)


def coefficient_values(N, variables, value):
    result = {}
    for m in N.d:
        key = tuple(m.count(z) for z in variables)
        weight = value(m)
        result[key] = min(weight, result.get(key, weight))
    return result


def orthant(table, thresholds):
    def score(item):
        exps, val = item
        w = tuple(
            v - sum(e * h[j] for e, h in zip(exps[1:], thresholds)) for j, v in enumerate(val)
        )
        return w, -exps[0]

    return -min(map(score, table.items()))[1]


def exact_count(table, target):
    # Lexicographic final infinitesimal changes >= to >, then inclusion-exclusion.
    t = {m: v + (0,) for m, v in table.items()}
    return sum(
        (-1) ** sum(mask) * orthant(t, [w + (e,) for w, e in zip(target, mask)])
        for mask in product(range(2), repeat=len(target))
    )


def norm(matrices, names):
    N = len(matrices[0])
    Z = Poly("Z")
    Y = var(names)
    assert len(Y) == len(matrices)
    return det(
        [
            [
                (Z if i == j else Poly()) + sum(y * m[i][j] for y, m in zip(Y, matrices))
                for j in range(N)
            ]
            for i in range(N)
        ]
    )


def multiplication_table(r, delta, P, H, rewrite):
    # rewrite(P_j x^b) returns its expression in H and x^c.
    names = "xyz"[:r]
    basis = [
        tuple(c for c, e in zip(names, idx) for _ in range(e))
        for idx in product(range(delta), repeat=r)
    ]
    lookup = {b: j for j, b in enumerate(basis)}
    matrices = []
    back = dict(zip("IJK", H))
    for q in P:
        a = [[Poly() for _ in basis] for _ in basis]
        for j, b in enumerate(basis):
            original = q * mon(b)
            red = rewrite(original)
            assert red.sub(back) == original
            for m, v in red.d.items():
                c = tuple(x for x in m if x in names)
                w = tuple(x for x in m if x not in names)
                assert sum(x in "uv" for x in w) + delta * sum(
                    x in "IJK" for x in w
                ) <= delta + len(b) - len(c)
                i = lookup[c]
                a[i][j] = a[i][j] + Poly({w: v})
        matrices.append(a)
    return matrices


def check_symbolic_norm():
    """Full indeterminate S, two parameters and two free variables."""
    global p
    for p in [0, 2, 3, 17]:
        x, y, u, v, I, J, S, t, Z, A, B, C = var("xyuvIJStZABC")
        h = (x + u**2, y + v**2)
        H = (x**2 + S * h[0], y**2 + S * h[1])
        P = [*h, x * y + u * v]
        rules = {"x": I - S * h[0], "y": J - S * h[1]}

        @lru_cache(None)
        def reduce_monomial(m):
            for z, q in rules.items():
                if m.count(z) >= 2:
                    rest = list(m)
                    rest.remove(z)
                    rest.remove(z)
                    return sum(
                        (
                            c * reduce_monomial(tuple(sorted(tuple(rest) + b)))
                            for b, c in q.d.items()
                        ),
                        Poly(),
                    )
            return mon(m)

        def rewrite(poly):
            return sum((c * reduce_monomial(m) for m, c in poly.d.items()), Poly())

        matrices = multiplication_table(2, 2, P, H, rewrite)
        N = norm(matrices, "ABC")
        assert N.degree("uv") == 8
        # Verify the split determinant without computing eigenvectors.
        expected = Poly(1)
        for a, b in product([x, -S - x], [y, -S - y]):
            assert H[0].sub({"x": a}) == H[0] and H[1].sub({"y": b}) == H[1]
            expected *= Z + A * (a + u**2) + B * (b + v**2) + C * (a * b + u * v)
        assert N.sub({"I": H[0], "J": H[1]}) == expected

        def wt(m):
            return -sum(c in "SIJ" for c in m), m.count("I"), m.count("J")

        before = coefficient_values(N, "ZABC", wt)
        # The substitution preserves every parameter monomial of degree <= 8.
        sub = N.sub({"u": t, "v": t**9})
        assert len(sub.d) == len(N.d)
        assert before == coefficient_values(sub, "ZABC", wt)
        # v_0(x+u^2)=e1, v_0(y+v^2)=e2, v_0(xy+uv)=0.
        original = []
        for q in P:
            lifted = q.sub({"x": I - u**2, "y": J - v**2})
            original.append(min((0, m.count("I"), m.count("J")) for m in lifted.d))
        assert original == [(0, 1, 0), (0, 0, 1), (0, 0, 0)]
        assert exact_count(before, original) >= 1
        # Signed exponents and a repeated factor. The two values are a basis.
        exp = [(1, 0, -3), (0, 1, 2)]
        projected = [
            [sum(row[l] * original[l][j] for l in range(3)) for j in (1, 2)] for row in exp
        ]
        assert projected == [[1, 0], [0, 1]]
    print("Symbolic deformation, degree-8 norm, splitting and joint transfer: OK")


def check_mixed_tables():
    """Invert the change of basis over several fields, with mixed leading forms."""
    global p
    cases = 0
    for p in [0, 2, 3, 5, 17]:
        x, y, u, v, I, J, S, t = var("xyuvIJSt")
        for delta in (1, 2):
            mons = monomials("uvxy", delta + 2 * (delta - 1))
            # At S=1 choose the mixed top part via an invertible linear change
            # on the pure powers. For odd characteristics include xy as well.
            forms = (
                x**delta + y**delta + u * y ** (delta - 1) + v**delta,
                x**delta + 2 * y**delta + v * x ** (delta - 1) + u**delta,
            )
            if delta == 2 and p != 2:
                forms = forms[0] + x * y, forms[1] + x * y
            h = [forms[0] - x**delta, forms[1] - y**delta]
            P = h + [x ** (delta - 1) * v + u**delta + 1]
            for s in (0, 1):
                H = (x**delta + s * h[0], y**delta + s * h[1])

                def descriptor(m):
                    out = [z for z in m if z in "uv"]
                    for z, w in zip("xy", "IJ"):
                        high, low = divmod(m.count(z), delta)
                        out += [w] * high + [z] * low
                    return tuple(sorted(out))

                desc = [descriptor(m) for m in mons]
                basis = [mon(m).sub({"I": H[0], "J": H[1]}) for m in desc]
                size = len(mons)
                rows = [
                    [b.d.get(m, 0) for b in basis] + [int(i == j) for j in range(size)]
                    for i, m in enumerate(mons)
                ]
                rk, inv = eliminate(rows, size)
                assert rk == size

                def rewrite(q):
                    d = {}
                    for key, row in zip(desc, inv):
                        c = sum(q.d.get(m, 0) * v for m, v in zip(mons, row[size:]))
                        add_entry(d, key, c)
                    return Poly(d)

                a = multiplication_table(2, delta, P, H, rewrite)
                N = norm(a, "ABC")
                limit = delta**3
                assert N.degree("uv") <= limit
                assert N.degree("Z") == delta**2
                assert len(N.sub({"u": t, "v": t ** (limit + 1)}).d) == len(N.d)
                cases += 1
    print("Exact change-of-basis systems with mixed forms:", cases)


def check_inseparable():
    """H_i=(1+S)x_i^p. Work after embedding H_i back in the original field."""
    global p
    for p, r in [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (5, 1)]:
        X = var("xyz"[:r])
        D = p**r
        indices = list(product(range(p), repeat=r))
        mats = []
        for i in range(r):
            A = [[Poly() for _ in indices] for _ in indices]
            for j, b in enumerate(indices):
                c = list(b)
                c[i] = (c[i] + 1) % p
                A[indices.index(tuple(c))][j] = X[i] ** p if c[i] == 0 else Poly(1)
            mats.append(A)
        # A nontrivial multiplicity is tested even when the trace is zero.
        names = "ABC"[:r]
        N = norm(mats, names)
        linear = Poly("Z") + sum(y * x for y, x in zip(var(names), X))
        assert N == linear**D and len(N.d) == r + 1
        assert all(not (x**p).diff(z) for x in X for z in "xyz"[:r])
        assert rank_polys(
            [
                prod((x**p for x in [Poly(t) for t in m]), start=Poly(1))
                for m in monomials("xyz"[:r], 3)
            ]
        ) == comb(r + 3, 3)
    for p in (2, 3, 5):
        x, z = var("xz")
        for a in range(1, 4):
            q = p**a
            assert (z - x) ** q == z**q - x**q and not (x**q).diff("x")
            assert {i + q * j for i in range(q) for j in range(5)} == set(range(5 * q))
    print("Purely inseparable multiplication matrices, including dimensions 8 and 9: OK")


def check_norm_failure():
    # The r=1 sharp witness is also an explicit failure of joint-value transfer.
    # At x=u^2, v_0(R)=1 assigns value 1/2 to x-u^2 in characteristic two.
    global p
    for p in (0, 2, 3, 17):
        x, u, v, t, S, I = var("xuvtSI")
        P = [x - u**2, x + u**2, v - x**2]
        H = x**2 + S * P[0]
        relation = I - S * P[0]

        def rewrite(q):
            out = Poly()
            for m, c in q.d.items():
                if m.count("x") < 2:
                    out += c * mon(m)
                else:
                    w = list(m)
                    w.remove("x")
                    w.remove("x")
                    rest = mon(w) * relation
                    out += c * rewrite(rest)
            return out

        N = norm(multiplication_table(1, 2, P, [H], rewrite), "ABC")
        assert N.degree("uv") == 4
        w = Fraction(1, 2) if p == 2 else Fraction(1)
        target = [(0, w), (0, 1 - w), (0, 0)]

        def weights(q):
            return coefficient_values(
                q, "ZABC", lambda m: (-m.count("I") - m.count("S"), m.count("I") * w)
            )

        original = weights(N)
        good = weights(N.sub({"u": t, "v": t**5}))
        bad = weights(N.sub({"u": t, "v": t**4}))
        assert original == good and exact_count(original, target) == 1
        assert bad != original and exact_count(bad, target) == 0
    print("Norm support at, above and below the degree threshold: OK")


def roots(e):
    if p == 0:
        assert e in (1, 2)
        return (1,) if e == 1 else (1, -1)
    reduced = e
    while reduced % p == 0:
        reduced //= p
    base = [a for a in range(1, p) if pow(a, reduced, p) == 1]
    assert len(base) == reduced
    return base * (e // reduced)


def check_sharp():
    global p
    cases = [
        (0, 2, 2),
        (0, 4, 1),
        (17, 4, 2),
        (2, 4, 2),
        (2, 5, 2),
        (3, 3, 3),
        (19, 3, 3),
        (17, 3, 4),
        (2, 3, 4),
        (5, 2, 5),
    ]
    for p, k, delta in cases:
        r, B = k - 1, delta**k
        u, v, t = var("uvt")
        names = ["x" + str(i) for i in range(1, k)]
        X = [u, *var(names), v]
        E = [delta ** (k - i) for i in range(k + 1)]
        T = []
        for i in range(1, k + 1):
            value = X[i] ** E[i] - X[i - 1] ** E[i - 1]
            factors = [X[i] - z * X[i - 1] ** delta for z in roots(E[i])]
            assert all(q.degree(["u", "v"] + names) == delta for q in factors)
            assert prod(factors, start=Poly(1)) == value
            assert (
                sum(q.degree(["u", "v"] + names) for q in factors) == delta ** (k - i + 1) <= B
            )
            T.append(value)
            assert sum(T) + u**B == X[i] ** E[i]
        assert sum(T) == v - u**B
        # Clear denominators in the rational recovery of the last gate.
        for q in T:
            assert q * (T[-1] + sum(T[:-1])) == q * (v - u**B)
        # Test power-monomial independence and ratio independence to finite order.
        # For the latter set u=0,v=1, using a common denominator T_k^3.
        mon_list = monomials(names, 3)
        ratios = dict(zip(names, T))
        den = T[-1]
        candidates = [
            (prod((ratios[i] for i in m), start=Poly(1)) * den ** (3 - len(m))).sub(
                {"u": Poly(), "v": Poly(1)}
            )
            for m in mon_list
        ]
        assert rank_polys(candidates) == len(mon_list)
        after = [q.sub({"u": t, "v": t**B}) for q in T]
        assert all(after) and sum(after) == 0
        # At t=0 all the inhomogeneous differences become homogeneous in
        # the independent powers. Recover r-1 independent ratios.
        reduced = [q.sub({"t": Poly()}) for q in after]
        submons = monomials(names[:-1], 3)
        vals = dict(zip(names, reduced))
        test = [
            prod((vals[i] for i in m), start=Poly(1)) * reduced[-1] ** (3 - len(m))
            for m in submons
        ]
        assert rank_polys(test) == len(submons)
        exponents = [a + B * b for b in range(B) for a in range(B - b)]
        assert len(set(exponents)) == len(exponents) == comb(B + 1, 2)
        assert sum(q.sub({"u": t, "v": t ** (B + 1)}) for q in T) == t ** (B + 1) - t**B
        # Jacobian of the ratios, clearing T_k^2 in each row.
        J = [[den * q.diff(z) - q * den.diff(z) for z in names] for q in T[:-1]]
        diagonal = prod((E[i] * X[i] ** (E[i] - 1) for i in range(1, k)), start=Poly(1))
        assert det(J) == den ** (r - 1) * (v - u**B) * diagonal
        if p and delta % p == 0:
            assert not any(any(row) for row in J)
            assert all(not q.diff(z) for q in T for z in names)
        else:
            assert det(J)
            if r > 1:
                minor = det([row[:-1] for row in J[:-1]])
                assert minor.sub({"v": u**B})
    print("Sharp telescopes, finite independence tests and formal Jacobians:", len(cases))


def check_coordinate_exchange():
    """Check projection from n to r free coordinates by finite relation spaces."""
    global p
    checked = 0
    for p in [0, 2, 3, 7, 17]:
        for trial in range(6):
            x, y, u, v, t = var("xyuvt")
            h1 = x + u * y + v**2
            h2 = y + u**2 + v
            h3 = x * y + u * v + 1
            a, b = rng.randint(1, 4), rng.randint(1, 4)
            # Hold u,v fixed. Clear a shared denominator in monomials of
            # (h1^a/h3, h2^b/h3) up to degree 3. Test generic independence
            # by one full-rank scalar instance where h3 specializes to xy+1.
            family = [
                h1 ** (a * i) * h2 ** (b * j) * h3 ** (3 - i - j)
                for i in range(4)
                for j in range(4 - i)
            ]
            fixed = [q.sub({"u": Poly(), "v": Poly()}) for q in family]
            assert rank_polys(fixed) == len(family)
            # Now retain both free coordinates after a degree-8 injection.
            phi = {"u": t, "v": t**9}
            mapped = [q.sub(phi) for q in family]
            assert rank_polys(mapped) == len(family)
            # A nonzero minor in the x,y coefficient matrix at t=0 also
            # certifies full rank for this finite test over the field F(t).
            assert [q.sub({"t": Poly()}) for q in mapped] == fixed
            # Include a dependent fourth gate. Its linear relation and a
            # nonzero perturbed version must respectively persist and survive.
            first = h1**a
            second = h2**b
            gates = [first, second, -first, -second]
            assert sum(q.sub(phi) for q in gates) == 0
            assert (sum(gates) + h3).sub(phi) != 0
            checked += 1
    assert checked == 30
    print("Specialization trials for signed product families (with replacement):", checked)


class GridField:
    """Fractions, prime fields, or an explicitly constructed binary tower."""

    def __init__(self, char, need, tower=False):
        self.char = char
        self.order = char
        if not tower:
            assert not char or char >= need
            self.mul = (lambda a, b: a * b % char) if char else (lambda a, b: a * b)
            self.add = (lambda a, b: (a + b) % char) if char else (lambda a, b: a + b)
            self.neg = (lambda a: -a % char) if char else (lambda a: -a)
            self.inv = (lambda a: pow(a, -1, char)) if char else (lambda a: 1 / Fraction(a))
            self.node = int if char else Fraction
        else:
            assert char == 2
            self.add, self.neg, self.node = lambda a, b: a ^ b, int, int
            self.mul = lambda a, b: a & b
            while self.order < need:
                self.extend()
            self.inv = lambda a: self.power(a, self.order - 2)

    def power(self, x, e):
        a = 1
        while e:
            if e & 1:
                a = self.mul(a, x)
            x = self.mul(x, x)
            e //= 2
        return a

    def extend(self):
        # Pick c with no root of U^2+U+c. Pairs are encoded low digit first.
        q = self.order
        tab = [[self.mul(i, j) for j in range(q)] for i in range(q)]
        image = {tab[x][x] ^ x for x in range(q)}
        c = next(z for z in range(q) if z not in image)
        assert all(tab[x][x] ^ x ^ c for x in range(q))

        def mul(x, y):
            b, a = divmod(x, q)
            d, e = divmod(y, q)
            bd = tab[b][d]
            return (tab[a][e] ^ tab[c][bd]) + q * (tab[b][e] ^ tab[a][d] ^ bd)

        self.mul, self.order = mul, q * q

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def integer(self, x):
        return x % self.char if self.char else Fraction(x)


def simplex(F, n, b):
    """All index vectors of total size at most b."""
    if n == 0:
        yield ()
        return
    for i in range(b + 1):
        for w in simplex(F, n - 1, b - i):
            yield (F.node(i),) + w


def curve(F, m, B, d):
    nodes = list(simplex(F, m, B))
    M = len(nodes)
    assert M == comb(m + B, B)
    if m == 0:
        return [()]
    mul, add = F.mul, F.add
    vals = [F.node(i) for i in range(1 + d * (M - 1))]
    invs = []
    for j in range(M):
        a = 1
        for i in range(M):
            if i != j:
                a = mul(a, F.sub(vals[j], vals[i]))
        invs.append(F.inv(a))
        assert mul(a, invs[-1]) == 1
    points = []
    for t in vals:
        # Products of all differences except one via prefixes and suffixes.
        diff = [F.sub(t, c) for c in vals[:M]]
        left = [1]
        for a in diff:
            left.append(mul(left[-1], a))
        right = 1
        out = [0] * m
        total, identity = 0, 0
        for i in reversed(range(M)):
            weight = mul(mul(left[i], right), invs[i])
            total = add(total, weight)
            identity = add(identity, mul(weight, vals[i]))
            for j, c in enumerate(nodes[i]):
                out[j] = add(out[j], mul(weight, c))
            right = mul(right, diff[i])
        assert total == 1 and identity == t
        points.append(tuple(out))
    assert points[:M] == nodes
    return points


def parameters(n, k, delta, d):
    ell = min(n, k - 1)
    m = n - ell
    B = delta ** (ell + 1)
    M = comb(m + B, B)
    length = d * (M - 1) + 1
    size = comb(n, ell) * comb(ell + d, d) * length
    return ell, m, B, M, length, size


def hitting_set(F, n, k, delta, d):
    ell, m, B, M, length, size = parameters(n, k, delta, d)
    grid = list(simplex(F, ell, d))
    pts = curve(F, m, B, d)
    assert len(pts) == length and len(grid) == comb(ell + d, d)
    for free in combinations(range(n), ell):
        rest = [i for i in range(n) if i not in free]
        for a in grid:
            x = [0] * n
            for i, val in zip(free, a):
                x[i] = val
            for b in pts:
                for i, val in zip(rest, b):
                    x[i] = val
                yield tuple(x)


def pit(F, params, evaluate):
    return all(evaluate(x) == 0 for x in hitting_set(F, *params))


def oracle(F, terms):
    """Evaluate a factor list at a point, without expanding products."""

    def evaluate(pt):
        s = 0
        for coeff, factors in terms:
            t = F.integer(coeff)
            for q in factors:
                a = 0
                for m, c in q.d.items():
                    value = F.integer(c)
                    for i in m:
                        value = F.mul(value, pt[int(i)])
                    a = F.add(a, value)
                t = F.mul(t, a)
            s = F.add(s, t)
        return s

    return evaluate


def check_coordinate_grids():
    global p
    samples = 0
    for p in [0, 5, 17]:
        for a, b in [(0, 3), (1, 4), (2, 4), (3, 3)]:
            F = GridField(p, b + 1)
            nodes = list(simplex(F, a, b))
            terms = monomials([str(i) for i in range(a)], b)
            mat = [[prod(point[int(i)] for i in m) for m in terms] for point in nodes]
            assert len(terms) == len(nodes) == eliminate(mat, len(terms))[0] == comb(a + b, b)
    for p in [0, 101, 2]:
        params = (3, 2, 2, 4)
        F = GridField(p, parameters(*params)[4], p == 2)
        assert sum(1 for _ in hitting_set(F, *params)) == parameters(*params)[-1] == 855
        # Nodes alone miss this product. The part of the curve beyond them hits it.
        q = lambda a: F.mul(a[0], F.sub(a[0], 1))
        assert all(q(a) == 0 for a in simplex(F, 2, 1))
        assert not pit(F, (2, 1, 1, 2), q)
        for n, k, delta, d in [params, (2, 3, 2, 4), (3, 3, 1, 4), (3, 1, 2, 4)]:
            names = tuple(str(i) for i in range(n))
            mons = monomials(names, delta)
            x, y = var(names)[:2]
            for it in range(12):
                terms = []
                for i in range(k):
                    polys = []
                    for _ in range(d // delta):
                        g = sum(rng.randint(-2, 2) * mon(rng.choice(mons)) for _ in range(4))
                        polys.append(g)
                    terms.append((rng.choice([1, -1]), polys))
                if it == 0 and k >= 2:
                    terms = [(1, [x + y, x]), (-1, [x, y + x])]
                if it == 1 and k >= 3:
                    terms = [(1, [x + y, x - y]), (-1, [x, x]), (1, [y, y])]
                coefficient_sum = sum(
                    (c * prod(factors, start=Poly(1)) for c, factors in terms), Poly()
                )
                assert pit(F, (n, k, delta, d), oracle(F, terms)) == (not coefficient_sum)
                samples += 1
    print("Exact simplex ranks, interpolation and random factor lists vs expansion:", samples)


def check_four_gate():
    global p
    # Full nontrivial k=4, delta=2 grids. Both free and curve coordinates occur.
    for p, n in [(0, 4), (1009, 5), (2, 5)]:
        params = (n, 4, 2, 4)
        ell, m, B, M, length, size = parameters(*params)
        assert ell == 3 and B == 16
        F = GridField(p, length, p == 2)
        if p == 2:
            assert F.order == 65536
            for _ in range(200):
                a, b, c = [rng.randrange(F.order) for _ in range(3)]
                assert F.mul(a, b ^ c) == F.mul(a, b) ^ F.mul(a, c)
                assert F.mul(F.mul(a, b), c) == F.mul(a, F.mul(b, c))
                if a:
                    assert F.mul(a, F.inv(a)) == 1
            assert all((i * i - i) % 2 == 0 for i in range(2))
            assert any(F.sub(F.mul(i, i), i) != 0 for i in range(4))
        names = tuple(str(i) for i in range(n))
        x, y, z, w = var(names)[:4]
        if n == 5:
            w += Poly("4")
        terms = [
            (1, [x * y + z * w, x * z + y * w]),
            (-1, [x * x, y * z]),
            (-1, [x * w, y * y + z * z]),
            (-1, [w * w, y * z]),
        ]
        assert sum(c * prod(fs, start=Poly(1)) for c, fs in terms) == 0
        mul, add, sub = F.mul, F.add, F.sub
        checked, perturbed = 0, False
        for pt in hitting_set(F, *params):
            a, b, c, d = pt[:4]
            if n == 5:
                d = add(d, pt[4])
            term1 = mul(add(mul(a, b), mul(c, d)), add(mul(a, c), mul(b, d)))
            term2 = mul(mul(a, a), mul(b, c))
            term3 = mul(mul(a, d), add(mul(b, b), mul(c, c)))
            term4 = mul(mul(d, d), mul(b, c))
            assert sub(term1, add(add(term2, term3), term4)) == 0
            # Alter the last factor yz to yz+x. Terms remain products of quadratics.
            if sub(term1, add(add(term2, term3), mul(mul(d, d), add(mul(b, c), a)))) != 0:
                perturbed = True
            checked += 1
        assert checked == size and perturbed
        print("Full four-gate grid, characteristic", p, "n", n, "evaluations", checked)


def check_high_degree():
    # One full parameter curve with the free triple (1,2,3) fixed.
    # All 153 initial interpolation nodes are roots. All products are squares.
    _, m, B, M, length, _ = parameters(5, 4, 2, 66)
    assert (m, B, M, length) == (2, 16, 153, 10033)
    F = GridField(2, length, tower=True)
    mul = F.mul
    points = curve(F, m, B, 66)
    x, y, z = 1, 2, 3
    hits = []
    for i, (u, v) in enumerate(points):
        q = prod_field(F, [u ^ c for c in range(17)])
        # T_i = (x_i + x_{i-1}^2)^{e_i} in characteristic two.
        sequence = (u, x, y, z, v)
        result = 0
        for j, exponent in enumerate((8, 4, 2, 1)):
            factor = sequence[j + 1] ^ mul(sequence[j], sequence[j])
            a = mul(q, prod_field(F, [factor] * exponent))
            result ^= mul(a, a)
        assert result == F.power(mul(q, v ^ F.power(u, 16)), 2)
        if result:
            hits.append(i)
    assert hits and hits[0] == M
    print(
        "Degree 66 over the binary tower, one full curve:",
        length,
        "values, first nonzero at zero-based index",
        hits[0],
    )


def prod_field(F, xs):
    a = 1
    for b in xs:
        a = F.mul(a, b)
    return a


def check_many_terms():
    # The same map works for an arbitrarily long list with two independent
    # product generators. Compare a dependence with a perturbation of one gate.
    global p
    for p in (0, 2, 101):
        x, y, z = var("012")
        L = x + 2 * z + 1
        R = y + x * z
        # Sixteen monomials with both signs, all ratios in F(L,R).
        terms = [(1, [L] * a + [R] * b) for a in range(4) for b in range(4)]
        terms += [(-1, [L] * a + [R] * b) for a in range(4) for b in range(4)]
        params = (3, 3, 2, 9)  # use b+1=3 instead of the actual top fan-in
        F = GridField(p, parameters(*params)[4], p == 2)
        assert not sum((c * prod(fs, start=Poly(1)) for c, fs in terms), Poly())
        assert pit(F, params, oracle(F, terms))
        terms[-1] = (-1, [R])
        assert sum((c * prod(fs, start=Poly(1)) for c, fs in terms), Poly()) == L**3 * R**3 - R
        assert not pit(F, params, oracle(F, terms))
    print("Bounded ratio rank with 32 terms: OK")


def check_radical_example():
    global p
    for p in (0, 2, 3, 17):
        a, b, c, d, e, g = var("abcdef")
        for others in ([c * d], [c * d, e * g]):
            gates = [a * b, *others, -a * b - sum(others)]
            assert not sum(gates)
            for h in range(1, len(gates)):
                assert all(sum(sub) for sub in combinations(gates, h))
            witness = {x: Poly(int(x in "ace")) for x in "abcdef"}
            assert all(not term.sub(witness) for term in gates)
            assert a.sub(witness) == 1
    print("Three- and four-term radical-ideal witnesses: OK")


# Moving affine sections, projections, and truncated local tests.


def direction_rank(items):
    """Rank over F_2(b) in the free monomials t^i y^j.

    Group by (i,j), leaving coefficients in F_2[b]. Cross multiplication
    by each nonzero pivot performs elimination over the fraction field.
    """
    assert p == 2
    pivots = {}
    for f in items:
        row = {}
        for m, c in f.d.items():
            assert set(m) <= set("bty")
            key = (m.count("t"), m.count("y"))
            row[key] = row.get(key, Poly()) + Poly({("b",) * m.count("b"): c})
        while row:
            key = min(row)
            if key not in pivots:
                pivots[key] = row
                break
            pivot = pivots[key]
            a, b = pivot[key], row[key]
            updated = {}
            for j in row.keys() | pivot.keys():
                entry = a * row.get(j, 0) - b * pivot.get(j, 0)
                if entry:
                    updated[j] = entry
            row = updated
    return len(pivots)


def project(row, cols):
    return tuple(row[j] for j in cols)


def signature(rows, width):
    return tuple(
        tuple(sorted(Counter(project(row, s) for row in rows).items()))
        for s in combinations(range(len(rows[0])), width)
    )


def check_marginals():
    # All binary multisets including repetitions. Compare as integer histograms.
    checked = 0
    for cols, D in [(4, 1), (4, 2), (4, 3), (4, 4), (4, 5), (5, 3)]:
        seen = set()
        for rows in combinations_with_replacement(list(product(range(2), repeat=cols)), D):
            sig = signature(rows, min(cols, D.bit_length()))
            assert sig not in seen
            seen.add(sig)
        checked += len(seen)
    for b in range(1, 8):
        rows = list(product(range(2), repeat=b + 1))
        even = [q for q in rows if sum(q) % 2 == 0]
        odd = [q for q in rows if sum(q) % 2]
        assert len(odd) == 2**b and even != odd
        assert signature(even, b) == signature(odd, b)
    assert checked == 26332
    print("Multisets reconstructed from small marginals:", checked, "/ sharp parity pairs: 7")


def projective_powers(T, order=2):
    # Finite relation test only. Multivariate monomials of ratios with one
    # common denominator cleared, the last gate chosen as reference.
    ids = list(range(len(T) - 1))
    return [
        prod((T[i] for i in m), start=T[-1] ** (order - len(m))) for m in monomials(ids, order)
    ]


def check_affine_lines():
    global p
    good, bad, samples = 0, 0, 0
    for p in (0, 2, 3):
        S = range(p or 3)
        t, u, v, x, y = var("tuvxy")
        for delta, k in ((2, 2), (2, 3), (2, 4), (3, 3), (1, 3)):
            xs = var(["x" + str(i) for i in range(1, k)])
            B = delta**k
            vals = [u**B] + [z ** (delta ** (k - i)) for i, z in enumerate(xs, 1)] + [v]
            gates = [b - a for a, b in zip(vals, vals[1:])]
            assert sum(gates) == v - u**B
            # Exactly the collision line for delta=1, or a constant point
            # on the graph for B>1. Test coefficients, including Frobenius.
            for a, b, c, e in product(S, repeat=4):
                A, C = a * t + b, c * t + e
                collision = not (C - A**B)
                if B > 1:
                    assert collision == (a == c == 0 and scalar(e - b**B) == 0)
                else:
                    assert collision == (a == c and b == e)
                T = [A0.sub({"u": A, "v": C}) for A0 in gates]
                assert all(T) and sum(T) == C - A**B
                if collision:
                    bad += 1
                else:
                    good += 1
            for A, C in [(t, t), (t, t + 1), (t, t**B), (Poly(), t), (Poly(1), Poly(1))]:
                T = [A0.sub({"u": A, "v": C}) for A0 in gates]
                M = projective_powers(T)
                assert (rank_polys(M) == len(M)) == bool(C - A**B)
                samples += 1
        # A nonconstant affine line failing on a different two-gate input.
        R = [x + u, x + v]
        assert rank_polys(projective_powers(R, 3)) == 4
        same = [q.sub({"u": t, "v": t}) for q in R]
        assert all(same) and rank_polys(projective_powers(same, 3)) == 1
        # Every prescribed line in two parameters has a nonzero affine
        # equation h. The ranked family (x,x+h) then collapses.
        for a, b, c, e in product(S, repeat=4):
            h = c * (u - b) - a * (v - e) if a or c else u - b
            assert h and not h.sub({"u": a * t + b, "v": c * t + e})
    assert (good, bad, samples) == (840, 50, 75)
    print(
        "Affine telescope pairs surviving / failing:",
        good,
        bad,
        "/ finite cleared-ratio checks:",
        samples,
    )


def polynomial_matrix(width, n, s):
    return [[s ** (i * j) for j in range(1, width + 1)] for i in range(n)]


def apply_matrix(M, y):
    return [sum((a * b for a, b in zip(row, y)), Poly()) for row in M]


def check_directions():
    global p
    done = 0
    for p in (0, 2, 3, 5):
        s = Poly("s")
        for n in range(2, 8):
            for r in range(1, min(n, 4) + 1):
                V = polynomial_matrix(r, n, s)
                for _ in range(4):
                    while True:
                        C = [[rng.randrange(p or 7) for _ in range(n)] for _ in range(r)]
                        if eliminate(C, n)[0] == r:
                            break
                    W = [
                        [sum((row[h] * V[h][j] for h in range(n)), Poly()) for j in range(r)]
                        for row in C
                    ]
                    q = det(W)
                    assert q and q.degree("s") <= (n - 1) * r * (r + 1) // 2
                    # A test of ordinary and inseparable generic projections.
                    if r <= 2:
                        polys = [g ** (p or 2) for g in apply_matrix(W, var("xy"[:r]))]
                        if p:
                            assert all(not g.diff(x) for g in polys for x in "xy")
                        powers = projective_powers(polys + [Poly(1)])
                        assert rank_polys(powers) == len(powers)
                    done += 1
    assert done == 336
    print("Vandermonde rank tests, including powers:", done)


def widths(ell, delta):
    D = delta**ell
    m = ell + D.bit_length()
    t = {
        i: m * comb(ell + delta - i - 1, delta - i) if ell + delta - i else m
        for i in range(1, delta + 1)
    }
    # ell=0: one x-monomial of degree zero and none of positive degree.
    ans = []
    for j in range(delta):
        w = sum(t.values())
        ans.append(w)
        t = {
            i: sum(t[a] * comb(w + a - i - 1, a - i) for a in t if a > i)
            for i in range(1, delta - j)
        }
    return ans


def sizes(n, k, delta):
    ell = min(k - 1, n)
    D = delta**ell
    B = delta * D
    L = delta + ell * (delta - 1)
    N = comb(ell + L, L)
    W = widths(ell, delta)
    G = [1 + (n - 1) * (ell * N * L * D + B * W[-1])]
    G += [1 + (n - 1) * B * w for w in W[:-1]]
    return ell, B, W, G, comb(sum(W) + B, B) * prod(G)


def check_last_layer():
    # For quadratics the second-stage linear forms are polar forms,
    # independent of the first, free-plane parameter. Check this as
    # a formal identity including diagonal terms in characteristic 2.
    global p
    ct = 0
    for p in (0, 2, 3):
        u = var("uvwz")
        b, s, x, y, z = var("bsxyZ")
        a = apply_matrix(polynomial_matrix(1, 4, b), [x])
        v = apply_matrix(polynomial_matrix(1, 4, s), [y])
        for _ in range(8):
            q = sum((rng.randrange(1, 7) * mon(m) for m in monomials("uvwz", 2)), Poly())

            def val(*groups):
                return q.sub(dict(zip("uvwz", map(sum, zip(*groups)))))

            polar = val(u, v) - val(u) - val(v) + q.d.get((), 0)
            assert val(u, v, a) - val(u, a) - val(v, a) + val(a) == polar
            assert polar.degree("b") <= 0 and polar.degree("uvwz") <= 1
            assert not polar or polar.sub(
                dict(zip("uvwz", apply_matrix(polynomial_matrix(1, 4, b), [z])))
            )
            ct += 1
    assert widths(3, 2) == [28, 196]
    assert widths(0, 2) == [1, 1]
    print("Last-layer contractions sharing the free direction seed:", ct)


def check_sample_ratio_maps():
    # Compare cleared degree-two relation spaces before/after a genuine
    # shared-seed shift of the prescribed family. Specializing some seeds to
    # constants can certify independence, but a failure there is inconclusive.
    global p
    tests = drops = symbolic = 0
    for p in (0, 2, 3):
        names = "uvwx"
        b, t, y = var("bty")
        for j in range(12):
            P = [
                sum((rng.randrange(p or 4) * mon(m) for m in monomials(names, 2)), Poly())
                for _ in range(3)
            ]
            gates = [P[0] ** (1 + j % 2), P[1], P[2]]
            assert all(gates)
            orig = projective_powers(gates)
            rank = rank_polys(orig)
            best = 0
            for v in range(8):
                # The two free columns use b and b^2. Keep b,s scalar here.
                c, e = rng.randrange(p or 4), rng.randrange(p or 4)
                direction = apply_matrix(polynomial_matrix(2, 4, Poly(c)), [t, y])
                shift = apply_matrix(
                    polynomial_matrix(3, 4, Poly(e)),
                    [Poly(rng.randrange(p or 5)) for _ in range(3)],
                )
                z2 = apply_matrix(
                    polynomial_matrix(2, 4, Poly(c)),
                    [Poly(rng.randrange(p or 5)) for _ in range(2)],
                )
                sub = dict(zip(names, [a + b0 + c0 for a, b0, c0 in zip(direction, shift, z2)]))
                im = [g.sub(sub) for g in gates]
                if all(im):
                    r1 = rank_polys(projective_powers(im))
                    assert r1 <= rank
                    drops += int(r1 < rank)
                    best = max(best, r1)
                    if r1 == rank:
                        break
            if best < rank:
                # Scalar trials were inconclusive. Retain b as a coefficient.
                direction = apply_matrix(polynomial_matrix(2, 4, b), [t, y])
                sub = dict(zip(names, [a + 1 for a in direction]))
                im = [g.sub(sub) for g in gates]
                assert p == 2 and all(im)
                best = direction_rank(projective_powers(im))
                assert best == 6
                symbolic += 1
            assert best == rank
            tests += 1
    assert symbolic == 8
    # A negative control separates the two coefficient fields.
    p = 2
    b, t = var("bt")
    assert rank_polys([t, b * t]) == 2 and direction_rank([t, b * t]) == 1
    print(
        "Three-gate samples:",
        tests,
        "/ scalar rank drops:",
        drops,
        "/ full ranks over F_2(b):",
        symbolic,
    )


def field_sum(F, items):
    total = 0
    for a in items:
        total = F.add(total, a)
    return total


def raw_frames(F, n, k, delta):
    # (offset, free columns) at every auxiliary interpolation node.
    ell, B, W, G, _ = sizes(n, k, delta)
    index = 0
    for tail in product(*(range(g) for g in G[1:])):

        def columns(seed, w):
            return [
                tuple(F.power(F.node(seed), i * j) for i in range(n)) for j in range(1, w + 1)
            ]

        for y in simplex(F, sum(W), B):
            for _ in range(G[0]):
                # Fresh s_0 nodes per outer tuple preserve the Vandermonde
                # equations, even between interpolation nodes.
                X = columns(index, ell)
                A = [col for a, w in zip(tail + (index,), W) for col in columns(a, w)]
                offset = tuple(
                    field_sum(F, (F.mul(c, a[i]) for a, c in zip(A, y) if c)) for i in range(n)
                )
                yield offset + sum(X, ())
                index += 1


def interpolate_frames(F, nodes, d):
    N = len(nodes)
    vals = [F.node(i) for i in range(1 + d * (N - 1))]
    # Consecutive integer labels in a binary tower mean distinct tower elements.
    yield from nodes
    invs = []
    for i, a in enumerate(vals[:N]):
        z = 1
        for j, b in enumerate(vals[:N]):
            if i != j:
                z = F.mul(z, F.sub(a, b))
        invs.append(F.inv(z))
    for t in vals[N:]:
        diff = [F.sub(t, v) for v in vals[:N]]
        prefixes = [1]
        for a in diff:
            prefixes.append(F.mul(prefixes[-1], a))
        suffix = 1
        weights = []
        for i in reversed(range(N)):
            weights.append(F.mul(invs[i], F.mul(prefixes[i], suffix)))
            suffix = F.mul(suffix, diff[i])
        weights.reverse()
        assert field_sum(F, weights) == 1
        assert field_sum(F, (F.mul(a, b) for a, b in zip(weights, vals))) == t
        yield tuple(
            field_sum(F, (F.mul(row[j], w) for row, w in zip(nodes, weights)))
            for j in range(len(nodes[0]))
        )


def queries(F, n, k, delta, d, lower_set=False):
    ell, B, W, G, H = sizes(n, k, delta)
    nodes = list(raw_frames(F, n, k, delta))
    assert len(nodes) == H
    for t, row in enumerate(interpolate_frames(F, nodes, d)):
        assert row[n:] == tuple(
            F.power(F.node(t), i * j) for j in range(1, ell + 1) for i in range(n)
        )
        for x in simplex(F, ell, d):
            if lower_set:
                # For these fields node(i) is encoded by the integer i.
                alpha = tuple(map(int, x))
                bound = (d - sum(alpha)) * (H - 1) + (n - 1) * sum(
                    j * a for j, a in enumerate(alpha, 1))
                if t > bound:
                    continue
            yield tuple(
                F.add(
                    row[i],
                    field_sum(F, (F.mul(z, row[n * (j + 1) + i]) for j, z in enumerate(x))),
                )
                for i in range(n)
            )


def evaluate(F, poly, names, point):
    d = dict(zip(names, point))
    val = 0
    for m, c in poly.d.items():
        assert int(c) == c
        a = F.integer(int(c))
        for z in m:
            a = F.mul(a, d[z])
        val = F.add(val, a)
    return val


def check_moving_grids():
    global p
    results = []
    for p in (0, 2, 1009):
        n, k, delta, d = 4, 2, 1, 3
        ell, B, W, G, H = sizes(n, k, delta)
        need = 1 + d * (H - 1)
        F = GridField(p, need, p == 2)
        sample = list(queries(F, n, k, delta, d))
        assert len(sample) == comb(d + ell, d) * need
        small = list(queries(F, n, k, delta, d, lower_set=True))
        count = len(small) * (ell + 1)
        assert count == comb(d + ell, d) * (
            ell + 1 + d * (H - 1 + (n - 1) * comb(ell + 1, 2)))
        assert len(small) == 250 and set(small) <= set(sample)
        x, y, u, v = var("xyuv")
        tests = [
            [(x + y) * (x - u) * v, -v * (x - u) * (x + y)],
            [(x + y) * (x - u) * v, -v * (x - u) * (x + y + 1)],
            [x**3, -(y**3)],
            [x**2, y**2],
            [x - y, y - x],
        ]
        for _ in range(6):
            tests.append(
                [
                    prod(
                        (
                            sum((rng.randrange(3) * w for w in (x, y, u, v, 1)), Poly())
                            for _ in range(d)
                        ),
                        start=Poly(1),
                    )
                    for i in range(k)
                ]
            )
        for T in tests:
            expected = bool(sum(T))
            hit = any(field_sum(F, (evaluate(F, f, "xyuv", a) for f in T)) for a in sample)
            assert hit == expected
            assert any(field_sum(F, (evaluate(F, f, "xyuv", a) for f in T))
                       for a in small) == expected
        results.append((p, len(sample), len(tests)))
    # Degree-two bottom gates with no free coordinates. Evaluate entire grids.
    for p in (2, 1009):
        n, k, delta, d = 3, 1, 2, 2
        ell, B, W, G, H = sizes(n, k, delta)
        F = GridField(p, 1 + d * (H - 1), p == 2)
        sample = list(queries(F, n, k, delta, d))
        assert len(sample) == 1 + d * (H - 1)
        if p == 1009:
            # The ten columns span the full degree-at-most-two input space.
            # Deleting all but nine rows necessarily leaves a kernel.
            basis = [mon(m) for m in monomials("uvw", delta)]
            rows = [[evaluate(F, f, "uvw", q) for f in basis] for q in sample]
            dim = comb(n + delta, delta)
            assert len(basis) == dim == 10
            assert eliminate(rows, dim)[0] == dim
            assert eliminate(rows[: dim - 1], dim)[0] < dim
            print("Quadratic evaluation rank over F_1009:", dim)
        u, v, w = var("uvw")
        tests = [
            u * v - w**2,
            u**2 - u,
            (u + v + w) ** 2,
            (u + v) ** 2 - u**2 - v**2 - 2 * u * v,
        ]
        for f in tests:
            assert any(evaluate(F, f, "uvw", a) for a in sample) == bool(f)
        results.append((p, len(sample), len(tests)))
    print("Complete grids (characteristic, queries, tests):", results)


def check_rank_obstruction():
    global p
    for p in (2, 3, 5):
        x, y, z, w = var("xyzw")
        T = []
        for a in [x, y, x + y]:
            T.append(
                prod((a + i * z + j * w for i, j in product(range(p), repeat=2)), start=Poly(1))
            )
        assert all(T) and T[0] + T[1] == T[2]
        assert rank_polys(T) == 2
        base = [x + i * z + j * w for i, j in product(range(p), repeat=2)]
        assert rank_polys(base + [y]) == 4
    print("Additive subspace identities in three characteristics: OK")


def local_dimension(gens, names, N):
    # Length modulo the ideal plus the (N+1)-st power of the maximal ideal.
    basis = monomials(names, N)
    rows = []
    for g in gens:
        assert () not in g.d
        for m in basis:
            q = mon(m) * g
            h = Poly({t: c for t, c in q.d.items() if len(t) <= N})
            if h:
                rows.append(h)
    return len(basis) - rank_polys(rows)


def check_jets():
    # Solve the confluent interpolation conditions by the binomial (Hasse)
    # matrix and verify a bivariate tensor interpolation with mixed jets.
    global p
    for p in (0, 2, 3):
        nodes = [0, 1]
        N = 4
        L = len(nodes) * (N + 1)
        M = [
            [scalar(comb(j, i) * a ** (j - i)) if j >= i else scalar(0) for j in range(L)]
            for a in nodes
            for i in range(N + 1)
        ]
        rank, reduced = eliminate(
            [row + [int(i == j) for j in range(L)] for i, row in enumerate(M)], L
        )
        assert rank == L
        X, Y, h, j = var("XYhj")

        def dual(i, t):
            return sum((reduced[q][L + i] * t**q for q in range(L)), Poly())

        cards = [[dual(i, t) for i in range(L)] for t in (X, Y)]
        maps = [Poly(), Poly()]
        for a, b in product(nodes, repeat=2):
            for c in range(2):
                i, l = a * (N + 1), b * (N + 1)
                maps[c] += (a + 2 * b + c) * cards[0][i] * cards[1][l]
                maps[c] += cards[0][i + (c == 0)] * cards[1][l + (c == 1)]
        for a, b in product(nodes, repeat=2):
            images = []
            for c, m in enumerate(maps):
                q = m.sub({"X": h + a, "Y": j + b}) - a - 2 * b - c
                assert Poly({k: v for k, v in q.d.items() if len(k) <= N}) == (h, j)[c]
                images.append(q)
            assert local_dimension([u**2 for u in images], "hj", N) == 4
        assert local_dimension([h**2, h**2 + j**2], "hj", N) == 4
        assert local_dimension([h**2, h**2 + h * j], "hj", N) > N
    print("Tensor Hermite interpolation and local lengths in Q, F2, F3: OK")


def check_compressed_columns():
    # B has rows over F(s), independent of the repeated seed b.
    # The shorter list combines rows using b; a fresh seed then compresses.
    global p
    tests = 0
    for p in (0, 2, 3, 5):
        b, s, lam = var("bsL")
        for n in (4, 5, 6):
            # Polar matrices of two homogeneous quadratics in n variables.
            rows = []
            for j in range(2):
                U = [
                    [rng.randrange(p or 5) if i <= k else 0 for k in range(n)] for i in range(n)
                ]
                for a in (1, 2):
                    rows.append(
                        [
                            sum(((U[i][k] + U[k][i]) * s ** (k * a) for k in range(n)), Poly())
                            for i in range(n)
                        ]
                    )
            small = [[rows[i][j] + b * rows[i + 1][j] for j in range(n)] for i in (0, 2)]

            def row_times_matrix(X, Y):
                return [
                    [sum((a * b0 for a, b0 in zip(row, col)), Poly()) for col in zip(*Y)]
                    for row in X
                ]

            # The reduction uses 4 first columns followed by a 2-column map.
            compressed = row_times_matrix(
                row_times_matrix(small, polynomial_matrix(4, n, b)),
                polynomial_matrix(2, 4, lam),
            )
            full = any(
                small[0][i] * small[1][j] != small[1][i] * small[0][j]
                for i, j in combinations(range(n), 2)
            )
            assert bool(det(compressed)) == full
            tests += 1
    print("Two-stage polar row compression:", tests)


def check_one_free_norm():
    # For h=a x^2+b x+c and p=f x^2+g x+h0, set
    # A=1+S*a, B=S*b, C=S*c-I, so A x^2+B x+C=0.
    # A^2 Norm(Z+Y*p) has a polynomial formula, valid with repeated roots.
    global p
    total = 0
    for p in (0, 2, 3):
        Z, Y, S, I = var("ZYSI")
        x, b, u, v, w = var("xbuvw")
        shifts = [u + x, v + b * x, w + b**2 * x]
        for step in range(2):
            H = shifts[0] * shifts[2] + shifts[1] ** 2 + shifts[0] + step * shifts[1]
            P = shifts[1] * shifts[2] + shifts[0] ** 2 + shifts[2] + 1

            def coeff(q, i):
                return Poly(
                    {
                        tuple(a for a in m if a != "x"): c
                        for m, c in q.d.items()
                        if m.count("x") == i
                    }
                )

            a, c, e = (coeff(H, i) for i in (2, 1, 0))
            f, g, h = (coeff(P, i) for i in (2, 1, 0))
            A, B, C = 1 + S * a, S * c, S * e - I
            Q = Z + Y * h
            N = (
                A**2 * Q**2
                + Q * Y * (f * (B**2 - 2 * A * C) - g * A * B)
                + Y**2 * (f**2 * C**2 - f * g * B * C + g**2 * A * C)
            )
            assert N.degree("uvw") <= 4 and N.degree("b") <= 24
            # Work in the generic fiber and clear the denominator of the other root.
            actual = N.sub({"I": x**2 + S * H})
            other = -B - A * x
            assert actual == (Z + Y * P) * (A**2 * Q + Y * (f * other**2 + g * A * other))
            total += 1
    print("Moving one-variable cleared norms with mixed terms:", total)


def check_higher_layers():
    # Polynomial degree profiles of a cubic family through two descent steps.
    global p
    for p in (0, 2, 3):
        u, v, w, x, b, y, s, z, t = var("uvwxbyszt")
        orig = [u, v, w]
        V = [c + x * b**i for i, c in enumerate(orig)]
        poly = V[0] * V[1] * V[2] + V[0] ** 3 + V[1] + V[2] ** 2

        def coeff(g, varname, order):
            return Poly(
                {
                    tuple(i for i in m if i != varname): c
                    for m, c in g.d.items()
                    if m.count(varname) == order
                }
            )

        first = [coeff(poly, "x", i) for i in range(3)]
        second = []
        for a, g in enumerate(first):
            assert g.degree("uvw") <= 3 - a
            h = g.sub({j: c + y * s**i for i, (j, c) in enumerate(zip("uvw", orig))})
            second.extend(coeff(h, "y", i) for i in range(1, 3 - a))
        last = []
        for g in second:
            assert g.degree("uvw") <= 2
            h = g.sub({j: c + z * t**i for i, (j, c) in enumerate(zip("uvw", orig))})
            last.append(coeff(h, "z", 1))
        linear = [q - q.sub(dict.fromkeys("uvw", Poly())) for q in last]
        assert sum(map(bool, linear)) == 1
        L = next(q for q in linear if q)
        assert L.degree("b") == 0 and L.degree("uvw") == 1
        assert L.sub({"u": Poly(1), "v": b, "w": b**2})
    print("Cubic coefficient descent and reuse in Q, F2, F3: OK")


def reduced_widths(ell, delta):
    """Widths and dimension of the enclosing space in Section 7."""
    m = ell + (delta**ell).bit_length()
    t = {a: m * comb(ell + delta - a - 1, delta - a) if a < delta else m
         for a in range(1, delta + 1)}
    widths_out = []
    while t:
        widths_out.append(sum(t.values()))
        b = sum(c for a, c in t.items() if a > 1)
        t = {i: sum(t[a] * comb(b + a - i - 1, a - i) for a in t if a > i)
             for i in range(1, len(t))}
    return widths_out, m * prod(widths_out[:-1])


def check_reduced_descent():
    global p
    # Count the actual positive-degree monomials, without the binomial recurrence.
    for ell, delta in ((0, 2), (1, 2), (3, 2), (1, 3), (2, 3), (0, 4)):
        m = ell + (delta**ell).bit_length()
        degrees = [delta - len(a) for a in monomials(range(ell), delta - 1)] * m
        expected = []
        while degrees:
            expected.append(len(degrees))
            b = sum(a > 1 for a in degrees)
            degrees = [a - j for a in degrees for j in range(1, a)
                       for _ in combinations_with_replacement(range(b), j)]
        assert reduced_widths(ell, delta) == (expected, m * prod(expected[:-1]))
    assert reduced_widths(3, 2) == ([28, 49], 196)
    assert reduced_widths(1, 3) == ([9, 99, 324], 2673)
    assert widths(1, 3) == [9, 189, 5103]
    # The two directions of a mixed cubic coefficient can both depend on b.
    # Extract the coefficient directly, then compare with a linear combination
    # of the four seed-independent contractions computed by polarization.
    for p in (0, 2, 3):
        u = var("uvw")
        s, t, b, x, y, e = var("stbxye")
        A, B = [list(zip(*polynomial_matrix(2, 3, z))) for z in (s, t)]
        v = [a + b * c for a, c in zip(*A)]
        w = [a + b**2 * c for a, c in zip(*B)]

        def cubic(a, c, d):
            return a * c * d + a**3

        values = [z + x * i + y * j + e for z, i, j in zip(u, v, w)]
        g = cubic(*values) + values[1]**2
        direct = Poly({tuple(z for z in q if z not in "xy"): c
                       for q, c in g.d.items()
                       if q.count("x") == q.count("y") == 1
                       and sum(z in "uvw" for z in q) == 1})

        def polar(a, c):
            return sum(((-1)**(3 - i - j - k) *
                        cubic(*(i * U + j * V + k * W for U, V, W in zip(u, a, c)))
                        for i, j, k in product(range(2), repeat=3)), Poly())

        enclosing = [polar(a, c) for a, c in product(A, B)]
        assert all(q.degree("be") <= 0 for q in enclosing)
        assert direct and direct == sum((f * q for f, q in
                                         zip((1, b**2, b, b**3), enclosing)), Poly())
        first = [direct.sub(dict(zip("uvw", col))) for col in
                 zip(*polynomial_matrix(4, 3, b))]
        assert any(first)
        lam = Poly("L")
        assert sum((a * lam**i for i, a in enumerate(first)), Poly())
    print("Reduced widths and cubic contractions in Q, F2, F3: OK")


def check_single_product():
    global p
    # Enumerate all degree partitions for small parameters independently.
    for n, delta, d in product(range(1, 4), range(1, 5), range(1, 9)):
        N = [comb(n + i, i) for i in range(delta + 1)]
        q, h = divmod(d, delta)
        parts = (a for r in range(1, d + 1)
                 for a in combinations_with_replacement(range(1, delta + 1), r)
                 if sum(a) == d)
        assert 1 + max(sum(N[i] - 1 for i in a) for a in parts) == q * (N[-1] - 1) + N[h]
    # n=2, delta=2, d=3. Any 6 of the 8 points determine a quadratic
    # and any 3 determine an affine form. The first 7 admit a 5+2 cover.
    p = 0
    # For degree two the first greedy weights are 1 and 3.
    pts = [(2**j, 2**(3*j)) for j in range(8)]
    for a in (1, 2):
        basis = monomials("xy", a)
        rows = [[prod(x if j == "x" else y for j in m) for m in basis] for x, y in pts]
        assert all(eliminate(block, len(basis))[0] == len(basis)
                   for block in combinations(rows, len(basis)))
        block = rows[:5] if a == 2 else rows[5:7]
        assert eliminate(block, len(basis))[0] < len(basis)
    print("One-product capacities and an eight-point rational example: OK")


def check_parameter_counts():
    # The reduced grid includes all direction seeds and the extra compression seed.
    # Compare integer sizes even when the simplex is too large to enumerate.
    for k in range(1, 13):
        for n in sorted({1, 2, max(1, k - 1), k, 2*k}):
            ell, B, W, G, H = sizes(n, k, 2)
            reduced, P = reduced_widths(ell, 2)
            assert P == W[1]
            width = sum(reduced)
            bound = comb(width+B, width) * prod(G) * (1+B*(P-1)*reduced[-1])
            assert bound <= n**2 * 2**(6*k**3)
            if k == 1:
                assert bound == 6*(2*n-1)**2
            if n >= k - 1:
                assert width == 6*k*k - 5*k + 1
                assert H >= comb(width+B, width) * n**2
    for n in (3, 4, 100, 200, 300, 500, 1000):
        ell, B, W, G, H = sizes(n, 4, 2)
        assert (ell, B, W) == (3, 16, [28, 196])
        assert G == [1 + 9856 * (n - 1), 1 + 448 * (n - 1)]
        assert H == comb(240, 16) * prod(G)
        H2 = comb(93, 16) * (1 + 16 * 195 * 49) * prod(G)
        assert H2 < H and H2 <= n**2 * 2 ** (6 * 4**3)
        if n in (100, 500):
            d = 16
            old = comb(n, 3) * (1 + d * (comb(n - 3 + 16, 16) - 1))
            new = 1 + d * (H2 - 1)
            assert (new < old) == (n == 500)
            dense = comb(n + d, d)
            lower = comb(d + ell, d) * (1 + 4 * (H2 - 1 + 6 * (n - 1)))
            assert dense < min(lower, old * comb(d + ell, d))
    # First strict improvement over dense interpolation for this direct grid.
    for n in range(3, 1073):
        direct = (comb(28 + 49 + 3 + 16, 16) * (1 + 16 * 195 * 49)
                  * prod(1 + 16*(n - 1)*w for w in (28, 196)))
        assert (direct < comb(n + 16, 16)) == (n == 1072)
    print("Four-gate query counts and crossover examples: OK")


def check_direct_quadratic_grid():
    # Formula (14a), uncompressed. For d=2 the simplex consists of 0, a
    # column scaled by either of two labels, and sums of distinct columns.
    # Enumerate all queries without ever building the full list.
    n, k, delta, d = 3, 2, 2, 2
    ell, B, W, G, H = sizes(n, k, delta)
    assert ell == 1 and W == [6, 18]
    lengths = [1 + d * (n - 1) * a for a in W]
    assert lengths == [25, 73]
    for char in (2, 101):
        F = GridField(char, max(lengths), char == 2)

        def cols(v, w):
            return [tuple(F.power(v, i * j) for i in range(n)) for j in range(1, w + 1)]

        groups = [[cols(F.node(i), w) for i in range(length)] for w, length in zip(W, lengths)]
        add, mul = F.add, F.mul

        def sample(columns):
            yield (0, 0, 0)
            for x, y, z in columns:
                yield x, y, z
                yield mul(x, 2), mul(y, 2), mul(z, 2)
            for (x, y, z), (u, v, w) in combinations(columns, 2):
                yield add(x, u), add(y, v), add(z, w)

        ct = hits = 0
        for a, b in product(*groups):
            for x, y, z in sample(a + b):
                ct += 1
                T1 = mul(add(x, y), z)
                T2 = F.neg(add(mul(x, z), mul(y, z)))
                assert add(T1, T2) == 0
                T2prime = add(T2, mul(F.sub(x, y), F.sub(x, y)))
                hits += int(add(T1, T2prime) != 0)
        assert ct == comb(sum(W) + d, d) * prod(lengths) == 593125
        assert hits == {256: 567873, 101: 578815}[F.order]
        print(
            "Complete direct quadratic grid, field order / queries / perturbed hits:",
            F.order,
            ct,
            hits,
        )


def check_fixed_coordinates():
    rng.seed(8123501)
    check_joint_values()
    check_symbolic_norm()
    check_mixed_tables()
    check_inseparable()
    check_norm_failure()
    check_sharp()
    check_coordinate_exchange()
    check_coordinate_grids()
    check_four_gate()
    check_high_degree()
    check_many_terms()
    check_radical_example()


def check_moving_sections():
    rng.seed(8123501)
    check_affine_lines()
    check_sample_ratio_maps()
    check_directions()
    check_last_layer()
    check_compressed_columns()
    check_higher_layers()
    check_one_free_norm()
    check_parameter_counts()
    check_joint_values()
    check_symbolic_norm()
    check_marginals()
    check_moving_grids()
    check_direct_quadratic_grid()
    check_rank_obstruction()
    check_jets()
    check_reduced_descent()
    check_single_product()


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print("Fixed coordinates")
    check_fixed_coordinates()
    print("Moving affine sections")
    check_moving_sections()
    print("PASS")


if __name__ == "__main__":
    main()
