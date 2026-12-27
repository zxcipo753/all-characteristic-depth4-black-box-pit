#!/usr/bin/env python3
"""Offline exact finite checks for the accompanying paper. No external packages or files."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from random import Random

rng = Random(8123501)
p = 0                        # 0 means the rationals, otherwise a prime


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
                add_entry(d, tuple(sorted(m + t)), a*b)
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        x, answer = self, Poly(1)
        while n:
            if n & 1:
                answer = answer*x
            n //= 2
            if n:
                x = x*x
        return answer

    def sub(self, values):
        out = {}
        for m, a in self.d.items():
            rem = tuple(i for i in m if i not in values)
            part = Poly({rem: a})
            for i in m:
                if i in values:
                    part = part*values[i]
            for t, c in part.d.items():
                add_entry(out, t, c)
        return Poly(out)

    def diff(self, z):
        out = {}
        for m, a in self.d.items():
            if z in m:
                j = m.index(z)
                add_entry(out, m[:j]+m[j+1:], a*m.count(z))
        return Poly(out)

    def degree(self, names):
        return max((sum(z in names for z in m) for m in self.d), default=-1)


def var(names):
    return tuple(Poly(c) for c in names)


def mon(m):
    return Poly({tuple(sorted(m)): scalar(1)})


def monomials(names, deg):
    return [a for i in range(deg+1) for a in combinations_with_replacement(names, i)]


def det(a):
    """Determinant over a commutative ring, by subsets of used columns."""
    states = {0: Poly(1)}
    for row in a:
        nxt = {}
        for mask, v in states.items():
            for j, q in enumerate(row):
                if q and not (mask >> j) & 1:
                    step = q*v
                    if bin(mask >> (j+1)).count("1") % 2:
                        step = -step
                    m = mask | (1 << j)
                    nxt[m] = nxt.get(m, Poly()) + step
        states = nxt
    return states.get((1 << len(a))-1, Poly())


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
        a[r] = [scalar(v*inv) for v in a[r]]
        for i, row in enumerate(a):
            if i != r and row[j]:
                c = row[j]
                a[i] = [scalar(v-c*w) for v, w in zip(row, a[r])]
        r += 1
        if r == len(a):
            break
    return r, a


def rank_polys(items):
    mons = sorted(set().union(*(q.d.keys() for q in items)))
    return eliminate([[q.d.get(t, 0) for t in mons] for q in items], len(mons))[0]


def check_joint_values():
    """Evaluate (2) directly after collecting all monomials, even modulo p."""
    global p
    count = 0
    for p in [0, 2, 3, 5]:
        Z, S, t = var("ZSt")
        for trial in range(16):
            size, s = rng.randrange(1, 6), rng.randrange(1, 4)
            Y = var("ABC"[:s])
            rows = [[S**rng.randrange(3) * t**rng.randrange(3) *
                     (1 + t*rng.randrange(4)) for _ in Y] for _ in range(size)]
            if trial % 3 == 0:
                rows[-1] = rows[0]
            if trial in (1, 2):
                Y, s = var("AB"), 2
                rows = [[Poly(1), Poly(1)], [t, t]] if trial == 1 else [[Poly(1), t], [t, Poly(1)]]
            if trial == 3:
                rows = [rows[0]] * (p or 3)
            vals = [tuple(min((-m.count("S"), m.count("t")) for m in f.d) for f in row)
                    for row in rows]
            N = prod((Z+sum(a*b for a, b in zip(Y, row)) for row in rows), start=Poly(1))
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
        w = tuple(v-sum(e*h[j] for e, h in zip(exps[1:], thresholds))
                  for j, v in enumerate(val))
        return w, -exps[0]
    return -min(map(score, table.items()))[1]


def exact_count(table, target):
    # Lexicographic final infinitesimal changes >= to >, then inclusion-exclusion.
    t = {m: v+(0,) for m, v in table.items()}
    return sum((-1)**sum(mask) * orthant(t, [w+(e,) for w, e in zip(target, mask)])
               for mask in product(range(2), repeat=len(target)))


def norm(matrices, names):
    N = len(matrices[0])
    Z = Poly("Z")
    Y = var(names)
    assert len(Y) == len(matrices)
    return det([[(Z if i == j else Poly()) + sum(y*m[i][j] for y, m in zip(Y, matrices))
                 for j in range(N)] for i in range(N)])


def multiplication_table(r, delta, P, H, rewrite):
    # rewrite(P_j x^b) returns its expression in H and x^c.
    names = "xyz"[:r]
    basis = [tuple(c for c, e in zip(names, idx) for _ in range(e))
             for idx in product(range(delta), repeat=r)]
    lookup = {b: j for j, b in enumerate(basis)}
    matrices = []
    back = dict(zip("IJK", H))
    for q in P:
        a = [[Poly() for _ in basis] for _ in basis]
        for j, b in enumerate(basis):
            original = q*mon(b)
            red = rewrite(original)
            assert red.sub(back) == original
            for m, v in red.d.items():
                c = tuple(x for x in m if x in names)
                w = tuple(x for x in m if x not in names)
                assert sum(x in "uv" for x in w) + delta*sum(x in "IJK" for x in w) <= delta+len(b)-len(c)
                i = lookup[c]
                a[i][j] = a[i][j] + Poly({w: v})
        matrices.append(a)
    return matrices


def check_symbolic_norm():
    """Full indeterminate S, two parameters and two free variables."""
    global p
    for p in [0, 2, 3, 17]:
        x, y, u, v, I, J, S, t, Z, A, B, C = var("xyuvIJStZABC")
        h = (x+u**2, y+v**2)
        H = (x**2+S*h[0], y**2+S*h[1])
        P = [*h, x*y+u*v]
        rules = {"x": I-S*h[0], "y": J-S*h[1]}

        @lru_cache(None)
        def reduce_monomial(m):
            for z, q in rules.items():
                if m.count(z) >= 2:
                    rest = list(m)
                    rest.remove(z)
                    rest.remove(z)
                    return sum((c*reduce_monomial(tuple(sorted(tuple(rest)+b)))
                                for b, c in q.d.items()), Poly())
            return mon(m)

        def rewrite(poly):
            return sum((c*reduce_monomial(m) for m, c in poly.d.items()), Poly())

        matrices = multiplication_table(2, 2, P, H, rewrite)
        N = norm(matrices, "ABC")
        assert N.degree("uv") == 8
        # Verify the split determinant without computing eigenvectors.
        expected = Poly(1)
        for a, b in product([x, -S-x], [y, -S-y]):
            assert H[0].sub({"x": a}) == H[0] and H[1].sub({"y": b}) == H[1]
            expected *= Z+A*(a+u**2)+B*(b+v**2)+C*(a*b+u*v)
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
            lifted = q.sub({"x": I-u**2, "y": J-v**2})
            original.append(min((0, m.count("I"), m.count("J")) for m in lifted.d))
        assert original == [(0, 1, 0), (0, 0, 1), (0, 0, 0)]
        assert exact_count(before, original) >= 1
        # Signed exponents and a repeated factor. The two values are a basis.
        exp = [(1, 0, -3), (0, 1, 2)]
        projected = [[sum(row[l]*original[l][j] for l in range(3))
                      for j in (1, 2)] for row in exp]
        assert projected == [[1, 0], [0, 1]]
    print("Symbolic deformation, degree-8 norm, splitting and joint transfer: OK")


def check_mixed_tables():
    """Invert the change of basis over several fields, with mixed leading forms."""
    global p
    cases = 0
    for p in [0, 2, 3, 5, 17]:
        x, y, u, v, I, J, S, t = var("xyuvIJSt")
        for delta in (1, 2):
            mons = monomials("uvxy", delta+2*(delta-1))
            # At S=1 choose the mixed top part via an invertible linear change
            # on the pure powers. For odd characteristics include xy as well.
            forms = (x**delta+y**delta+u*y**(delta-1)+v**delta,
                     x**delta+2*y**delta+v*x**(delta-1)+u**delta)
            if delta == 2 and p != 2:
                forms = forms[0]+x*y, forms[1]+x*y
            h = [forms[0]-x**delta, forms[1]-y**delta]
            P = h+[x**(delta-1)*v+u**delta+1]
            for s in (0, 1):
                H = (x**delta+s*h[0], y**delta+s*h[1])
                def descriptor(m):
                    out = [z for z in m if z in "uv"]
                    for z, w in zip("xy", "IJ"):
                        high, low = divmod(m.count(z), delta)
                        out += [w]*high + [z]*low
                    return tuple(sorted(out))

                desc = [descriptor(m) for m in mons]
                basis = [mon(m).sub({"I": H[0], "J": H[1]}) for m in desc]
                size = len(mons)
                rows = [[b.d.get(m, 0) for b in basis] +
                        [int(i == j) for j in range(size)] for i, m in enumerate(mons)]
                rk, inv = eliminate(rows, size)
                assert rk == size

                def rewrite(q):
                    d = {}
                    for key, row in zip(desc, inv):
                        c = sum(q.d.get(m, 0)*v for m, v in zip(mons, row[size:]))
                        add_entry(d, key, c)
                    return Poly(d)

                a = multiplication_table(2, delta, P, H, rewrite)
                N = norm(a, "ABC")
                limit = delta**3
                assert N.degree("uv") <= limit
                assert N.degree("Z") == delta**2
                assert len(N.sub({"u": t, "v": t**(limit+1)}).d) == len(N.d)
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
                c[i] = (c[i]+1) % p
                A[indices.index(tuple(c))][j] = X[i]**p if c[i] == 0 else Poly(1)
            mats.append(A)
        # A nontrivial multiplicity is tested even when the trace is zero.
        names = "ABC"[:r]
        N = norm(mats, names)
        linear = Poly("Z") + sum(y*x for y, x in zip(var(names), X))
        assert N == linear**D and len(N.d) == r+1
        assert all(not (x**p).diff(z) for x in X for z in "xyz"[:r])
        assert rank_polys([prod((x**p for x in [Poly(t) for t in m]), start=Poly(1))
                           for m in monomials("xyz"[:r], 3)]) == comb(r+3, 3)
    for p in (2, 3, 5):
        x, z = var("xz")
        for a in range(1, 4):
            q = p**a
            assert (z-x)**q == z**q-x**q and not (x**q).diff("x")
            assert {i+q*j for i in range(q) for j in range(5)} == set(range(5*q))
    print("Purely inseparable multiplication matrices, including dimensions 8 and 9: OK")


def check_norm_failure():
    # The r=1 sharp witness is also an explicit failure of joint-value transfer.
    # At x=u^2, v_0(R)=1 assigns value 1/2 to x-u^2 in characteristic two.
    global p
    for p in (0, 2, 3, 17):
        x, u, v, t, S, I = var("xuvtSI")
        P = [x-u**2, x+u**2, v-x**2]
        H = x**2+S*P[0]
        relation = I-S*P[0]

        def rewrite(q):
            out = Poly()
            for m, c in q.d.items():
                if m.count("x") < 2:
                    out += c*mon(m)
                else:
                    w = list(m)
                    w.remove("x")
                    w.remove("x")
                    rest = mon(w)*relation
                    out += c*rewrite(rest)
            return out

        N = norm(multiplication_table(1, 2, P, [H], rewrite), "ABC")
        assert N.degree("uv") == 4
        w = Fraction(1, 2) if p == 2 else Fraction(1)
        target = [(0, w), (0, 1-w), (0, 0)]

        def weights(q):
            return coefficient_values(q, "ZABC", lambda m:
                                      (-m.count("I")-m.count("S"), m.count("I")*w))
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
    return base*(e//reduced)


def check_sharp():
    global p
    cases = [(0, 2, 2), (0, 4, 1), (17, 4, 2), (2, 4, 2), (2, 5, 2),
             (3, 3, 3), (19, 3, 3), (17, 3, 4), (2, 3, 4), (5, 2, 5)]
    for p, k, delta in cases:
        r, B = k-1, delta**k
        u, v, t = var("uvt")
        names = ["x"+str(i) for i in range(1, k)]
        X = [u, *var(names), v]
        E = [delta**(k-i) for i in range(k+1)]
        T = []
        for i in range(1, k+1):
            value = X[i]**E[i]-X[i-1]**E[i-1]
            factors = [X[i]-z*X[i-1]**delta for z in roots(E[i])]
            assert all(q.degree(["u", "v"]+names) == delta for q in factors)
            assert prod(factors, start=Poly(1)) == value
            T.append(value)
            assert sum(T)+u**B == X[i]**E[i]
        assert sum(T) == v-u**B
        # Clear denominators in the rational recovery of the last gate.
        for q in T:
            assert q*(T[-1]+sum(T[:-1])) == q*(v-u**B)
        # Test power-monomial independence and ratio independence to finite order.
        # For the latter set u=0,v=1, using a common denominator T_k^3.
        mon_list = monomials(names, 3)
        ratios = dict(zip(names, T))
        den = T[-1]
        candidates = [(prod((ratios[i] for i in m), start=Poly(1))*den**(3-len(m)))
                      .sub({"u": Poly(), "v": Poly(1)}) for m in mon_list]
        assert rank_polys(candidates) == len(mon_list)
        after = [q.sub({"u": t, "v": t**B}) for q in T]
        assert all(after) and sum(after) == 0
        # At t=0 all the inhomogeneous differences become homogeneous in
        # the independent powers. Recover r-1 independent ratios.
        reduced = [q.sub({"t": Poly()}) for q in after]
        submons = monomials(names[:-1], 3)
        vals = dict(zip(names, reduced))
        test = [prod((vals[i] for i in m), start=Poly(1))*reduced[-1]**(3-len(m))
                for m in submons]
        assert rank_polys(test) == len(submons)
        exponents = [a+B*b for b in range(B) for a in range(B-b)]
        assert len(set(exponents)) == len(exponents) == comb(B+1, 2)
        assert sum(q.sub({"u": t, "v": t**(B+1)}) for q in T) == t**(B+1)-t**B
        # Jacobian of the ratios, clearing T_k^2 in each row.
        J = [[den*q.diff(z)-q*den.diff(z) for z in names] for q in T[:-1]]
        diagonal = prod((E[i]*X[i]**(E[i]-1) for i in range(1, k)), start=Poly(1))
        assert det(J) == den**(r-1)*(v-u**B)*diagonal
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
            h1 = x+u*y+v**2
            h2 = y+u**2+v
            h3 = x*y+u*v+1
            a, b = rng.randint(1, 4), rng.randint(1, 4)
            # Hold u,v fixed. Clear a shared denominator in monomials of
            # (h1^a/h3, h2^b/h3) up to degree 3. Test generic independence
            # by one full-rank scalar instance where h3 specializes to xy+1.
            family = [h1**(a*i)*h2**(b*j)*h3**(3-i-j)
                      for i in range(4) for j in range(4-i)]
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
            assert (sum(gates)+h3).sub(phi) != 0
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
            self.mul = (lambda a, b: a*b % char) if char else (lambda a, b: a*b)
            self.add = (lambda a, b: (a+b) % char) if char else (lambda a, b: a+b)
            self.neg = (lambda a: -a % char) if char else (lambda a: -a)
            self.inv = (lambda a: pow(a, -1, char)) if char else (lambda a: 1/Fraction(a))
            self.node = int if char else Fraction
        else:
            assert char == 2
            self.add, self.neg, self.node = lambda a, b: a ^ b, int, int
            self.mul = lambda a, b: a & b
            while self.order < need:
                self.extend()
            self.inv = lambda a: self.power(a, self.order-2)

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
            return (tab[a][e] ^ tab[c][bd]) + q*(tab[b][e] ^ tab[a][d] ^ bd)
        self.mul, self.order = mul, q*q

    def sub(self, a, b):
        return self.add(a, self.neg(b))

    def integer(self, x):
        return x % self.char if self.char else Fraction(x)


def simplex(F, n, b):
    """All index vectors of total size at most b."""
    if n == 0:
        yield ()
        return
    for i in range(b+1):
        for w in simplex(F, n-1, b-i):
            yield (F.node(i),)+w


def curve(F, m, B, d):
    nodes = list(simplex(F, m, B))
    M = len(nodes)
    assert M == comb(m+B, B)
    if m == 0:
        return [()]
    mul, add = F.mul, F.add
    vals = [F.node(i) for i in range(1+d*(M-1))]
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
        out = [0]*m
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
    ell = min(n, k-1)
    m = n-ell
    B = delta**(ell+1)
    M = comb(m+B, B)
    length = d*(M-1)+1
    size = comb(n, ell)*comb(ell+d, d)*length
    return ell, m, B, M, length, size


def hitting_set(F, n, k, delta, d):
    ell, m, B, M, length, size = parameters(n, k, delta, d)
    grid = list(simplex(F, ell, d))
    pts = curve(F, m, B, d)
    assert len(pts) == length and len(grid) == comb(ell+d, d)
    for free in combinations(range(n), ell):
        rest = [i for i in range(n) if i not in free]
        for a in grid:
            x = [0]*n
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


def check_grids():
    global p
    samples = 0
    for p in [0, 5, 17]:
        for a, b in [(0, 3), (1, 4), (2, 4), (3, 3)]:
            F = GridField(p, b+1)
            nodes = list(simplex(F, a, b))
            terms = monomials([str(i) for i in range(a)], b)
            mat = [[prod(point[int(i)] for i in m) for m in terms] for point in nodes]
            assert len(terms) == len(nodes) == eliminate(mat, len(terms))[0] == comb(a+b, b)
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
                    for _ in range(d//delta):
                        g = sum(rng.randint(-2, 2)*mon(rng.choice(mons)) for _ in range(4))
                        polys.append(g)
                    terms.append((rng.choice([1, -1]), polys))
                if it == 0 and k >= 2:
                    terms = [(1, [x+y, x]), (-1, [x, y+x])]
                if it == 1 and k >= 3:
                    terms = [(1, [x+y, x-y]), (-1, [x, x]), (1, [y, y])]
                expanded = sum((c*prod(factors, start=Poly(1)) for c, factors in terms), Poly())
                assert pit(F, (n, k, delta, d), oracle(F, terms)) == (not expanded)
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
            assert all((i*i-i) % 2 == 0 for i in range(2))
            assert any(F.sub(F.mul(i, i), i) != 0 for i in range(4))
        names = tuple(str(i) for i in range(n))
        x, y, z, w = var(names)[:4]
        if n == 5:
            w += Poly("4")
        terms = [(1, [x*y+z*w, x*z+y*w]), (-1, [x*x, y*z]),
                 (-1, [x*w, y*y+z*z]), (-1, [w*w, y*z])]
        assert sum(c*prod(fs, start=Poly(1)) for c, fs in terms) == 0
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
            factor = sequence[j+1] ^ mul(sequence[j], sequence[j])
            a = mul(q, prod_field(F, [factor]*exponent))
            result ^= mul(a, a)
        assert result == F.power(mul(q, v ^ F.power(u, 16)), 2)
        if result:
            hits.append(i)
    assert hits and hits[0] == M
    print("Degree 66 over the binary tower, one full curve:", length,
          "values, first nonzero at zero-based index", hits[0])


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
        L = x + 2*z + 1
        R = y + x*z
        # Sixteen monomials with both signs, all ratios in F(L,R).
        terms = [(1, [L]*a+[R]*b) for a in range(4) for b in range(4)]
        terms += [(-1, [L]*a+[R]*b) for a in range(4) for b in range(4)]
        params = (3, 3, 2, 9)  # use b+1=3 instead of the actual top fan-in
        F = GridField(p, parameters(*params)[4], p == 2)
        assert not sum((c*prod(fs, start=Poly(1)) for c, fs in terms), Poly())
        assert pit(F, params, oracle(F, terms))
        terms[-1] = (-1, [R])
        assert sum((c*prod(fs, start=Poly(1)) for c, fs in terms), Poly()) == L**3*R**3-R
        assert not pit(F, params, oracle(F, terms))
    print("Bounded ratio rank with 32 terms: OK")


def check_radical_example():
    global p
    for p in (0, 2, 3, 17):
        a, b, c, d, e, g = var("abcdef")
        for others in ([c*d], [c*d, e*g]):
            gates = [a*b, *others, -a*b-sum(others)]
            assert not sum(gates)
            for h in range(1, len(gates)):
                assert all(sum(sub) for sub in combinations(gates, h))
            witness = {x: Poly(int(x in "ace")) for x in "abcdef"}
            assert all(not term.sub(witness) for term in gates)
            assert a.sub(witness) == 1
    print("Three- and four-term radical-ideal witnesses: OK")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_joint_values()
    check_symbolic_norm()
    check_mixed_tables()
    check_inseparable()
    check_norm_failure()
    check_sharp()
    check_coordinate_exchange()
    check_grids()
    check_four_gate()
    check_high_degree()
    check_many_terms()
    check_radical_example()
    print("PASS")


if __name__ == "__main__":
    main()

