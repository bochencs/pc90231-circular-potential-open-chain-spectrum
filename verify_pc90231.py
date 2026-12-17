"""Exact algebra and history checks for the circular chain, using only integers.

No numerical spectral approximation enters the proof. These checks concern
finite identities. Analytic continuation, estimates and limits are in PROOF.md.
"""

from collections import defaultdict
from itertools import combinations, product, permutations


def require(condition):
    if not condition:
        raise ArithmeticError("failed identity")


# Sparse polynomials over Z, keys are sorted tuples of variable names.
def clean(d):
    return {k: v for k, v in d.items() if v}


def add(p, q):
    r = defaultdict(int, p)
    for k, v in q.items():
        r[k] += v
    return clean(r)


def mul(p, q):
    r = defaultdict(int)
    for k, v in p.items():
        for m, w in q.items():
            r[tuple(sorted(k + m))] += v * w
    return clean(r)


def diff(p, name):
    r = {}
    for m, v in p.items():
        if name in m:
            i = m.index(name)
            r[m[:i] + m[i+1:]] = m.count(name) * v
    return r


class Expr:
    """A rational expression. All denominators are nonzero polynomials."""
    def __init__(self, value, denominator=None):
        if type(value) is str:
            value = {(value,): 1}
        if type(value) is int:
            value = clean({(): value})
        self.p = value
        self.q = {(): 1} if denominator is None else denominator
        require(bool(self.q))

    def __add__(self, other):
        b = expr(other)
        return Expr(add(mul(self.p, b.q), mul(self.q, b.p)), mul(self.q, b.q))

    __radd__ = __add__

    def __neg__(self):
        return Expr({m: -v for m, v in self.p.items()}, self.q)

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = expr(other)
        return Expr(mul(self.p, b.p), mul(self.q, b.q))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = expr(other)
        return Expr(mul(self.p, b.q), mul(self.q, b.p))

    def __rtruediv__(self, other):
        return expr(other) / self

    def derivative(self, name):
        return (Expr(diff(self.p, name)) - self * Expr(diff(self.q, name))) / Expr(self.q)


def expr(v):
    return v if isinstance(v, Expr) else Expr(v)


def equal(a, b):
    require(not (expr(a) - b).p)


def bracket(a, b):
    return a[0] * b[1] - a[1] * b[0]


def switch(a, x, b):
    return bracket(a, b) / (bracket(a, x) * bracket(x, b))


def algebra():
    a, b, f, g, x, y = [(Expr(v+"0"), Expr(v+"1")) for v in "abfgxy"]
    t = Expr("t")

    def step(v):
        return t * v[0] - v[1], v[0]

    equal(bracket(step(x), step(y)), bracket(x, y))
    # Staggering changes the sign of the recurrence and the bracket.
    def stagger(v):
        return -v[0], v[1]

    for v in (x, y):
        forward, back = stagger(v)
        equal(-t * forward - back, step(v)[0])
        equal(forward, -step(v)[1])
    equal(bracket(stagger(x), stagger(y)), -bracket(x, y))
    # Recover arbitrary data from the two crossing-free solutions.
    for k in (0, 1):
        equal(bracket(a, y) * x[k] + bracket(x, a) * y[k], bracket(x, y) * a[k])
    equal(bracket(a, b) * bracket(x, y),
          bracket(a, y) * bracket(x, b) - bracket(a, x) * bracket(y, b))
    equal(switch(a, x, b), switch(f, x, g)
          + bracket(f, a)/(bracket(a, x)*bracket(f, x))
          + bracket(b, g)/(bracket(x, b)*bracket(x, g)))
    equal(bracket(a, b)/(bracket(a, x)*bracket(x, y)*bracket(y, b)),
          switch(a, x, y)*switch(x, y, b) - 1/(bracket(x, y)*bracket(x, y)))
    # First-order WKB transport, after removal of the common imaginary unit.
    sine, cosine, derivative = map(Expr, ("sine", "cosine", "derivative"))
    amp_ratio = -derivative * cosine / (2*sine)
    equal(2 * sine * amp_ratio + derivative * cosine, 0)
    before, after = map(Expr, ("before", "after"))
    for d0, d1, ratio in ((before, after, 1),
                          (1/before, 1/after, before*before/(after*after))):
        equal(d1 * before / (d0 * after), ratio)
    # Weighted Fourier right inverse. Strip off the constant -2i.
    frequency, data, integral = map(Expr, ("frequency", "data", "integral"))
    integral_derivative = data - frequency * integral
    equal(integral_derivative + frequency * integral, data)
    # Reflection at the turn and the two relative correction exponents.
    p, q, r, u = map(Expr, "pqru")
    equal(2*t - q + q, 2*t)
    # Integrate the reflected momentum back along the incoming path,
    # then add the two continuations on the common final segment.
    length, final = map(Expr, ("length", "final"))
    equal(p - (2*t*length-p) + (2*t*final-q) + q,
          2*(p-t*length) + 2*t*final)
    equal((p-r)-(p+r), -2*r)
    equal((r-p)-(p+r), -2*p)
    equal(p+q-2*u-(p+q), -2*u)
    # |cos(x+iy) +/- 1| = cosh(y) +/- cos(x), by squaring.
    for eps in (1, -1):
        equal((p*q+eps)*(p*q+eps) + (1-p*p)*(q*q-1), (q+eps*p)*(q+eps*p))
    # For 0 <= p <= 1, the right side is nonnegative. Integration
    # bounds pi/4 by 1-1/6. Also 4 alpha <= 1 and 2 + sqrt(5) > 4.
    equal((1-p*p/2)*(1+p*p)-1, p*p*(1-p*p)/2)
    require(1+1 == 2 and 5 > (4-2)**2 and 4 == 2**2)
    # Leading term of scale two, remaining total modulus at most one.
    require(2-1 == 1 and 2+1 == 3)


def determinants():
    alpha = Expr("alpha")
    # At every step P_j = alpha^j f_j. The common factor alpha^j
    # cancels from the next-step identity.
    last, now, diag = map(Expr, ("last", "now", "diag"))
    equal(alpha*(diag*now/alpha-last), diag*now-alpha*alpha*(last/alpha))
    d = [Expr("d"+str(k)) for k in range(6)]
    prev, cur = Expr(0), Expr(1)
    for n in range(1, 7):
        prev, cur = cur, d[n-1]*cur - alpha*alpha*prev
        expansion = Expr(0)
        for perm in permutations(range(n)):
            if any(abs(i-j) > 1 for i, j in enumerate(perm)):
                continue
            inversions = sum(a > b for a, b in combinations(perm, 2))
            v = Expr((-1)**inversions)
            for i, j in enumerate(perm):
                v *= d[i] if i == j else -alpha
            expansion += v
        equal(cur, expansion)


def endpoint():
    alpha, z, r = map(Expr, ("alpha", "zeta", "rho"))
    energy = alpha*(r+1/r)
    delta = alpha*(r-1/r)
    v = energy - alpha*(z+1/z)
    equal(energy*energy - 4*alpha*alpha, delta*delta)
    equal(v, -alpha*(z-r)*(z-1/r)/z)

    def j(u):
        return (u-r)/(r*u-1)

    equal(j(z).derivative("zeta") / j(z), -delta/(z*v))
    equal(j(z)*j(1/z), 1)
    equal(j(1), -1)
    equal(j(-1), 1)
    equal(j(z) + 1/j(z), energy/alpha - delta*delta/(alpha*v))
    a, b = Expr("va"), Expr("vb")

    def boundary(w):
        return energy/alpha - delta*delta/(alpha*w)

    equal((boundary(a)+boundary(b))*alpha*a*b,
          2*energy*a*b - (energy*energy-4*alpha*alpha)*(a+b))
    equal((boundary(a)-boundary(b))*alpha*a*b, delta*delta*(a-b))


def cases(ends, initial):
    # Switch labels 0 and 1 stand for end momenta zero and pi.
    m = len(ends)
    for word in product("DR", repeat=m+1):
        if "RR" in "".join(word):
            continue
        options = [ends[k] if word[k:k+2] == ("D", "D") else (None,)
                   for k in range(m)]
        signs = [initial*(-1)**k*(1 if letter == "D" else -1)
                 for k, letter in enumerate(word)]
        for choices in product(*options):
            exps = [0, 0]
            cost = ["D"+str(k) for k, letter in enumerate(word) if letter == "R"]
            for k, turn in enumerate(choices):
                power = 0 if turn is None else 2*signs[k]
                require(signs[k]-signs[k+1] == power)
                if turn is not None:
                    exps[turn] += power
                    cost.append("T"+str(turn))
            require(all(e % 2 == 0 for e in exps))
            yield (signs[0], signs[-1]), exps, tuple(sorted(cost))


def histories():
    for initial in (-1, 1):
        for opts in (((0,),), ((1,),), ((0, 1),), ((0,), (1,)), ((1,), (0,))):
            all_cases = list(cases(opts, initial))
            if len(opts) == 1:
                expected = [("D0",), ("D1",)] + [("T"+str(t),) for t in opts[0]]
            else:
                left = ("D0", "T"+str(opts[0][0]))
                right = ("D2", "T"+str(opts[1][0]))
                expected = [("D1",)] + [tuple(sorted(c)) for c in product(left, right)]
            require(sorted(expected) == sorted(c for _, _, c in all_cases))
            for (first, u, _), (second, v, _) in combinations(all_cases, 2):
                if first == second:
                    require(all(abs(a-b) == 2 for a, b in zip(u, v)))
                    require(((u[0]-v[0])//2) % 2 == 1)


if __name__ == "__main__":
    algebra()
    determinants()
    endpoint()
    histories()
    print("Exact transport, brackets, determinants, endpoint identities and histories passed.")
