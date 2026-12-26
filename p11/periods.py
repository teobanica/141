"""Exact checks for power permutations and periods at 11, using only the Python standard library."""
from collections import Counter
from math import gcd, isqrt


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def order(x, n):
    t = x
    for r in range(1, n):
        if t == 1:
            return r
        t = t*x % n
    raise ArithmeticError("nonunit")


def test_count(p):
    """Compare direct membership with the kernel count on the 2-primary part."""
    n = p - 1
    units = {x:order(x,n) for x in range(1,n) if gcd(x,n) == 1}
    direct = sorted((-x) % n for x,r in units.items()
                    if r % 2 == 0 and pow(x, r//2, n) == n-1 and x != n-1)
    two = [x for x,r in units.items() if r & (r - 1) == 0]
    odd = sum(r % 2 for r in units.values())
    require(odd * len(two) == len(units), "group decomposition")
    k, total = 1, 0
    while k < len(two):
        image = Counter(pow(x, k, n) for x in two)
        if n-1 in image:
            total += image[1]
        k *= 2
    require(odd*total == len(direct)+1, ("exponent count",p))
    if p % 9 == 1:
        require(len(direct) >= 2, ("two exponents", p))
    return direct


def check_eleven():
    """Compute H^2 by exponent histograms and compare to its adjoint.

    H^4 = 11^2 w^q I iff H^2 = w^q (H^2)^*, since HH^* = 11 I.
    Counts in corresponding entries both sum to 11, so equality at w
    is equality of all 11 counts (their difference must be constant).
    A nonzero off-diagonal entry of H^2 excludes scalar square.
    Thus the projective period is 4 and the scalar w^q fixes the order.
    """
    p = 11
    ix = range(p)
    seen, periods = set(), Counter()
    for d in (3,7):
        for a in range(1,p):
            for b in ix:
                base = [a*pow(j+b,d,p) % p for j in ix]
                for c in ix:
                    sigma = tuple((base[j]+c) % p for j in ix)
                    require(sigma not in seen and len(set(sigma)) == p, "permutation")
                    seen.add(sigma)
                    tau = [(b*(base[j]-base[0])-c*j) % p for j in ix]
                    require(tau[0] == 0, "normalization")
                    h = [[(i*sigma[j]+tau[j]) % p for j in ix] for i in ix]
                    hs = [[[0]*p for j in ix] for i in ix]
                    for i in ix:
                        for k in ix:
                            for j in ix:
                                hs[i][j][(h[i][k]+h[k][j]) % p] += 1
                    require(any(i != j and len(set(hs[i][j]))>1
                                for i in ix for j in ix), "scalar square")
                    q = -4*a*pow(b,d+1,p) % p
                    for i in ix:
                        for j in ix:
                            for t in ix:
                                require(hs[i][j][t] == hs[j][i][(q-t) % p],
                                        "fourth power")
                    periods[4 if q == 0 else 44] += 1
    require(periods == {4:220,44:2200}, "period counts")
    print("p = 11, distinct permutations:", len(seen))
    for k in sorted(periods):
        print(f"  period {k}: {periods[k]}")


if __name__ == "__main__":
    primes = [p for p in range(5, 501) if all(p % x for x in range(2, isqrt(p)+1))]
    for p in primes:
        D = test_count(p)
        if p <= 23:
            print(f"p = {p}, D = {D}")
    print("Exponent counts checked for", len(primes), "primes from 5 through 499.")
    check_eleven()
