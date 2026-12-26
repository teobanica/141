"""Small direct checks and arithmetic of the published counts. No external modules."""
from itertools import permutations, product
from math import factorial
from pathlib import Path


def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def small_cases():
    # Use the sum of the diagonal exponents for the first trace at 5.
    # For the second trace count all 25 ordered pairs with each exponent.
    # Neither the diagonal classification nor permutation orbits are needed.
    finite = 0
    for s in permutations(range(5)):
        for t in product(range(5), repeat=4):
            tau = (0,) + t
            if sum(i*s[i]+tau[i] for i in range(5)) % 5:
                continue
            bins = [0]*5
            for i, j in product(range(5), repeat=2):
                bins[(i*s[j]+j*s[i]+tau[i]+tau[j]) % 5] += 1
            if any((v-bins[0]) % 5 for v in bins):
                continue
            check(all((s[i]-s[0]-i*(s[1]-s[0])) % 5 == 0 for i in range(5)), s)
            check(all((tau[i+3]-3*tau[i+2]+3*tau[i+1]-tau[i]) % 5 == 0
                      for i in range(2)), tau)
            finite += 1
    check(finite == 500, finite)
    print("All 75,000 normalized pairs at 5 tested directly. Exactly 500 pass.")


def symmetric5():
    # Proposition 3.4 parametrizes every symmetric matrix once. Test the
    # first two traces directly in these coordinates.
    total = finite = 0
    for tail in permutations((2, 3, 4)):
        x = (0, 1) + tail
        for a in range(1, 5):
            for f in product(range(5), repeat=5):
                total += 1
                e = [[(a*i*j + f[i] + f[j]) % 5 for j in x] for i in x]
                if sum(e[i][i] for i in range(5)) % 5:
                    continue
                bins = [0]*5
                for row in e:
                    for z in row:
                        bins[(2*z) % 5] += 1  # e[i][j] + e[j][i] by symmetry
                if any((v-bins[0]) % 5 for v in bins):
                    continue
                finite += 1
    check((total, finite)==(75000, 3000), total, finite)
    print("At 5, 3,000 of 75,000 symmetric matrices have finite order.")

def count13():
    # Check every row and sum each branch separately. The identities of the
    # 18 direct orbits match the sets in triangular.cpp and diagonals.cpp.
    direct = {0, 2, 3, 14, 15, 1631, 4535, 4740, 9971,
              438, 519, 555, 667, 2345, 4799, 5122, 7896, 9218}
    subtotals = [[0]*6 for _ in range(2)]
    weighted = 0
    path = Path(__file__).resolve().parent / "p13" / "counts.txt"
    rows = path.read_text(encoding="ascii").splitlines()
    check(len(rows) == 10026, len(rows))
    for i, row in enumerate(rows):
        n, weight, stage1, stage2, second, survivors = map(int, row.split())
        check(i == n and weight > 0 and weight % 156 == 0 and
              (2*156**2) % weight == 0, row)
        check(stage1 >= stage2 >= second >= survivors >= 0, row)
        check(survivors == (169 if n == 0 else 0), row)
        if i in direct:
            check(stage1 == 1+factorial(12)+2*factorial(13)//64+
                  2*factorial(13)//factorial(7), row)
        for j, v in enumerate([1, weight, stage1, stage2, second, survivors]):
            subtotals[int(i in direct)][j] += v
        weighted += weight*survivors
    check(subtotals[0] == [10008,478889892,71303748932,349671334,689,0], subtotals)
    check(subtotals[1] == [18,273936,12169206738,1596581095,3716,169], subtotals)
    check(sum(v[1] for v in subtotals) == 479163828 and weighted == 26364, weighted)
    print("All 10,026 stored rows at 13 checked. Weighted total 26,364.")


if __name__ == "__main__":
    small_cases()
    symmetric5()
    count13()
