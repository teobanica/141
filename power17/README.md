# Power permutations at 17, all phases

The complete search covers all six nonaffine power exponents with zero mixed moment. It does not assume symmetry of the phase. The remaining exponents 1 and 15 are dealt with in the proof.

Run `sh check.sh quick` with Python 3.8+ and GCC or Clang supporting C++17. This verifies the filter identities symbolically using only the standard library, then compares them to principal minors on 120 sample lists per type and exponent with the first phase moment zero. Type 0 has only one list. Assertions must be enabled.

Run `OPENMP=-fopenmp OMP_NUM_THREADS=4 sh check.sh full` to regenerate and compare `power17.txt`. Omit `OPENMP=-fopenmp` for a sequential build. The code selects AVX512BW when detected by the compiler with the native target. A scalar version is available with `-DPORTABLE` and can take much longer. A standalone executable accepts two optional integers, a sample size (0 for all splits) and an exponent (0 for all exponents). Sampling is for development only.

The columns of `power17.txt` are exponent, diagonal type, joined pairs, survivors after the fourth and sixth coefficient tests, survivors after the additional fifth coefficient test, survivors of the signed count test, and survivors of all exact trace tests. Only the first two columns label cases. All counts include the reductions in the theorem. No orbit weights are applied.

## Verifying the filters

The expansion in the paper uses moments M(r,j) = sum of i^r tau(i)^j / j!. In `formulas.py`, the constant moment M(r,0) is -1 for positive r divisible by 16 and zero otherwise. M(0,1) and M(1,1) vanish by the mixed and cubic constraints. For D=d+1, expansion of sum b(i)^2 = 0 with b(i) = i^D + tau(i) gives M(0,2) = [d=7]/2 - M(D,1). This last identity is used only on the four diagonal types. The script reduces positive exponents modulo 16 into 1 through 16, separately retaining exponent zero.

The three C++ functions fourth, sixth and fifth are respectively -2 times the fourth coefficient of E2, twice the sixth coefficient of E3 minus [d=7] times half of fourth, and 6 times the fifth coefficient of E2. These combinations preserve the simultaneous vanishing conditions. The Python script implements the same three formulas and verifies them by a separate determinant expansion.

## Exact integer arithmetic

In the vector path each sum of two partial moments is between 0 and 32. The fourth expression includes a harmless increase of 136 = 8 times 17 at d=7, so its final value is nonnegative and below 6000. For the sixth expression the difference of products is increased by 1360, giving z between 336 and 2384. Replace it by the sum of its low and high bytes, which is congruent since 256 is 1 modulo 17. At d=5 the term involving a negative product is increased by 370 times 17. The final expression is nonnegative and below 17000. Intermediate unsigned 16-bit additions, multiplications and subtractions are modulo 65536. The final bounds ensure the vector results represent the desired nonnegative integers. For such an integer n, divisibility by 17 amounts to testing that n times the inverse of 17 modulo 65536, reduced to 0 through 65535, is at most 3855. The inverse is -3855 and 17 times 3855 is 65535.

All exact walk counts are bounded by 17^8. Each transformed trace coefficient is bounded in magnitude by 16 times 6435 times 17^8, well within a signed 64-bit integer. No floating point arithmetic enters the calculation.
