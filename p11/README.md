# The census at 5, 7 and 11

These programs check the power permutations and reproduce the full census through 11. Run them in this folder with Python 3.9 or later and a C++17 compiler. All arithmetic is integral. No Python packages, network access or GPU are needed.

## Run

```sh
sh check.sh
```

This checks all three outputs against the text files here. A temporary directory holds the compiled program and newly computed output. The census takes longer than the Python tests and emits progress messages on standard error. Keep assertions enabled. The script uses c++ by default. To use Clang, run `CXX=clang++ sh check.sh`.

For the quick tests alone, run the following.

```sh
sh check.sh quick
```

## Contents

- `newton3.cpp` and `newton3.txt` are the original census program and output from Santiago Pineda Montoya's expanded Hadamard draft. The enumeration covers 5, 7 and 11. A line starting with `s` after the prime gives a representative, its number of associated permutations and the successful phase counts by diagonal type. For each type the columns give weighted counts after the trace and permutation filters, the cubic test, the second coefficient, and then the traces of powers 3 through (p−1)/2. At 11 the last four columns give the table by diagonal type. The final count is 15,730, including 2,420 non-Clifford matrices.
- `newton3_hist.py` and `newton3_hist.txt` are the original auxiliary program and output. It tests the trace condition on all diagonal multisets at those primes, samples 300 cubic identities per prime with a fixed seed, and enumerates the distinct cubic and inverse cubic permutations at 11.
- `periods.py` and `periods.txt` check the exponent count at 93 primes from 5 through 499, then test all 2,420 non-Clifford examples at 11 using the entries of the square and its adjoint. The projective period is 4 throughout. The actual periods are 4 for 220 matrices and 44 for 2,200 matrices.

The second and third programs are checks of specific parts of the argument. Exhaustiveness at 11 relies on the C++ enumeration. No asymptotic result depends on these computations.
