# Finite order at seventeen

These programs test the reflection and interchange symmetries and count the permutation orbits satisfying the mixed moment condition. The unrestricted finite-order count at 17 remains open. The proof for affine permutations is independent of the programs.

## Reproducing the computation

On macOS or Linux with a C++17 compiler and a POSIX shell, enter the `code141/p17/` directory and run

    sh check.sh

This compiles the five sources in a temporary directory, runs the checks, and removes that directory. The interchange calculation uses four independent processes. No additional libraries, data, account or network access are required. The faster command

    sh check.sh quick

checks the orbit counts, the reflection search and the sampled determinant identities. It skips the exhaustive interchange search. Leave assertions enabled. The ordinary C++ implementation was tested on Linux. No Apple hardware was used in the test.

## Scope of the counts

1. **orbits.cpp** counts the permutations with zero mixed moment, up to left and right affine composition and inversion. The counts at 5, 7, 11, 13, 17 are 1, 2, 173, 10026, 141425168. See orbits.txt. These are counts of permutation orbits before assigning phases.
2. **reflection.cpp** imposes odd permutation and even phase. It first fixes the image of 1, then takes the least representative under scaling and inversion. The weight of a representative restores those identifications. It uses both the ordinary trace and the trace after reflecting the rows. See reflection.txt. Its p=11 control recovers all 20 centered exotic power examples. At 17 the test leaves precisely the 272 centered Clifford pairs.
3. **involutions.cpp** enumerates involutions with at least one transposition, zero mixed moment and one chosen transposition normalized to (0,1). It keeps the least permutation under affine conjugation. There are 46057 representatives. Each output row records the number of transpositions, orbit weight and 17 images. The shell script checks the total weight 12,487,503 and the 177,451,430,377 diagonal lists before the linear filters.
4. **swap.cpp** tests invariant diagonals on those representatives as explained in the paper. For each grouping it eliminates a common nonzero multiplier by the first inhomogeneous equation if one exists. The remaining linear equations can be reduced modulo the all-ones vector because the eight nonzero squares sum to zero. The tests following these equations are exact. A group of eight positions is assigned permutations of the nonzero squares with the first fixed at 1. Restoring the multiplier includes the nonsquares. The expression for every survivor is checked and the final script verifies all 17 coefficients occur.
5. **verify.cpp** checks the linear reductions on sampled borders at every involution representative by computing the original determinants. This is a separate check on the formulas used to prune the exhaustive search.

## Counting permutation orbits

Write A=p(p-1). The group has order 2A². Burnside's lemma applies to the permutations with mixed moment zero because affine coordinate changes multiply that moment by the product of the slopes. The sums of the coordinates vanish and inversion preserves the moment.

The first subset recursion in orbits.cpp counts all permutations with each value of the mixed moment. Assign the last available position its image j and add the product of that position and j. A second recursion chooses the least remaining i and makes it fixed, contributing i², or pairs it with j, contributing 2ij. This counts involutions with each moment.

For the subgroup preserving both axes a fixed graph intertwines two affine maps. The identity pair contributes the full zero-moment count. Two nonzero translations contribute p(p-1)² in total. For two dilations of the same order d>1, center each at its fixed point. On the nonzero points each map has n=(p-1)/d cycles of length d. There are d^n n! ways of matching the cycles and choosing offsets. Different orders cannot intertwine. Unless the slopes multiply to 1, the mixed moment automatically vanishes. For inverse slopes, matching cycles with starting points u and v contributes duv to the moment. The smaller subset recursion counts all such matchings with moment zero.

For a group element exchanging the two axes, the fixed graph equation becomes a square-root equation for a permutation after affine composition. There are A choices of one affine map for each product. The identity product contributes the zero-moment involutions. A nonzero translation has a unique square root, also a translation. For a product with slope of even order d>1, a root pairs the d-cycles, with d possible offsets per pair. Its mixed moment vanishes automatically. For the control primes with odd d, a single d-cycle may also have its own square root.

At 17 the two fixed-point sums are 20922994292992 and 3404965632. Their sum divided by 147968 gives 141425168. The initial moment grid for a direct extension of the thirteen calculation would have 58032215765922064 entries, before pruning and special cases. The runtime depends on the later tests and on how early they can be applied.
