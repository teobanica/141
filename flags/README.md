# Independent checks of the flag and border formulas

From the `code141/` directory run `sh flags/check.sh`. Both modes use the same checks. The Python code needs only the standard library. The orbit generator is the one in p13/.

The simultaneous bases in check.py use increasing power flags and orthogonal opposite pairs. The two-coordinate masks count the cases with invertible size-two block. The remaining cases use inclusion-exclusion on coordinate vanishing and finite cyclic convolution. These counts concern the initial equations only. Comparison is against the first count for each of the 10,008 triangular orbits. The 18 directly enumerated orbits used different tests in the original calculation. Their additional flag count is printed separately.

The six degree pairs in interior.py are tested on four regular permutations at 17. Truncated expansions through order three suffice after dividing the eigenvector rows by t to the power min(a,j). The code uses w=exp(t) modulo t^16. The tests are consistency checks accompanying the proofs.

The interior.py test also compares 60 second residues at indices 3 through 7 against independent expansions. The bounds.py script sums over all side assignments at each top degree to check the arithmetic in Corollary 10.5. Its output is an upper bound per regular graph.
