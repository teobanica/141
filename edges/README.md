# Separated phases over the field of order 17

This directory accompanies Theorem 11.8. The two searches place the larger degree on the first axis. They include every admissible permutation, even when several mixed minors vanish. All counts are for coefficient tuples before quotienting out nonunique representations. The affine graph is settled separately in the paper. Nothing in this directory tests arbitrary phases on every graph.

## CPU verification

From this directory run `sh check.sh`. The program verify.py cross-checks three graph histograms, the graph counts for each branch and the exact witnesses. The programs walk.py and fifth.py form characteristic coefficients by integer arithmetic in the cyclic group ring and compare them with the formulas of Propositions 11.5 and 11.7. Their deterministic tests include graphs on which the first mixed moment need not vanish. Run `python3 -B trace.py` for a separate walk evaluation on the saved quartic survivors. This test requires only Python and the 96 lines of hits.txt.

## CUDA reproduction

From this directory run `sh gpu.sh`. Requirements are a POSIX shell, nvcc, a C++17 host compiler and a compatible GPU. The default target is sm_86. Set CUDA_ARCH as needed. Keep assertions enabled. Runs used a GeForce RTX 3050 Laptop GPU with CUDA 12.9. On Windows the individual nvcc commands also work in an x64 developer command prompt. Use command prompt redirection to plain text.

1. select.cu regenerates the 64-mask histogram, selects the union of the two sets of graph restrictions in the paper, sorts within successive batches of eight image sets and writes 2,045,910 records of 17 bytes each to q.dat. Its size is 34,780,470 bytes. The SHA-256 is a1f54f795761c54e7c6ab3cc17babee84a9946b9386ee7d8bb88f206541d6a87.
2. The historical count-only program filter.cu produced filter.txt. It returns 1 if there are any hits, as in this run. The reporting variant replay.cu prints the hits in addition to the same counters. The original reporting run used zero-based records [985088,1050624), the only interval contributing hits in the count run. Its full output is replay.txt. The sorted hit lines are hits.txt. The reproduction script runs the reporting version on the entire file instead and compares both the three count rows and all hit lines. It returns zero on an ordinary run. Order of printed witnesses can vary.
3. fifth.cu includes tower.inc and regenerates every representative, streaming batches directly to the phase tests. It checks the graph count, weight and buffer limits. An unexpected survivor would cause a nonzero exit status. The two final rows in fifth.txt are the phase counters. The large graph lists are regenerated in a temporary directory.

The rows in filter.txt record opposite degree, oriented nonaffine graphs, partial tuples, after the cubic relation and compatibility at k=4, after imposing the remaining test at k=6, second power sum, third power sum, complete first trace and signed bin test. Each printed hit gives the permutation and diagonal exponents as 17 consecutive two-digit residues. The input phase is recovered by subtracting x times the permutation value.

The last two rows of fifth.txt record branch (0 for F=0, 1 for nonzero F), partial tuples, completed tuples, third power sum, complete first trace and signed bin test. A completed tuple includes F and M and passes the k=5 condition and the second power sum. The number of tuples can increase at steps that add coefficients.

The executable kernels use exact modular arithmetic. At most 17^6 tuples per fixed leading coefficient and branch enter an individual thread counter in the quintic kernel. In the quartic kernel a thread fixes two coefficients and has at most 17^6 choices left. Aggregate counters use unsigned 64-bit integers. The Python scripts use arbitrary precision integers.

The program divisor.py uses the same independent integer-walk method on 136 instances of Corollary 11.4 for p in {7, 11, 13, 17, 19}. In 121 cases the predicted residue is nonzero. This includes degrees as large as p-1. The GPU sources are preserved byte for byte. The header comment in select.cu was inherited from the earlier graphs.cu source. The correct build command for this file is the one in gpu.sh.
