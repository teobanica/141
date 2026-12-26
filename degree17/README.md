# Separated phases over the field of order 17

Theorem 11.1 is a symbolic leading coefficient formula. Theorem 11.2 combines it with a graph and phase enumeration. The files cover both cubic coefficients, both quadratic coefficients and both linear coefficients. They also cover quartic, cubic, quadratic and linear coefficients on one side with a linear term on the other. A constant scalar is immaterial.

## CPU

From this folder run **sh check.sh**. The script reconciles the graph weights with the Burnside count, recovers the job counts from the minor masks, checks the totals, evaluates 78 exact cyclic group ring examples of the residue formulas, and compiles a separate scalar audit. The audit computes each minor by summing over permutations and loops over all linear coefficients for every surviving nonlinear assignment on the first 64 graphs. It does not use the line or cubic parametrization of the CUDA version. It samples the phase search, without certifying the remaining graphs independently.

## Full GPU regeneration

Run **sh gpu.sh** in a POSIX shell with Python 3, nvcc, a supported C++17 host compiler, diff and an NVIDIA device. Set CUDA_ARCH as needed (default sm_86). Leave assertions enabled in all three programs. The reported search was executed on an RTX 3050 Laptop GPU with CUDA 12.9 and Visual Studio 2022. The equivalent commands for a Windows developer shell follow.

```bat
nvcc -O3 -arch=sm_86 -std=c++17 graphs.cu -o graphs.exe
nvcc -O3 -arch=sm_86 -std=c++17 cubic.cu -o cubic.exe
nvcc -O3 -arch=sm_86 -std=c++17 quartic.cu -o quartic.exe
graphs.exe > graphs.out
python -B verify.py graphs.dat
cubic.exe > cubic.out
quartic.exe > quartic.out
cubic.exe 64 > prefix.out
quartic.exe 64 >> prefix.out
```

After normalizing newlines the outputs must match graphs.txt, cubic.txt, quartic.txt and sample.txt. The first 64 records are supplied as integers in sample.in. The shell script compares all outputs and removes the temporary directory on exit. Allow about 160 MB for the intermediate file plus compiler scratch space.

## File layout

* graphs.txt contains mask, orbit count and sum of weights. Bit j-1 means the leading mixed minor of order j is nonzero. The last line gives counts before and after canonicalization, the sum of weights and the size of the selected union. The enumeration covers all 6,435 image sets for the 8+7 split.
* graphs.dat is regenerated on demand. Each record is 17 bytes in input order 0 through 16. Ordering is lexicographic inside successive batches of eight image sets, with sets ordered by integer mask. Its size is 153,378,556 bytes. Its SHA-256 digest is e81aa4f7c8e79bc60d5e952cbfe783d1e41205cdaf9fa526b7fd3c24dbdc4a00.
* cubic.txt lists kind, jobs, nonlinear coefficient assignments after the cubic relation, tuples after the second moment, after the third moment, after the complete first trace, and after each trace level 2 through 8. Kinds 0, 1 and 2 have degree pairs (3, at most 1), (3, 2) and (3, 3). The first two kinds test both orientations. Kind 2 has 16 jobs per graph, one for each nonzero cubic coefficient on the second side. Later trace columns are zero because the signed counts already exclude every remaining tuple.
* quartic.txt gives the number of oriented inputs, nonlinear coefficient assignments and tuples after the second moment, third moment, first trace and signed counts. A nonzero last column causes the program to fail. The input masks and counts for the two orientations are the same as in kind 0.
* sample.txt concatenates the two prefix outputs. Tuples include repeated descriptions of matrices.

The identity graph is handled analytically. The degree restrictions follow from the manuscript. The program makes no claim for unrestricted phases.
