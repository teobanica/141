# Quadratic phases in the two coordinates at 17

The hypothesis is tau(x) = A x² + B y² + L x + M y + constant, y = sigma(x). There is no restriction on sigma. Parameter tuples on a representative are counted with multiplicity if the functions are linearly dependent. The identity is settled analytically. The result does not give an exhaustive search for arbitrary decorated graphs.

Run `sh check.sh` to test the formula on 48 small independent examples, recompute the principal minors on each saved graph, certify canonical representatives, sum their orbit sizes, and test the 217,211,533 candidate coefficient tuples by exact arithmetic. The linear second moment removes whole subsets of L,M before the bin and walk tests. No Python packages are required. The direct check uses Newton identities and integer cyclic group ring powers through (p-3)/2.

## Regenerating the list

Run `CUDA_ARCH=sm_86 sh gpu.sh` with a compatible NVIDIA GPU and nvcc. Set CUDA_ARCH to the target architecture as needed. On a Windows x64 developer command prompt, use

    nvcc -O3 -arch=sm_86 -std=c++17 separable.cu -o sep.exe
    sep.exe >new.txt 2>run.txt
    cl /EHsc /std:c++17 /O2 finish.cpp
    finish.exe <new.txt

Do not disable assertions. The full GPU run used CUDA 12.9 and an RTX 3050 Laptop GPU. The Windows CRLF form of reps.txt had SHA-256 180a63c25df7a67b15d5966bb4a85951a19f9ec66b40d483b0586d823ccb9cfb. The copy here has LF line endings. The optional pair of numeric arguments on sep selects a half-open range of masks for diagnostics. Only the default complete output is accepted by finish.cpp.

The first row of reps.txt records the two endpoints 0,6435, the number of opposite first-moment matches, the count after minors 4 and 5, the count after the disjunction, and the number of canonical representatives. Each subsequent line encodes one permutation using 0,...,9,a,...,g. The graph coordinates fix 0 and 1. We enumerate 8! and 7! orderings per image set, using index 1 on the left. The reference total 76,922,108,913 also equals the independent unrestricted graph count at 17 from p17/orbits.txt divided by 17 times 16.

The GPU 4-by-4 expansion uses inputs in [0,32] and has absolute value at most 24 times 32^4, below 2^31. The 5-by-5 expansion reduces each cofactor modulo 17 before multiplication. Its last cofactor vanishes by the previous test. The later elimination records which columns have been selected as leftmost pivots. The first k rows have a nonsingular leading block exactly when their pivot set is 0,...,k-1. CPU code independently uses partial row pivoting. Buckets, array capacities and uniqueness are checked. GPU output is sorted. Class 0 allows all products AB, class 1 requires 8, class 2 requires 10. In each line the tuple count is followed by survivor counts at lengths 1 through 8.
