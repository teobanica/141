# Permuted Fourier matrices and finite order unitaries

Teo Banica and Santiago Pineda Montoya · Code for Paper I · 26 December 2026

Reproducibility materials for the preprint. DOI: https://doi.org/10.5281/zenodo.25665560

## Manuscript

This folder is named `code141/` in the numbered distribution. It corresponds to `code/` in the paper and the Zenodo release. See [Hexagon 2612.08615v1](https://hexagonmath.org/2612.08615v1) and the [companion paper](https://doi.org/10.5281/zenodo.25665562).

From the parent folder, run `pdflatex 141.tex` three times. The source is self-contained and requires no shell escape. The supplied PDF was compiled with pdfTeX 1.40.26. Different TeX installations can produce different bytes.

The source embeds a copy of the original Content Credentials from the [standalone Zenodo PDF](https://zenodo.org/records/25665560/files/Fourier_Finite_Order_Final.pdf). The file `zenodo-25665560-original.c2pa` in the compiled PDF documents that specific original. It does not sign the recompiled document.

## Reproduction

Extract the archive and open the `code141/` directory beside the manuscript. Run the quick checks or the full calculation from that directory. Keep assertions enabled. Both modes need a POSIX shell, standard command-line utilities including diff, Python 3.9 or newer and a C++17 compiler with 128-bit integer support. The Python programs use the standard library.

```sh
sh check.sh quick
sh check.sh full
```

With GNU C++ and OpenMP, parallel searches can be enabled using the following command.

```sh
CXX=g++ OPENMP=-fopenmp OMP_NUM_THREADS=4 sh check.sh full
```

The classification at 11 and 13 concerns normalized pairs with the scalar phase removed. At 17 the program deals with symmetries and specific families. The general count remains open in Question 11.9. The slope and probability theorems have proofs independent of these enumerations.

The quick run checks all 75,000 normalized pairs and, separately, all 75,000 symmetric matrices at 5. It verifies the period and diagonal data through 11, all stored totals and 37 triangular orbits at 13, and representative, determinant, residue and trace calculations at 17. It reads the archived quadratic representatives. The affine tests use exact traces and finite differences.

Full CPU mode also repeats the census at 11 and 13, the symmetry searches and the power enumeration at 17. Three separate commands regenerate the larger reference searches. They require a compatible NVIDIA GPU, the CUDA toolkit and a supported host compiler.

```sh
sh quad17/gpu.sh
sh degree17/gpu.sh
sh edges/gpu.sh
```

The archived device calculations used a GeForce RTX 3050 Laptop GPU and CUDA 12.9. The intermediate stream in degree17 is represented by a digest, a sample and the full histogram. Its regeneration uses the second command above. Earlier logs in validation document specific runs. The quick CPU checks alone cannot certify exhaustive generation of these lists.

## Files by result

The numbers are those of the accompanying manuscript. Some programs check a formula on a finite sample and some supply a complete finite enumeration. The individual directory guides give the ranges and outputs.

| Source or guide | Items | Calculation |
| --- | --- | --- |
| [audit.py](audit.py) | 1.3, 3.4, 7.3 | Direct counts at 5 and weighted totals at 13. |
| [affine.cpp](affine.cpp) | 3.1 | Independent walk and degree checks at 5, 7, 11, 13 and 17. |
| [p11](p11/README.md) | 5.2, 2.2 | Census at 5, 7 and 11. Orders 4 and 44 for the exotic pairs at 11. |
| [p13](p13/README.md) | 7.1, 7.2, 7.3 | Triangular and direct enumeration of the 10,026 representatives at 13. |
| [p17](p17/README.md) | 8.2 | Orbit counts and the reflection and interchange tests at 17. |
| [power17](power17/README.md) | 8.3 | All phases for power permutations at 17. |
| [quad17](quad17/README.md) | 9.1, 9.2 | Quadratic coefficients, representative list and CPU phase tests. |
| [flags](flags/README.md) | 9.3, 9.4, 10.1, 10.4, 10.5 | Moment flags at 13 and 17, interior residues and their phase bounds. |
| [higher](higher/README.md) | 10.6, 10.7, 10.8 | Simultaneous residues and normalized eigenline lifts through precision 18. |
| [degree17](degree17/README.md) | 11.1, 11.2 | Leading residues, cubic phases and the one-sided quartic case. |
| [edges](edges/README.md) | 11.3, 11.4, 11.5, 11.6, 11.7, 11.8 | Quartics on both sides and quintics opposite degree at most two. The final upper bound is 74,994,752 phases per regular graph. |

## Verification

The transcript in [validation/quick.log](validation/quick.log) records a successful quick run of this package on Linux using Python 3.12.16 and GNU C++ 14.2. Other logs in validation are inherited records from the consolidated study. The split was checked with the quick command. The longer searches were not rerun for the split.

[Results.tsv](Results.tsv) maps numbered statements to pages, source lines, explicit references and relevant tests. The entries reproduce the hypotheses as part of each statement. A link to a test does not make an analytical proof depend on the test. The references column records explicit citations and links, not a complete logical dependency closure.

Run the integrity check from the directory containing this README before changing any file.

```sh
sha256sum -c SHA256SUMS
```
