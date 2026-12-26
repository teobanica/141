# The census at 13

The calculation in this folder covers all permutation and phase pairs at 13.

## Claim and normalization

Take $p=13$, let $w$ be a primitive thirteenth root of unity and put
$$
H_{ij}=w^{i\sigma(j)+\tau(j)},\qquad U=H/\sqrt{13}.
$$
Here $\sigma$ permutes the field and $\tau$ is field-valued with $\tau(0)=0$.
The enumeration gives $U$ of finite order exactly for
$$
\sigma(j)=aj+b,\qquad \tau(j)=cj^2+dj,\qquad a\ne0.
$$
This gives $156\cdot169=26\,364$ normalized matrices. Their finite order follows also from the Clifford construction. The search excludes every other pair.

## Running the checks

Use a C++17 compiler supporting unsigned 128-bit integers, such as recent GCC or Clang. Leave assertions on. From the `code141/p13/` directory run

    sh check.sh quick
    sh check.sh

The quick version recomputes the permutation orbits, checks the algebra and compares the first 37 triangular cases with the stored results. The full command also checks all 10,026 orbits against counts.txt. It can take a long time on one core. For example, with GCC and OpenMP on a compatible Linux system one can use

    OMP_NUM_THREADS=8 CXX=g++ OPENMP=-fopenmp CXXFLAGS="-std=c++17 -O3 -march=native" sh check.sh

The scalar calculation needs no vector instructions. A byte lookup accelerates one power sum on processors with AVX-512 VBMI. The values used as indices never exceed 60. The two diagonal batches run serially. Files are created in a temporary directory.

## The reduction

All equations in the phase search are over the field of order 13. Write $x_i=i$, $y_i=\sigma(i)$, $b_i=x_i y_i+\tau(i)$ and $\langle f,g\rangle=\sum_i f_i g_i$. Powers and products of functions are pointwise.

With $v(w-1)=1$ we have $v(13)=12$. Finite order implies $v(\operatorname{Tr}H^k)\ge 6k$. Indeed the normalized eigenvalues are roots of unity. The same lower bounds hold for the characteristic coefficients $e_k$. For $1\le k\le 6$ one can pass between the two systems by Newton identities. The remaining coefficients follow by reciprocal symmetry since $HH^*=13I$. Only necessity is needed to exclude cases here.

The first two coefficients imply $\langle x,y\rangle=\sum_i\tau(i)=0$. They also imply
$$
 2 X_1Y_1+AB=0,\qquad A=\langle x^2,y\rangle,\quad B=\langle x,y^2\rangle,
$$
where $X_j=\langle x^j,\tau\rangle$ and $Y_j=\langle y^j,\tau\rangle$.
The first trace test is equivalent to $\sum_i b_i^j=0$ for $1\le j\le5$.

**Permutations.** orbits.cpp fixes $\sigma(0)=0,\sigma(1)=1$ temporarily by an affine change on the output. Of the $11!$ permutations, exactly 3,071,563 have $\langle x,y\rangle=0$. Combine affine changes on both sides and inversion, as in the paper. The lexicographically least representative is kept in each orbit. Its weight is 156 times the number of distinct permutations in its orbit fixing 0 and 1. This gives 10,026 representatives with total weight 479,163,828. The first two characters of the tag from orbits.cpp indicate which of $A$ and $B$ are nonzero. When $A=0$ and $B\ne0$, triangular.cpp replaces the permutation by its inverse, exchanging these two moments. The last four characters give the coranks of the blocks of sizes 2 through 5.

**Triangular search.** For 10,008 representatives, triangular.cpp uses the following way to turn the bordered determinants into successive equations in one variable. Put
$$
 B_r=(\langle y^a,x^b\rangle)_{1\le a,b\le r},\qquad
 C=\tfrac12\langle\tau,\tau\rangle.
$$
For $2\le r\le5$ the leading coefficient of $e_{r+1}$ at valuation $r(r+1)/2+2$ is, up to a nonzero factor,
$$
 J_r = C\det B_r-X_{[r]}^t\operatorname{adj}(B_r)Y_{[r]}.
$$
The required valuation is higher, so $J_r=0$. The formula is valid even for singular $B_r$. Here $X_{[r]},Y_{[r]}$ are the first $r$ entries of the moment vectors.

Every normalized zero-sum phase has a unique expression
$$
 \tau(x)=\sum_{j=1}^5 u_j x^j + z x^6 - \sum_{j=1}^5 X_j x^{12-j}.
$$
Indeed the polynomial of degree at most 12 has zero constant and zero top coefficient, and the sum of the twelfth powers is $-1$. Thus
$$
 C=\sum_{j=1}^5 X_j u_j-z^2/2.
$$
Fix $X_1,\ldots,X_5$. All the $Y_a$ are now affine functions of the remaining six unknowns. For $j\le r$ the coefficient of $u_j$ in $Y_{[r]}$ is column $j$ of $B_r$. Hence the terms in $u_1,\ldots,u_r$ cancel from $J_r$ by the adjugate identity.

Solve $J_5=0$ for $z$ by checking all 13 field values. Then $J_4,J_3,J_2$ successively give linear equations for $u_5,u_4,u_3$. The cubic test gives a linear equation for $u_2$ because $\langle x,y\rangle=0$. Finally $\sum b_i^2=0$ is linear in $u_1$. Whenever the coefficient vanishes, retain either all 13 choices or none, according to the constant. This step is essential for the singular cases. In this version all 13 candidates for the top equation are tested, including when the equation vanishes identically.

Check the third, fourth and fifth power sums, then $e_2$ and the traces. In the 10,008 orbits the numbers of phases after the triangular equations, the first trace, and the second coefficient are respectively 71,303,748,932, 349,671,334 and 689, before weighting. None survive all tests.

**Direct search.** For the 18 other representatives, listed explicitly in both source files, diagonals.cpp uses the four diagonal types instead. This partition is a runtime choice. These cases include the identity and cases with many vanishing coefficients. Up to translation the possible multisets of diagonal exponents are

- thirteen zeros,
- each element once,
- zero once and each member of one nonzero square class twice,
- zero seven times and each member of one nonzero square class once.

For the last two types the center is unique. Ordering the centered multiset and translating its first entry to zero produces each normalized diagonal once. Both signs are used. The program can work before that translation since a common phase is irrelevant. Each representative has 676,067,041 candidates. The cubic test is followed by the second coefficient test and the traces of powers 3 through 6.

**Exact final tests.** For $i<j$, add one to bin $b_i+b_j$ and subtract one from bin $b_i+b_j-(i-j)(y_i-y_j)$, taking indices modulo 13. All bins must agree modulo 13 for $v(e_2)\ge12$. There are only 78 pairs, so unsigned byte counts for each of the positive and negative histograms cannot carry. For traces, count closed walks according to their exponent $s$, giving $c_s$. Eliminate $w^{12}$ and substitute $w=1+\pi$. The coefficient at $\pi^j$ is
$$
 q_j=\sum_{s=j}^{11}\binom{s}{j}(c_s-c_{12}).
$$
The valuations $j+12v_{13}(q_j)$ of the nonzero terms are distinct modulo 12. Check each against $6k$. Modulo $13^3$ suffices for $k\le6$. No floating point eigenvalues are used.

## Reading the results

Each line of counts.txt has six integers. The first is the zero-based orbit index, the second is the orbit weight, and the last is the number of normalized finite-order phases for a single permutation. The three middle counts in columns 3 through 5 refer to the triangular equations, first trace and second coefficient for the triangular search. For the direct search they refer to the diagonal list, cubic test and second coefficient. Only the final column is used for the weighted total.

The 18 direct rows have totals 12,169,206,738, 1,596,581,095, 3,716 and 169 before weighting. The only survivor row is the identity with weight 156. The stored counts were collected in parallel batches. The supplied drivers consolidate those batches. validate.cpp checks the six equations by direct determinant expansion at two sampled phases in every orbit, and checks all 169 quadratic phases at the identity. It checks the top equation on those samples by testing its discriminant or its constant form, as appropriate. The corank counts for $B_5$ at coranks 0 through 5 are 9,000, 995, 25, 5, 0 and 1. exact.cpp independently checks 10,000 leading coefficient identities using trace powers and Newton identities. Those sampled checks complement the exhaustive enumeration.
