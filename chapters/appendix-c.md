# C · Numerical linear algebra background

[Author-hosted reference, Appendix C](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=675) · Printed pages 661–684. Original study notes and exercises.

## Learning outcomes

- Count flops for vector, matrix-vector and matrix-matrix operations and for solving triangular, diagonal, banded and orthogonal systems, keeping only the dominant term.
- Use the factor-solve method and know the dense costs of LU (2n³/3), Cholesky (n³/3) and LDLᵀ (n³/3), and when each applies.
- Explain how sparsity, bandwidth and ordering change factorization cost (fill-in).
- Solve a 2 × 2 block system by block elimination with the Schur complement, count its cost, and decide when elimination pays off.
- Derive and apply the matrix inversion lemma, and find the general and the least-norm solution of an underdetermined system.

These tools are what make the Newton steps of chapters 9 to 11 cheap: almost all of the work of an interior-point method is solving linear systems.

## C.1 Structure changes cost

For Newton and interior-point methods, linear-system work often dominates. Identify symmetry, bandwidth, sparsity, and repeated patterns before choosing a representation. Storage and data movement can matter as much as arithmetic.

### C.1.1 Estimating arithmetic work

A flop estimate counts scalar floating-point operations, letting you compare dominant orders under stated assumptions. Dense factorization can cost order n³ while applying its factors costs order n² per right-hand side. Neither estimate alone predicts elapsed time.

A **flop** is one floating-point addition, subtraction, multiplication or division. The cost of an algorithm is written as a polynomial in the dimensions, and only the leading term is kept: an inner product costs 2n − 1 flops, written 2n. For a rough time estimate, divide by the machine's sustained flop rate: a dense Cholesky factorization with n = 1000 costs n³/3 ≈ 3.3·10⁸ flops, a fraction of a second at 10⁹ flops per second. Caveats: modern machines are often limited by memory traffic rather than arithmetic, blocked library routines run far faster per flop than naive loops, and sparse codes spend much of their time on indexing. Flop counts are for comparing algorithms of different orders (n³ versus n²), not for predicting run time to within a factor of two.

### C.1.2 Matrix-vector cost reflects nonzeros

A dense m-by-n product costs order mn, but sparse multiply scales with stored entries plus the cost of producing the output. Diagonal matrices are simpler still: applying an n-by-n diagonal map requires n scalar multiplications. Check the cost of transformations too; a sparse input can produce dense intermediates.

| operation | dense cost | notes |
|---|---|---|
| x + y, αx (x ∈ Rⁿ) | n | |
| xᵀy | 2n | n multiplies, n − 1 adds |
| y = Ax, A ∈ R^{m×n} | 2mn | an inner product per row |
| y = Ax, A sparse with N nonzeros | 2N | |
| y = Ax, A = UVᵀ with U ∈ R^{m×p}, V ∈ R^{n×p} | 2p(m + n) | compute Vᵀx first, never form A |
| C = AB, A ∈ R^{m×n}, B ∈ R^{n×p} | 2mnp | |
| AᵀA, A ∈ R^{m×n} | mn² | symmetric: compute half |
| A + B (m × n) | mn | |

Order of evaluation matters: for A, B ∈ R^{n×n}, (AB)x costs 2n³ + 2n² flops but A(Bx) costs 4n².

## C.2 Factor first, solve as needed

Separate the effort of discovering a useful factorization from applying it to one right-hand side. Reusing factors is valuable when a coefficient matrix stays fixed while outputs or sensitivity directions change.

### C.2.1 Systems with direct substitution

Diagonal equations divide independently by their nonzero diagonal entries. Lower and upper triangular systems use forward and backward substitution respectively. Permutations only reorder coordinates, and an orthogonal matrix can be inverted by transposing it.

| A | method | cost |
|---|---|---|
| diagonal | xᵢ = bᵢ/aᵢᵢ | n |
| lower triangular | forward substitution | n² |
| upper triangular | back substitution | n² |
| triangular with bandwidth k | substitution on the band | about 2nk |
| orthogonal (AᵀA = I) | x = Aᵀb | 2n² |
| orthogonal, A = I − 2uuᵀ with ‖u‖₂ = 1 | x = b − 2(uᵀb)u | about 4n |
| permutation | reorder b | 0 flops |

**Forward substitution derived.** For lower triangular L with nonzero diagonal, x₁ = b₁/l₁₁ and

```text
xₖ = (bₖ − lₖ₁x₁ − … − lₖ,ₖ₋₁xₖ₋₁)/lₖₖ,    k = 2, …, n.
```

Step k costs k − 1 multiplications, k − 2 additions, one subtraction and one division: 2k − 1 flops. Total ∑ₖ₌₁ⁿ (2k − 1) = n².

### C.2.2 Reusing a factorization

If A = LU, solve Ly = b and then Ux = y, incorporating any permutation of the rows used during factorization. Check the residual b − Ax afterward; a small residual does not guarantee small forward error if the problem is ill-conditioned.

**Factor-solve method.** Write A = A₁A₂⋯Aₖ with each Aᵢ easy to solve with (triangular, diagonal, permutation, orthogonal). Then solve A₁z₁ = b, A₂z₂ = z₁, …, Aₖx = zₖ₋₁. Cost = f (factorization) + s (solve), and in most dense cases f ≫ s.

**Multiple right-hand sides.** Solving AX = B with m columns costs f + ms, not m(f + s). This is the reason to keep factors instead of recomputing, and also the reason never to form A⁻¹: computing the inverse costs about 2n³ (LU, then n triangular solve pairs exploiting the zeros of the unit vectors), and a subsequent product A⁻¹b costs 2n², so the inverse is always more expensive than f + s and is usually less accurate.

## C.3 Choosing factors for the matrix class

Classify the system before committing to a solver. Positive definite symmetric matrices, general nonsymmetric matrices, and symmetric indefinite KKT matrices are distinct cases, even if they have the same dimensions.

### C.3.1 Pivoted elimination for general matrices

LU organizes Gaussian elimination into triangular factors, typically with row pivoting. Pivoting avoids zero pivots and can reduce numerical growth; a nonsingular matrix does not imply the unpivoted algorithm works.

Every nonsingular A ∈ R^{n×n} has a factorization PA = LU (equivalently A = PᵀLU), with P a permutation, L unit lower triangular and U upper triangular nonsingular. Partial pivoting chooses at each stage the entry of largest magnitude in the current column as pivot.

- **Cost.** Stage k updates an (n − k) × (n − k) block with about 2(n − k)² flops, so f ≈ ∑ₖ 2(n − k)² ≈ 2n³/3. (For n = 100 the exact sum is 661 650 against 2n³/3 = 666 667.) Solve: s = 2n² (one forward and one back substitution). Total for one system: 2n³/3 + 2n².
- **Sparse LU:** A = P₁LUP₂ with row and column permutations chosen both for stability and to keep L and U sparse; cost depends on the sparsity pattern, not n³.

**Worked example 1 (LU with pivoting).** A = [0 1 1; 2 4 2; 1 3 4]. The (1,1) entry is zero, so swap rows 1 and 2 (the largest entry in column 1 is 2). Multipliers for column 1: l₂₁ = 0/2 = 0, l₃₁ = 1/2; row 3 − ½·row 1 = [0 1 3]. The remaining 2 × 2 block [1 1; 1 3] has pivot 1 (a tie in magnitude, no swap); l₃₂ = 1, row 3 − row 2 = [0 0 2]. Hence

```text
P = [0 1 0; 1 0 0; 0 0 1],   L = [1 0 0; 0 1 0; 0.5 1 1],   U = [2 4 2; 0 1 1; 0 0 2],   PA = LU
```

(checked with numpy). Without the row swap, elimination fails at the first step although A is nonsingular (det A = −4).

### C.3.2 Square-root factorization for positive definiteness

Cholesky writes an SPD matrix as LLᵀ with L lower triangular and positive diagonal. It exploits symmetry and takes about n³/3 flops in dense form. A failed pivot may reveal that an assumed SPD system is indefinite, singular, or numerically unreliable.

**Algorithm.** Equating entries of A = LLᵀ column by column:

```text
l₁₁ = √a₁₁,   lᵢ₁ = aᵢ₁/l₁₁ (i > 1);
then factor the Schur complement A₂₂ − l₂₁l₂₁ᵀ (which is again positive definite) the same way.
```

Stage k costs about (n − k)² flops (a symmetric rank-one update), so f ≈ n³/3, half of LU, because symmetry halves the work. Solve: s = 2n². No pivoting is needed for stability when A ≻ 0. A negative or zero quantity under a square root proves A is not positive definite, which makes Cholesky the cheapest positive-definiteness test.

**Worked example 2.** A = [4 2 2; 2 5 3; 2 3 6]: l₁₁ = 2, l₂₁ = 1, l₃₁ = 1; l₂₂ = √(5 − 1) = 2; l₃₂ = (3 − 1·1)/2 = 1; l₃₃ = √(6 − 1 − 1) = 2. So L = [2 0 0; 1 2 0; 1 1 2]. To solve Ax = (8, 10, 11): forward substitution Ly = b gives y₁ = 4, y₂ = (10 − 4)/2 = 3, y₃ = (11 − 4 − 3)/2 = 2; back substitution Lᵀx = y gives x₃ = 1, x₂ = (3 − 1)/2 = 1, x₁ = (4 − 1 − 1)/2 = 1. Check: A(1, 1, 1) = (8, 10, 11).

**Structure.**

- **Banded** A (aᵢⱼ = 0 for |i − j| > k): L has the same bandwidth, cost ≈ nk², solves ≈ 4nk. Linear in n for fixed k.
- **Sparse** A: A = PLLᵀPᵀ with a permutation P chosen to keep L sparse (the symbolic ordering step depends only on the sparsity pattern, so in an interior-point method it is done once). **Fill-in** means nonzeros of L where A has zeros.

**Worked example 3 (ordering and fill-in).** Let A ∈ R^{8×8} be an "arrow" matrix: a dense first row and column and otherwise diagonal (diagonal 8, first row and column entries 1). Numpy's Cholesky factor of A has 36 nonzeros, the full lower triangle, because eliminating variable 1 couples all others. Reordering so that the dense row and column come last, PAPᵀ has a Cholesky factor with 15 nonzeros: the diagonal plus the last row. For n × n arrows the cost drops from n³/3 to O(n). The rule: eliminate the variables that couple to everything last.

### C.3.3 Symmetric indefinite elimination

An LDLᵀ factorization preserves symmetry and can solve systems with negative curvature or equality constraints. A robust pivoted form permits one- and two-by-two diagonal blocks in D, rather than relying on nonzero scalar pivots. Keep permutation information with the factors.

Every nonsingular symmetric A can be written A = PLDLᵀPᵀ with P a permutation, L unit lower triangular and D block diagonal with 1 × 1 and 2 × 2 blocks. Cost about n³/3 (the same as Cholesky), solve about 2n². The 2 × 2 blocks are necessary: A = [0 1; 1 0] is nonsingular but has no 1 × 1 nonzero pivot under any symmetric permutation, so D must be the whole 2 × 2 block. When 1 × 1 pivots suffice, for example A = [1 2; 2 1] = [1 0; 2 1] diag(1, −3) [1 2; 0 1], the signs of D give the inertia (here one positive and one negative eigenvalue). This is the factorization for the KKT matrices of chapters 10 and 11, which are indefinite.

## C.4 Elimination can expose or destroy useful structure

Block elimination reduces the number of variables in the remaining equations, but may cost more than solving the original structured system. Estimate sparsity and conditioning after elimination, not just block sizes.

### C.4.1 Substitution by blocks

For Ax + By = p and Cx + Dy = q with invertible A, solve (D − CA⁻¹B)y = q − CA⁻¹p, then recover x by solving Ax = p − By. The inverse notation describes the math; implementation uses repeated solves.

In the notation used for costs, write the system as

```text
[ A₁₁  A₁₂ ] [x₁]   [b₁]       A₁₁ ∈ R^{n₁×n₁} nonsingular,  x₂ ∈ R^{n₂}.
[ A₂₁  A₂₂ ] [x₂] = [b₂],
```

From the first block row x₁ = A₁₁⁻¹(b₁ − A₁₂x₂); substituting into the second,

```text
S x₂ = b₂ − A₂₁A₁₁⁻¹b₁,       S = A₂₂ − A₂₁A₁₁⁻¹A₁₂   (the Schur complement of A₁₁).
```

The full matrix is nonsingular iff S is (given A₁₁ nonsingular). Algorithm and cost, with f and s the factor and solve costs for A₁₁:

```text
1. Form A₁₁⁻¹A₁₂ and A₁₁⁻¹b₁: factor A₁₁, then n₂ + 1 solves.     f + n₂ s
2. Form S = A₂₂ − A₂₁(A₁₁⁻¹A₁₂) and b̃ = b₂ − A₂₁(A₁₁⁻¹b₁).       2n₂²n₁
3. Solve S x₂ = b̃ by LU.                                         (2/3)n₂³
4. x₁ = A₁₁⁻¹b₁ − (A₁₁⁻¹A₁₂)x₂.                                   2n₁n₂
Total ≈ f + n₂ s + 2n₂²n₁ + (2/3)n₂³.
```

Dense A₁₁ (f = (2/3)n₁³, s = 2n₁²) gives (2/3)(n₁ + n₂)³ to leading order: no gain. The gain comes when A₁₁ is easy:

- **A₁₁ diagonal:** f = 0, s = n₁, total ≈ 2n₂²n₁ + (2/3)n₂³. For n₁ = 1000, n₂ = 10: about 2.0·10⁵ flops versus (2/3)·1010³ ≈ 6.9·10⁸ for dense LU, a factor of about 3400.
- **A₁₁ block diagonal or banded:** f and s linear in n₁, so the total stays linear in n₁ for fixed n₂.

If the full matrix is symmetric positive definite, A₁₁ and S are too, and Cholesky can be used for both (halving steps 1 and 3).

**Worked example 4.** A₁₁ = diag(2, 4), A₁₂ = (1, 2)ᵀ = A₂₁ᵀ, A₂₂ = 3, b = (4, 8, 9). Then A₁₁⁻¹A₁₂ = (0.5, 0.5), S = 3 − (1·0.5 + 2·0.5) = 1.5, A₁₁⁻¹b₁ = (2, 2), b̃ = 9 − (2 + 4) = 3, so x₂ = 3/1.5 = 2 and x₁ = (2, 2) − 2(0.5, 0.5) = (1, 1). Check: row 1: 2 + 2 = 4; row 2: 4 + 4 = 8; row 3: 1 + 2 + 6 = 9.

### C.4.2 Choose the eliminated block carefully

Eliminating a shared variable can connect all previously unrelated constraints that depended on it. This is fill-in. Seek an elimination ordering that preserves structure, and consider keeping an augmented system when the reduced matrix would become dense or poorly conditioned.

Guidelines:

- Eliminate the block that is cheap to factor (diagonal, block diagonal, banded) and keep the small "coupling" block as the Schur complement. This is exactly the KKT block elimination of 10.4.2, where A₁₁ = H is diagonal and S = −AH⁻¹Aᵀ is p × p.
- Do the opposite of the arrow mistake (worked example 3): eliminating a variable that appears in every equation makes the remaining matrix dense.
- Sometimes it is better to **un-eliminate**: introduce extra variables so the system is larger but sparse, then use a sparse solver (for example, w = AΔx in 9.7.2). Whether to eliminate is a question of the structure of the result, not of the number of unknowns.
- Forming S explicitly can be inaccurate when A₁₁ is ill-conditioned; check the residual of the original system.

### C.4.3 Low-rank corrections to a known solve

When a large matrix changes by an update UVᵀ of small rank, solve with the old A and a smaller matrix I + VᵀA⁻¹U. The inversion lemma justifies this reuse when both systems are nonsingular. Check residuals when the small matrix is close to singular, since an inexpensive update can be unreliable.

**Matrix inversion lemma (Sherman–Morrison–Woodbury).** For A ∈ R^{n×n} nonsingular, B ∈ R^{n×p}, C ∈ R^{p×n}, with A + BC and I + CA⁻¹B nonsingular,

```text
(A + BC)⁻¹ = A⁻¹ − A⁻¹B (I + CA⁻¹B)⁻¹ C A⁻¹.
```

**Derivation by block elimination.** (A + BC)x = b is equivalent to the larger system

```text
[ A    B ] [x]   [b]
[ C   −I ] [y] = [0]         (second row: y = Cx; first row: Ax + BCx = b).
```

Eliminate x instead of y: x = A⁻¹(b − By), and the second row gives CA⁻¹(b − By) − y = 0, so (I + CA⁻¹B)y = CA⁻¹b. Substituting back, x = A⁻¹b − A⁻¹B(I + CA⁻¹B)⁻¹CA⁻¹b for every b, which is the lemma. For p = 1 (B = u, C = vᵀ) it is the Sherman–Morrison formula (A + uvᵀ)⁻¹ = A⁻¹ − A⁻¹uvᵀA⁻¹/(1 + vᵀA⁻¹u).

**Cost.** For A diagonal and p ≪ n: forming CA⁻¹B costs about 2p²n, factoring the p × p matrix (2/3)p³, plus O(pn) for the rest, instead of (2/3)n³ for dense LU of A + BC. The same idea updates a factorization after a low-rank change of A.

**Worked example 5.** Solve (D + 11ᵀ)x = 1 with D = diag(1, 2, 4). A⁻¹b = D⁻¹1 = (1, 0.5, 0.25), and 1ᵀD⁻¹1 = 1.75, so

```text
x = (1, 0.5, 0.25) − (1, 0.5, 0.25)·1.75/(1 + 1.75) = (1, 0.5, 0.25)/2.75 = (4/11, 2/11, 1/11).
```

Check: Dx = (4/11, 4/11, 4/11) and 1ᵀx = 7/11, so (D + 11ᵀ)x = (4/11 + 7/11)·1 = 1.

## C.5 Recovering a minimum-norm solution

For full-row-rank A with more columns than rows, zero nullspace component gives the least Euclidean norm among solutions of Ax = b. One characterization is x = Aᵀ(AAᵀ)⁻¹b. The Gram matrix squares the Euclidean condition number, so prefer QR of Aᵀ or SVD when conditioning or rank is in doubt.

Let A ∈ R^{p×n}, p < n, rank A = p. The solution set is {Fz + x̂ : z ∈ R^{n−p}} with Ax̂ = b and R(F) = N(A), the representation used for elimination in 10.1.2. Ways to compute it:

- **Partition (via LU).** Permute columns so that A = [A₁ A₂] with A₁ ∈ R^{p×p} nonsingular. Then x̂ = (A₁⁻¹b, 0) and F = [−A₁⁻¹A₂; I]. Cost: (2/3)p³ for LU of A₁ plus 2p²(n − p) for A₁⁻¹A₂.
- **QR of Aᵀ.** Aᵀ = [Q₁ Q₂][R; 0] with Q₁ ∈ R^{n×p}, R upper triangular nonsingular. Then x̂ = Q₁R⁻ᵀb is the least-norm solution and F = Q₂ has orthonormal columns. Householder QR costs about 2p²n − (2/3)p³ = 2p²(n − p/3) flops.
- **Normal equations.** x_ln = Aᵀ(AAᵀ)⁻¹b via Cholesky of AAᵀ: about p²n + p³/3 flops, cheapest, but cond(AAᵀ) = cond(A)², so it loses accuracy when A is ill-conditioned.

Why Aᵀ(AAᵀ)⁻¹b has least norm: any solution is x = x_ln + v with v ∈ N(A), and x_ln ∈ R(Aᵀ) ⊥ N(A), so ‖x‖₂² = ‖x_ln‖₂² + ‖v‖₂² ≥ ‖x_ln‖₂².

**Worked example 6.** A = [1 1 0; 0 1 1], b = (2, 3). AAᵀ = [2 1; 1 2]; solving [2 1; 1 2]w = (2, 3) gives w = (1/3, 4/3), so x_ln = Aᵀw = (1/3, 5/3, 4/3) (check: 1/3 + 5/3 = 2, 5/3 + 4/3 = 3). The partition method with A₁ = [1 1; 0 1] (columns 1, 2) gives x̂ = (−1, 3, 0) and F = (1, −1, 1)ᵀ. Indeed x̂ − x_ln = (−4/3, 4/3, −4/3) = −(4/3)F, and ‖x_ln‖² = 42/9 = 4.67 < ‖x̂‖² = 10.

## Worked checks

- **Question:** Solve 4x+2y=8 and 2x+3y=5 by eliminating x. **Answer:** The reduced coefficient is 3−2·2/4=2 and the reduced right-hand side is 5−2·8/4=1. Thus y=½ and x=7/4. Substitution verifies both equations.
- **Question:** In x₁+2x₂=5, which point has smallest Euclidean norm? **Answer:** (1,2). Every feasible point differs from it by a vector orthogonal to (1,2); such a difference can only increase squared length.

## Common mistakes and exam traps

- Counting n³ for Cholesky or LU without the constant: LU is 2n³/3, Cholesky and LDLᵀ n³/3. The constant is what makes Cholesky "twice as fast".
- Forming A⁻¹ to solve Ax = b (about 2n³ + 2n² flops, less accurate) instead of factor-solve (2n³/3 + 2n² with LU).
- Re-factoring for every right-hand side: m systems with the same matrix cost f + ms.
- Applying Cholesky to an indefinite matrix such as a KKT matrix, or LDLᵀ with only 1 × 1 pivots (fails on [0 1; 1 0]).
- Assuming a sparse matrix has sparse factors. Fill-in depends on the ordering; the arrow matrix is the standard counterexample.
- Block-eliminating a dense A₁₁: the total is then no better than factoring the whole matrix.
- Evaluating (AB)x instead of A(Bx), or forming a low-rank matrix UVᵀ explicitly before multiplying by a vector.
- Using x = Aᵀ(AAᵀ)⁻¹b blindly for ill-conditioned A: it squares the condition number; use QR.

## Cheat sheet

```text
Vector: xᵀy 2n;  Ax 2mn (sparse 2N);  AB 2mnp;  AᵀA mn²
Easy solves: diagonal n; triangular n²; banded triangular 2nk; orthogonal 2n²; permutation 0
Factor-solve: cost f + s; m right-hand sides f + ms; never form A⁻¹ (≈2n³)
LU (PA = LU):        f = 2n³/3, s = 2n²     any nonsingular A, pivoting needed
Cholesky (A = LLᵀ):  f = n³/3,  s = 2n²     A ≻ 0, no pivoting; banded nk²
LDLᵀ (PLDLᵀPᵀ):      f = n³/3,  s = 2n²     symmetric indefinite, 1×1 and 2×2 pivots
Sparse: f, s depend on fill-in; choose ordering (dense rows/cols last)
Block elimination:   S = A₂₂ − A₂₁A₁₁⁻¹A₁₂,  S x₂ = b₂ − A₂₁A₁₁⁻¹b₁,  x₁ = A₁₁⁻¹(b₁ − A₁₂x₂)
                     cost f + n₂s + 2n₂²n₁ + (2/3)n₂³;  A₁₁ diagonal: 2n₂²n₁ + (2/3)n₂³
Inversion lemma:     (A + BC)⁻¹ = A⁻¹ − A⁻¹B(I + CA⁻¹B)⁻¹CA⁻¹
Underdetermined:     x = Fz + x̂;  x_ln = Aᵀ(AAᵀ)⁻¹b (p²n + p³/3) or QR of Aᵀ (2p²(n − p/3))
```

## Practice problems

**1.** For A, B ∈ R^{n×n} and x ∈ Rⁿ with n = 1000, compare the flop counts of computing ABx as (AB)x and as A(Bx).

**Solution.** (AB)x: 2n³ + 2n² = 2.002·10⁹ flops. A(Bx): two matrix-vector products, 4n² = 4·10⁶ flops, 500 times fewer.

**2.** Attempt a Cholesky factorization of A = [1 2; 2 1]. What does the failure tell you, and how would you solve Ax = b instead?

**Solution.** l₁₁ = 1, l₂₁ = 2, and l₂₂² = 1 − 2² = −3 < 0, so A is not positive definite (its eigenvalues are 3 and −1). Use LDLᵀ: A = [1 0; 2 1] diag(1, −3) [1 2; 0 1], or LU with pivoting.

**3.** You must solve Ax = bᵢ for 100 right-hand sides with A ∈ R^{2000×2000} dense and nonsymmetric. Compare (a) one LU and 100 solves, (b) 100 separate LU solves, (c) forming A⁻¹ and multiplying.

**Solution.** (a) (2/3)(2000)³ + 100·2·2000² = 5.33·10⁹ + 8·10⁸ = 6.13·10⁹. (b) 100·((2/3)n³ + 2n²) = 5.34·10¹¹. (c) about 2n³ + 100·2n² = 1.6·10¹⁰ + 8·10⁸ = 1.68·10¹⁰. Option (a) is cheapest, about 2.7 times cheaper than (c) and 87 times cheaper than (b).

**4.** A ∈ R^{1020×1020} has A₁₁ block diagonal with 100 dense 10 × 10 blocks (n₁ = 1000) and n₂ = 20 coupling variables. Estimate the cost of block elimination and compare with dense LU.

**Solution.** For A₁₁: f = 100·(2/3)·10³ ≈ 6.7·10⁴, s = 100·2·10² = 2·10⁴. Total f + n₂s + 2n₂²n₁ + (2/3)n₂³ = 6.7·10⁴ + 4·10⁵ + 8·10⁵ + 5.3·10³ ≈ 1.27·10⁶ flops. Dense LU: (2/3)·1020³ ≈ 7.07·10⁸. Block elimination is about 550 times cheaper.

**5.** Use the Sherman–Morrison formula to solve (I + 11ᵀ)x = (1, 2, 3, 4) in R⁴ without factoring a 4 × 4 matrix.

**Solution.** A = I, u = v = 1: x = b − 1(1ᵀb)/(1 + 1ᵀ1) = b − (10/5)1 = (−1, 0, 1, 2). Check: 1ᵀx = 2, so (I + 11ᵀ)x = x + 2·1 = (1, 2, 3, 4). Cost O(n) instead of (2/3)n³.

**6.** Show that the Schur complement of a symmetric positive definite matrix is positive definite, and conclude that Cholesky never breaks down on such a matrix.

**Solution.** Let A = [A₁₁ A₁₂; A₁₂ᵀ A₂₂] ≻ 0 and S = A₂₂ − A₁₂ᵀA₁₁⁻¹A₁₂. For y ≠ 0 put x = −A₁₁⁻¹A₁₂y; then (x, y)ᵀA(x, y) = xᵀA₁₁x + 2xᵀA₁₂y + yᵀA₂₂y = yᵀSy (substitute and simplify: the first two terms give −yᵀA₁₂ᵀA₁₁⁻¹A₁₂y). Since (x, y) ≠ 0, yᵀSy > 0. Each Cholesky stage takes the square root of a positive pivot a₁₁ > 0 and continues on the Schur complement A₂₂ − a₂₁a₂₁ᵀ/a₁₁, which is again positive definite; by induction every pivot is positive.
