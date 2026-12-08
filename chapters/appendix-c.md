# C · Numerical linear algebra background

[Author-hosted reference, Appendix C](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=675) · Printed pages 661–684. Original study notes and exercises.

## C.1 Structure changes cost

For Newton and interior-point methods, linear-system work often dominates. Identify symmetry, bandwidth, sparsity, and repeated patterns before choosing a representation. Storage and data movement can matter as much as arithmetic.

### C.1.1 Estimating arithmetic work

A flop estimate counts scalar floating-point operations, letting you compare dominant orders under stated assumptions. Dense factorization can cost order n³ while applying its factors costs order n² per right-hand side. Neither estimate alone predicts elapsed time.

### C.1.2 Matrix-vector cost reflects nonzeros

A dense m-by-n product costs order mn, but sparse multiply scales with stored entries plus the cost of producing the output. Diagonal matrices are simpler still: applying an n-by-n diagonal map requires n scalar multiplications. Check the cost of transformations too; a sparse input can produce dense intermediates.

## C.2 Factor first, solve as needed

Separate the effort of discovering a useful factorization from applying it to one right-hand side. Reusing factors is valuable when a coefficient matrix stays fixed while outputs or sensitivity directions change.

### C.2.1 Systems with direct substitution

Diagonal equations divide independently by their nonzero diagonal entries. Lower and upper triangular systems use forward and backward substitution respectively. Permutations only reorder coordinates, and an orthogonal matrix can be inverted by transposing it.

### C.2.2 Reusing a factorization

If A=LU, solve Ly=b and then Ux=y, incorporating any permutation of the rows used during factorization. Check the residual b−Ax afterward; a small residual does not guarantee small forward error if the problem is ill-conditioned.

## C.3 Choosing factors for the matrix class

Classify the system before committing to a solver. Positive definite symmetric matrices, general nonsymmetric matrices, and symmetric indefinite KKT matrices are distinct cases, even if they have the same dimensions.

### C.3.1 Pivoted elimination for general matrices

LU organizes Gaussian elimination into triangular factors, typically with row pivoting. Pivoting avoids zero pivots and can reduce numerical growth; a nonsingular matrix does not imply the unpivoted algorithm works.

### C.3.2 Square-root factorization for positive definiteness

Cholesky writes an SPD matrix as LLᵀ with L lower triangular and positive diagonal. It exploits symmetry and takes about n³/3 flops in dense form. A failed pivot may reveal that an assumed SPD system is indefinite, singular, or numerically unreliable.

### C.3.3 Symmetric indefinite elimination

An LDLᵀ factorization preserves symmetry and can solve systems with negative curvature or equality constraints. A robust pivoted form permits one- and two-by-two diagonal blocks in D, rather than relying on nonzero scalar pivots. Keep permutation information with the factors.

## C.4 Elimination can expose or destroy useful structure

Block elimination reduces the number of variables in the remaining equations, but may cost more than solving the original structured system. Estimate sparsity and conditioning after elimination, not just block sizes.

### C.4.1 Substitution by blocks

For Ax+By=p and Cx+Dy=q with invertible A, solve (D−CA⁻¹B)y=q−CA⁻¹p, then recover x by solving Ax=p−By. The inverse notation describes the math; implementation uses repeated solves.

### C.4.2 Choose the eliminated block carefully

Eliminating a shared variable can connect all previously unrelated constraints that depended on it. This is fill-in. Seek an elimination ordering that preserves structure, and consider keeping an augmented system when the reduced matrix would become dense or poorly conditioned.

### C.4.3 Low-rank corrections to a known solve

When a large matrix changes by an update UVᵀ of small rank, solve with the old A and a smaller matrix I+VᵀA⁻¹U. The inversion lemma justifies this reuse when both systems are nonsingular. Check residuals when the small matrix is close to singular, since an inexpensive update can be unreliable.

## C.5 Recovering a minimum-norm solution

For full-row-rank A with more columns than rows, zero nullspace component gives the least Euclidean norm among solutions of Ax=b. One characterization is x=Aᵀ(AAᵀ)⁻¹b. The Gram matrix squares the Euclidean condition number, so prefer QR of Aᵀ or SVD when conditioning or rank is in doubt.

## Worked checks

- **Question:** Solve 4x+2y=8 and 2x+3y=5 by eliminating x. **Answer:** The reduced coefficient is 3−2·2/4=2 and the reduced right-hand side is 5−2·8/4=1. Thus y=½ and x=7/4. Substitution verifies both equations.
- **Question:** In x₁+2x₂=5, which point has smallest Euclidean norm? **Answer:** (1,2). Every feasible point differs from it by a vector orthogonal to (1,2); such a difference can only increase squared length.
