# A · Mathematical background

[Author-hosted reference, Appendix A](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=647) · Printed pages 633–652. Original study notes and exercises.

## A.1 Measuring vectors and linear maps

Choose a norm that reflects what deviations matter. An absolute maximum limits each coordinate, whereas a Euclidean bound limits their combined energy. Coordinate scaling matters whenever directions carry different units.

### A.1.1 Inner products and geometry

The dot product connects length, angle, and projection. Cauchy–Schwarz bounds any directional measurement by the product of the two lengths; equality for nonzero vectors requires collinearity. For matrices, the Frobenius inner product treats their entries as coordinates.

### A.1.2 Size, distance, and the unit set

A norm is positive except at zero, scales by the magnitude of a scalar, and satisfies the triangle inequality. The norm distance is the size of the difference. Its unit ball is convex, centrally symmetric, and fixes the shape of uncertainty sets at every radius.

### A.1.3 Common choices of geometry

The 1-norm adds absolute values, the 2-norm measures Euclidean length, and the infinity norm takes the largest absolute component. A positive definite M defines the weighted norm √(xᵀMx); a merely semidefinite M can give a nonzero vector size zero.

### A.1.4 Comparing different norms

On one fixed finite-dimensional space, any two norms bound one another up to positive constants. For example, ‖x‖₂ ≤ ‖x‖₁ ≤ √n‖x‖₂. The factors may grow with dimension, so equivalence of convergence does not make the norms interchangeable for high-dimensional stopping thresholds.

### A.1.5 Amplification by a matrix

An induced norm is the maximum ratio of output norm to input norm over nonzero input vectors. With Euclidean geometry on both sides the ratio is the largest singular value. This tells how a bound on input perturbations becomes a bound on output perturbations.

### A.1.6 Maximizing a linear measurement

The dual norm of z is the maximum of zᵀx over the primal unit ball. In particular, the dual of the 1-norm is the infinity norm; placing all the mass on a largest-magnitude coordinate attains the bound. This formula converts worst-case linear errors into deterministic constraints.

## A.2 Limits and bounds

When claiming that an optimizer exists, separate the numerical bound from a point attaining it. Continuity on a nonempty compact feasible set is a reliable sufficient condition; a closed but unbounded set alone does not suffice.

### A.2.1 Interior and closure

A point is interior if a small open ball stays in the set. A set is closed if it contains limits of all convergent sequences of its points. Thus [0,1) omits the limit of 1−1/k and is not closed even though it contains its left endpoint.

### A.2.2 Bounds need not be attained

The infimum is the greatest lower bound and need not be a minimum. The supremum is the least upper bound and need not be a maximum. For t>0 the infimum of t is zero even though no feasible t attains it.

## A.3 Functions and their extended values

Separate where a function is defined from how it behaves near the edge of that domain. Constraints can be encoded via a function taking value +∞ outside its allowed inputs; care at the boundary is then especially important.

### A.3.1 Domain, graph, and composition

A map requires both a rule and an input domain. In a composition f(g(x)), g(x) must belong to the domain of f; this restriction is not optional even if an algebraic simplification looks defined for other inputs.

### A.3.2 Stability under small changes

Continuity at a point means feasible arguments approaching it have outputs approaching the function value. Continuity on the domain says nothing about a limit at a point outside the domain.

### A.3.3 Epigraph closure as the right test

An extended-real function is closed if its epigraph is closed, equivalently if it is lower semicontinuous. Upward jumps at boundary points may violate this; downward jumps are allowed by lower semicontinuity. This definition is not the same as demanding a closed effective domain.

## A.4 Linear and quadratic local models

Use gradients to decide first-order sensitivity and Hessians to assess curvature or build Newton steps. Derivative information is a local approximation, not a guarantee of global behavior unless the problem carries additional structure.

### A.4.1 Directions and first-order change

For a scalar differentiable function, the linearized change along d is ∇f(x)ᵀd. For a vector map, the analogous operator is its Jacobian. Keeping dimensions explicit prevents confusing a row derivative with a column gradient.

### A.4.2 Composing first-order maps

For a vector-valued composition h=g∘f, the Jacobian equals Dg(f(x))Df(x). For scalar g this becomes ∇h(x)=Df(x)ᵀ∇g(f(x)). Reverse multiplication of these matrices is generally wrong even when the dimensions happen to agree.

### A.4.3 Curvature and the second-order term

For a twice continuously differentiable scalar function, the second-order contribution at displacement d is ½dᵀ∇²f(x)d. The Hessian can be positive semidefinite without being strictly positive definite, leaving some directions locally flat.

### A.4.4 Composing second-order maps

For scalar g and vector f, the Hessian of g∘f is Dfᵀ∇²g Df plus the sum of component Hessians ∇²fᵢ weighted by ∂g/∂fᵢ. The second term vanishes for affine f, which explains why affine changes of variables preserve convexity.

## A.5 Subspaces, decompositions, and elimination

Different matrix factorizations reveal different information: independent directions, rank, configuration-dependent curvature, or the effect of eliminating a block. Use a factorization whose assumptions fit the matrix.

### A.5.1 Reachable outputs and invisible directions

The range of A is the set of outputs Ax; the nullspace contains the directions d with Ad=0. Least-squares fitting projects onto the range. Solutions of Ax=b, if any, differ by nullspace vectors.

### A.5.2 Orthogonal modes of a symmetric matrix

A real symmetric matrix has an orthonormal eigenbasis and real eigenvalues. Its quadratic form is nonnegative exactly when every eigenvalue is nonnegative. Use this test for curvature or to understand principal directions.

### A.5.3 Eigenmodes in a weighted geometry

For symmetric A and positive definite B, transform Av=λBv via the ordinary symmetric eigenproblem for B⁻¹ᐟ²AB⁻¹ᐟ². The resulting generalized eigenvectors can be orthonormal in the B inner product even when they are not Euclidean-orthogonal.

### A.5.4 Singular values for rectangular systems

The SVD decomposes a matrix into left and right orthonormal directions and nonnegative singular values. Nonzero singular values reveal rank and signal the directions likely to amplify error when inverted. Poorly conditioned least squares can benefit from explicitly inspecting them.

### A.5.5 Reading a coupled block via reduction

For a symmetric block matrix with invertible leading block A, eliminating that block gives the Schur complement C−BᵀA⁻¹B. If A is positive definite, the entire matrix is positive semidefinite exactly when that complement is. Perform solves rather than building A⁻¹.

## Worked checks

- **Question:** For z=(−4,2), maximize zᵀx subject to ‖x‖₁≤1. **Answer:** 4 at x=(−1,0), consistent with ‖z‖∞=4.
- **Question:** For g(t)=t² and f(x)=x²+1, why is (g∘f)″(1) not just g″(f(1))f′(1)²? **Answer:** The omitted term is g′(2)f″(1)=8. Both terms are 8, so the second derivative is 16.
