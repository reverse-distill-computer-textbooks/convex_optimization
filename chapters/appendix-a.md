# A · Mathematical background

[Author-hosted reference, Appendix A](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=647) · Printed pages 633–652. Original study notes and exercises.

**Why and when.** Every chapter relies on this toolkit: norms and their duals (chapters 2, 5, 6), closedness and attainment (chapters 2, 3), gradients and Hessians (chapters 3, 9–11), and eigenvalue, SVD and Schur-complement facts (chapters 4, 7, 11). Read it once, then return to it when a derivation stalls.

## A.1 Measuring vectors and linear maps

Choose a norm that reflects which deviations matter. An absolute maximum limits each coordinate, whereas a Euclidean bound limits their combined energy. Coordinate scaling matters whenever directions carry different units. Notation: Rⁿ (vectors), R^{m×n} (matrices), Sⁿ (symmetric n×n), Sⁿ₊ (positive semidefinite, X ⪰ 0), Sⁿ₊₊ (positive definite, X ≻ 0).

### A.1.1 Inner products and geometry

An **inner product** ⟨·,·⟩ on a vector space is symmetric, linear in each argument and positive definite (⟨x, x⟩ > 0 for x ≠ 0). Standard choices:

```text
Rⁿ:       ⟨x, y⟩ = xᵀy = Σᵢ xᵢyᵢ
R^{m×n}:  ⟨X, Y⟩ = tr(XᵀY) = Σᵢⱼ XᵢⱼYᵢⱼ      (Frobenius; on Sⁿ this is tr(XY))
```

Useful identities: tr(AB) = tr(BA) when both products are defined, and xᵀAx = tr(A xxᵀ).

**Cauchy–Schwarz.** |⟨x, y⟩| ≤ ‖x‖‖y‖ with ‖x‖ = ⟨x, x⟩^{1/2}, with equality for nonzero vectors iff x and y are collinear.

*Proof.* If y = 0 there is nothing to prove. Otherwise, for every α ∈ R, 0 ≤ ‖x − αy‖² = ‖x‖² − 2α⟨x, y⟩ + α²‖y‖². Choosing α = ⟨x, y⟩/‖y‖² gives 0 ≤ ‖x‖² − ⟨x, y⟩²/‖y‖². Equality forces x = αy. ∎

### A.1.2 Size, distance, and the unit set

A **norm** f = ‖·‖ satisfies, for all x, y and scalars a:

1. ‖x‖ ≥ 0, with ‖x‖ = 0 only for x = 0;
2. ‖ax‖ = |a|‖x‖;
3. ‖x + y‖ ≤ ‖x‖ + ‖y‖.

The distance between x and y is ‖x − y‖. The unit ball B = {x : ‖x‖ ≤ 1} is **convex**: for ‖x‖, ‖y‖ ≤ 1 and θ ∈ [0, 1], ‖θx + (1 − θ)y‖ ≤ θ‖x‖ + (1 − θ)‖y‖ ≤ 1. It is also symmetric (x ∈ B ⇒ −x ∈ B), closed and bounded, with 0 in its interior. Every ball of radius r is a scaled copy rB, so the norm fixes the shape of uncertainty sets at every radius.

### A.1.3 Common choices of geometry

```text
ℓ₁:     ‖x‖₁ = Σ|xᵢ|                ℓ₂:  ‖x‖₂ = (Σxᵢ²)^{1/2}
ℓ∞:     ‖x‖∞ = maxᵢ |xᵢ|            ℓp:  ‖x‖p = (Σ|xᵢ|ᵖ)^{1/p},  p ≥ 1
P-norm: ‖x‖_P = (xᵀPx)^{1/2},  P ∈ Sⁿ₊₊      (unit ball = ellipsoid)
matrix: ‖X‖_F = (tr XᵀX)^{1/2},  ‖X‖₂ = σ_max(X),  ‖X‖_* = Σσᵢ(X)  (nuclear)
```

A positive definite P is required. If P is only semidefinite, (xᵀPx)^{1/2} assigns size zero to nonzero vectors in null(P), so it is not a norm.

### A.1.4 Comparing different norms

On a finite-dimensional space any two norms are **equivalent**: there are constants 0 < α ≤ β with α‖x‖_a ≤ ‖x‖_b ≤ β‖x‖_a for all x. For the common ones on Rⁿ:

```text
‖x‖∞ ≤ ‖x‖₂ ≤ ‖x‖₁ ≤ √n‖x‖₂ ≤ n‖x‖∞.
```

*Proofs.* ‖x‖∞² = maxᵢxᵢ² ≤ Σxᵢ². Next, ‖x‖₁² = (Σ|xᵢ|)² = Σxᵢ² + Σ_{i≠j}|xᵢ||xⱼ| ≥ ‖x‖₂². Cauchy–Schwarz with the all-ones vector gives ‖x‖₁ = Σ1·|xᵢ| ≤ √n‖x‖₂. Finally, ‖x‖₂² ≤ n‖x‖∞². Equality cases: x = e₁ gives equality in the first two; x = 1 gives equality in the last two. The constants grow with n, so in high dimension a tolerance of 10⁻⁶ in ℓ₂ and one in ℓ₁ are very different stopping tests.

### A.1.5 Amplification by a matrix

Given norms ‖·‖_a on R^m and ‖·‖_b on Rⁿ, the **operator (induced) norm** of X ∈ R^{m×n} is

```text
‖X‖_{a,b} = sup{ ‖Xu‖_a : ‖u‖_b ≤ 1 }.
```

It gives the tight bound ‖Xu‖_a ≤ ‖X‖_{a,b}‖u‖_b, which turns a bound on input perturbations into a bound on output perturbations. Standard cases:

- **ℓ₂ → ℓ₂:** ‖X‖₂ = σ_max(X) = λ_max(XᵀX)^{1/2}. *Proof:* ‖Xu‖₂² = uᵀ(XᵀX)u ≤ λ_max(XᵀX)‖u‖₂² by the Rayleigh bound (A.5.2), with equality at a top eigenvector.
- **ℓ₁ → ℓ₁:** max column sum, maxⱼ Σᵢ|Xᵢⱼ|. *Proof:* with columns xⱼ, ‖Xu‖₁ = ‖Σⱼuⱼxⱼ‖₁ ≤ Σⱼ|uⱼ|‖xⱼ‖₁ ≤ (maxⱼ‖xⱼ‖₁)‖u‖₁, with equality at u = e_k for the largest column.
- **ℓ∞ → ℓ∞:** max row sum, maxᵢ Σⱼ|Xᵢⱼ| (choose u = sign of the largest row).

### A.1.6 Maximizing a linear measurement

The **dual norm** of ‖·‖ is

```text
‖z‖_* = sup{ zᵀx : ‖x‖ ≤ 1 }.
```

It is a norm. It satisfies the generalized Cauchy–Schwarz inequality zᵀx ≤ ‖x‖‖z‖_* (apply the definition to x/‖x‖). In finite dimensions the dual of the dual is the original norm. It converts a worst-case linear error into a deterministic constraint: sup over ‖u‖ ≤ ρ of aᵀ(x + u) equals aᵀx + ρ‖a‖_*. Proofs for the standard pairs:

| norm | dual norm | upper bound | maximizer attaining it |
|---|---|---|---|
| ℓ₂ | ℓ₂ | Cauchy–Schwarz: zᵀx ≤ ‖z‖₂‖x‖₂ | x = z/‖z‖₂ |
| ℓ₁ | ℓ∞ | zᵀx ≤ Σ\|zᵢ\|\|xᵢ\| ≤ ‖z‖∞‖x‖₁ | x = sign(z_k)e_k, k = argmax \|zᵢ\| |
| ℓ∞ | ℓ₁ | zᵀx ≤ Σ\|zᵢ\|\|xᵢ\| ≤ Σ\|zᵢ\| when all \|xᵢ\| ≤ 1 | x = sign(z) |
| ℓp | ℓq, 1/p + 1/q = 1 | Hölder: zᵀx ≤ ‖z‖q‖x‖p | xᵢ = sign(zᵢ)\|zᵢ\|^{q−1}/‖z‖q^{q−1} |
| ‖·‖_P | ‖·‖_{P⁻¹} | zᵀx = (P^{−1/2}z)ᵀ(P^{1/2}x) ≤ ‖z‖_{P⁻¹}‖x‖_P | x = P⁻¹z/(zᵀP⁻¹z)^{1/2} |
| ‖·‖₂ on matrices | nuclear ‖·‖_* | tr(ZᵀX) = Σσᵢ uᵢᵀXvᵢ ≤ Σσᵢ when ‖X‖₂ ≤ 1 (SVD Z = Σσᵢuᵢvᵢᵀ, and \|uᵢᵀXvᵢ\| ≤ ‖X‖₂) | X = UVᵀ |

*Hölder from Young.* For a, b ≥ 0, ab ≤ aᵖ/p + b^q/q (this follows from concavity of log: log(aᵖ/p + b^q/q) ≥ (1/p)log aᵖ + (1/q)log b^q = log ab). Apply it to aᵢ = |xᵢ|/‖x‖p and bᵢ = |zᵢ|/‖z‖q and sum: Σaᵢbᵢ ≤ 1/p + 1/q = 1. For the maximizer, check that ‖x‖p = 1 (since (q − 1)p = q) and zᵀx = Σ|zᵢ|^q/‖z‖q^{q−1} = ‖z‖q.

**Worked example 1 (dual norms).** Let z = (3, −4, 1). Then ‖z‖₁ = 8, ‖z‖₂ = √26 = 5.0990 and ‖z‖∞ = 4. So:

- max zᵀx over the ℓ₁ ball is 4 = ‖z‖∞, at x = (0, −1, 0);
- over the ℓ∞ ball it is 8 = ‖z‖₁, at x = (1, −1, 1);
- over the ℓ₂ ball it is √26, at x = z/√26.

For the quadratic norm with P = diag(1, 4) and z = (2, 2): zᵀP⁻¹z = 4 + 4/4 = 5, so ‖z‖_{P⁻¹} = √5 = 2.2361. The maximizer is x = P⁻¹z/√5 = (2, 0.5)/2.2361 = (0.8944, 0.2236). Check: ‖x‖_P² = 0.8 + 4·0.05 = 1.0 ✓ and zᵀx = 1.7889 + 0.4472 = 2.2361 ✓ (numpy).

## A.2 Limits and bounds

When you claim that an optimizer exists, separate the numerical bound from a point attaining it. Continuity on a nonempty compact feasible set is a reliable sufficient condition (Weierstrass). A closed but unbounded set alone does not suffice: e^x has no minimizer on R.

### A.2.1 Interior and closure

Let C ⊆ Rⁿ and B(x, r) = {y : ‖y − x‖₂ < r}.

- x ∈ **int C** (interior) if B(x, r) ⊆ C for some r > 0. C is **open** if C = int C.
- C is **closed** if its complement is open. Equivalently, C contains the limit of every convergent sequence in C.
- **cl C** (closure) is the smallest closed set containing C, i.e. C together with all its limit points. **bd C** = cl C \ int C (boundary).
- **relint C** = {x ∈ C : B(x, r) ∩ aff C ⊆ C for some r > 0}, the interior relative to the affine hull. It is what Slater-type conditions use when C is flat. Example: the segment C = {(t, 0) : 0 ≤ t ≤ 1} ⊂ R² has int C = ∅ but relint C = {(t, 0) : 0 < t < 1}.

Arbitrary intersections of closed sets are closed. [0, 1) is neither open nor closed: it omits the limit of 1 − 1/k, and no ball around 0 stays inside it. With continuous fᵢ, {x : fᵢ(x) ≤ 0} is closed and {x : fᵢ(x) < 0} is open. In Rⁿ, **compact** means closed and bounded.

### A.2.2 Bounds need not be attained

For C ⊆ R, the **supremum** sup C is the least upper bound and the **infimum** inf C is the greatest lower bound. Conventions: sup C = +∞ if C is unbounded above; sup ∅ = −∞ and inf ∅ = +∞. (That is why an infeasible minimization has p* = +∞.) A sup that belongs to C is a **maximum**, and it is *attained*. Example: inf{t : t > 0} = 0 is not attained, while inf{t : t ≥ 0} = 0 is. In optimization, p* = inf{f₀(x) : x feasible} always exists in [−∞, +∞]; an optimal point exists only when the infimum is attained.

## A.3 Functions and their extended values

Separate where a function is defined from how it behaves near the edge of that domain. Constraints can be encoded via a function taking value +∞ outside its allowed inputs; care at the boundary is then especially important.

### A.3.1 Domain, graph, and composition

f : Rᵖ → R^q means f is defined on dom f ⊆ Rᵖ, which may be a proper subset. For example, log has dom log = R₊₊. The composition h = g ∘ f has dom h = {x ∈ dom f : f(x) ∈ dom g}; this restriction is not optional even if an algebraic simplification looks defined for other inputs. For example, h(x) = log(x²) has dom h = {x ≠ 0}, and simplifying it to 2 log x would wrongly drop x < 0. The **extended-value extension** f̃ (+∞ outside dom f) keeps the domain inside the function.

### A.3.2 Stability under small changes

f is **continuous** at x ∈ dom f if for every ε > 0 there is δ > 0 such that y ∈ dom f and ‖y − x‖ < δ imply ‖f(y) − f(x)‖ < ε. Equivalently, f(xₖ) → f(x) for every sequence xₖ ∈ dom f with xₖ → x. Continuity on the domain says nothing about a limit at a point outside the domain (−log x is continuous on R₊₊ but unbounded near 0).

### A.3.3 Epigraph closure as the right test

f : Rⁿ → R is **closed** if every sublevel set {x ∈ dom f : f(x) ≤ α} is closed, equivalently if epi f = {(x, t) : x ∈ dom f, f(x) ≤ t} is closed, equivalently if f̃ is lower semicontinuous. Upward jumps at boundary points may violate this; downward jumps are allowed. The definition is not the same as demanding a closed domain. For a continuous f with open dom f, f is closed iff f(xₖ) → ∞ for every sequence approaching bd dom f.

- −log x on R₊₊ is closed (it blows up at 0).
- x log x on R₊₊ is not closed: it tends to 0 at the boundary, so {x log x ≤ 0} = (0, 1] is not closed. Defining 0 log 0 = 0 on dom R₊ makes it closed.
- Any continuous f with dom f = Rⁿ is closed.

## A.4 Linear and quadratic local models

Use gradients to decide first-order sensitivity and Hessians to assess curvature or build Newton steps. Derivative information is a local approximation, not a guarantee of global behavior unless the problem carries additional structure (such as convexity).

### A.4.1 Directions and first-order change

f : Rⁿ → R^m is **differentiable** at x ∈ int dom f if there is a matrix Df(x) ∈ R^{m×n} with

```text
lim_{z→x, z∈dom f}  ‖f(z) − f(x) − Df(x)(z − x)‖₂ / ‖z − x‖₂ = 0.
```

Df(x) is the **derivative (Jacobian)**, with entries Df(x)ᵢⱼ = ∂fᵢ(x)/∂xⱼ. The affine function f(x) + Df(x)(z − x) is the first-order approximation. For scalar f the **gradient** is ∇f(x) = Df(x)ᵀ ∈ Rⁿ (a column), and the linearized change along d is ∇f(x)ᵀd. Keep dimensions explicit to avoid confusing the row Df with the column ∇f.

Basic gradients (P ∈ Sⁿ):

```text
f(x) = qᵀx + r          ∇f = q
f(x) = xᵀPx             ∇f = 2Px          (for nonsymmetric A: ∇(xᵀAx) = (A + Aᵀ)x)
f(x) = ‖Ax − b‖₂²       ∇f = 2Aᵀ(Ax − b)
```

For a function of a matrix, the gradient is defined through the trace inner product: f(X + ΔX) ≈ f(X) + tr(∇f(X)ᵀΔX). For example, tr(A(X + ΔX)) = tr(AX) + tr(AΔX) gives ∇ tr(AX) = Aᵀ.

### A.4.2 Composing first-order maps

**Chain rule.** If f is differentiable at x and g at f(x), then h = g ∘ f satisfies

```text
Dh(x) = Dg(f(x)) Df(x);       for scalar g:  ∇h(x) = Df(x)ᵀ ∇g(f(x)).
```

Reversing the product is generally wrong, even when the dimensions happen to agree. Two special cases come up constantly:

- **Affine argument:** h(x) = g(Ax + b) gives ∇h(x) = Aᵀ∇g(Ax + b).
- **Scalar outer function:** h(x) = g(f(x)) with g : R → R gives ∇h(x) = g′(f(x))∇f(x).

*Example.* For log-sum-exp f(x) = log Σᵢ e^{xᵢ}, write zᵢ = e^{xᵢ}. Then ∇f(x) = z/(1ᵀz) (the "softmax", a probability vector). For h(x) = f(Ax + b), ∇h(x) = Aᵀz/(1ᵀz) with zᵢ = e^{aᵢᵀx + bᵢ}.

### A.4.3 Curvature and the second-order term

For twice differentiable scalar f, the **Hessian** ∇²f(x) ∈ Sⁿ has entries ∂²f/∂xᵢ∂xⱼ. It is the derivative of the gradient, ∇²f(x) = D∇f(x). The second-order approximation is

```text
f(z) ≈ f(x) + ∇f(x)ᵀ(z − x) + ½(z − x)ᵀ∇²f(x)(z − x),
```

so the curvature contribution at displacement d is ½dᵀ∇²f(x)d. The Hessian can be positive semidefinite without being positive definite, which leaves some directions locally flat. Examples:

```text
f(x) = ½xᵀPx + qᵀx + r      ∇²f = P
f(x) = ‖Ax − b‖₂²           ∇²f = 2AᵀA
log-sum-exp                 ∇²f = diag(z)/(1ᵀz) − zzᵀ/(1ᵀz)²,   zᵢ = e^{xᵢ}
```

**Restriction to a line.** For g(s) = f(x + sv): g′(s) = ∇f(x + sv)ᵀv and g″(s) = vᵀ∇²f(x + sv)v. This is how the log det Hessian is derived below.

### A.4.4 Composing second-order maps

- **Scalar outer function.** For h = g ∘ f with f : Rⁿ → R and g : R → R:

  ```text
  ∇²h(x) = g′(f(x)) ∇²f(x) + g″(f(x)) ∇f(x)∇f(x)ᵀ.
  ```

- **Affine argument.** For h(x) = g(Ax + b): ∇²h(x) = Aᵀ∇²g(Ax + b)A. The curvature is only transformed, so convexity is preserved.
- **General vector inner function.** For scalar g and vector f: ∇²h = Df(x)ᵀ∇²g(f(x))Df(x) + Σᵢ (∂g/∂yᵢ)(f(x)) ∇²fᵢ(x). The second term vanishes for affine f, which is why affine changes of variables preserve convexity.

### Matrix calculus examples (companion material)

**∇ log det X = X⁻¹ on Sⁿ₊₊.** Let X ≻ 0 and let ΔX ∈ Sⁿ be small. Factor

```text
log det(X + ΔX) = log det( X^{1/2} (I + X^{−1/2} ΔX X^{−1/2}) X^{1/2} )
                = log det X + log det(I + M),           M = X^{−1/2} ΔX X^{−1/2} ∈ Sⁿ
                = log det X + Σᵢ log(1 + λᵢ),           λᵢ = eigenvalues of M
                ≈ log det X + Σᵢ λᵢ = log det X + tr M = log det X + tr(X⁻¹ ΔX).
```

The last step uses tr(X^{−1/2}ΔX X^{−1/2}) = tr(X⁻¹ΔX), by cyclicity of the trace. Matching this with f(X) + tr(∇f(X)ᵀΔX) gives **∇ log det X = X⁻¹**.

**Second order.** log(1 + λ) ≈ λ − λ²/2, so the quadratic term is −½Σλᵢ² = −½ tr(M²) = −½ tr(X⁻¹ΔX X⁻¹ΔX). Along X + sV:

```text
d²/ds² log det(X + sV) |_{s=0} = −tr(X⁻¹VX⁻¹V) = −‖X^{−1/2}VX^{−1/2}‖_F² ≤ 0,
```

so log det is concave. The same expansion gives the derivative of the inverse, D(X⁻¹)[ΔX] = −X⁻¹ΔX X⁻¹.

**Worked example 2 (finite-difference check of the log det gradient).** X = [[2, 1], [1, 3]] has det X = 5 and X⁻¹ = (1/5)[[3, −1], [−1, 2]] = [[0.6, −0.2], [−0.2, 0.4]]. Take the direction D = [[0.1, 0.05], [0.05, −0.2]].

- Predicted first derivative: tr(X⁻¹D) = 0.6·0.1 + 2·(−0.2)(0.05) + 0.4·(−0.2) = 0.06 − 0.02 − 0.08 = −0.04.
- Finite difference (log det(X + hD) − log det X)/h: −0.0400053 at h = 10⁻³ and −0.0400000 at h = 10⁻⁶ ✓.
- Second derivative: X⁻¹D = [[0.05, 0.07], [0, −0.09]], so tr((X⁻¹D)²) = 0.0025 + 0.0081 = 0.0106 and the prediction is −0.0106. A central second difference at h = 10⁻³ gives −0.0106000 ✓.

(All values from numpy.)

## A.5 Subspaces, decompositions, and elimination

Different matrix factorizations reveal different information: independent directions, rank, curvature, or the effect of eliminating a block. Use a factorization whose assumptions fit the matrix.

### A.5.1 Reachable outputs and invisible directions

For A ∈ R^{m×n}: the **range** R(A) = {Ax : x ∈ Rⁿ} ⊆ R^m, the **nullspace** N(A) = {x : Ax = 0} ⊆ Rⁿ, and rank A = dim R(A) = dim R(Aᵀ). The rank-nullity theorem gives dim N(A) = n − rank A.

**Orthogonal decomposition.** N(A) = R(Aᵀ)⊥, hence Rⁿ = N(A) ⊕ R(Aᵀ). Likewise R(A) = N(Aᵀ)⊥.

*Proof.* x ∈ N(A) ⇔ Ax = 0 ⇔ yᵀAx = 0 for all y ⇔ (Aᵀy)ᵀx = 0 for all y ⇔ x ⊥ R(Aᵀ). ∎

Consequences: the solutions of Ax = b, if any, form x₀ + N(A). Ax = b is solvable iff b ∈ R(A) iff b ⊥ N(Aᵀ). Least squares projects b onto R(A), and the residual lies in N(Aᵀ).

### A.5.2 Orthogonal modes of a symmetric matrix

**Spectral theorem.** Every A ∈ Sⁿ factors as A = QΛQᵀ with Q orthogonal (QᵀQ = I) and Λ = diag(λ₁, …, λₙ) real. Then det A = Πλᵢ and tr A = Σλᵢ.

**Rayleigh bounds.** λ_min‖x‖₂² ≤ xᵀAx ≤ λ_max‖x‖₂². *Proof:* with y = Qᵀx (‖y‖₂ = ‖x‖₂), xᵀAx = Σλᵢyᵢ², which lies between λ_min Σyᵢ² and λ_max Σyᵢ². Equality holds at the corresponding eigenvectors.

Hence A ⪰ 0 ⇔ all λᵢ ≥ 0, and A ≻ 0 ⇔ all λᵢ > 0. Use this test for curvature and principal directions. For A ⪰ 0, the **square root** A^{1/2} = QΛ^{1/2}Qᵀ is the unique PSD matrix whose square is A. Example: A = [[3, 1], [1, 3]] has eigenvalues 2 and 4 with eigenvectors (1, −1)/√2 and (1, 1)/√2, so A ≻ 0, and 2‖x‖² ≤ xᵀAx ≤ 4‖x‖².

### A.5.3 Eigenmodes in a weighted geometry

For symmetric A and positive definite B, the generalized eigenproblem Av = λBv reduces to the ordinary symmetric eigenproblem for B^{−1/2}AB^{−1/2} (set v = B^{−1/2}w). The eigenvalues are real and are the roots of det(A − λB) = 0. The eigenvectors can be chosen B-orthonormal (vᵢᵀBvⱼ = δᵢⱼ) even when they are not Euclidean-orthogonal. This gives a simultaneous diagonalization VᵀAV = Λ, VᵀBV = I. Example: A = [[2, 1], [1, 2]], B = diag(1, 4). Then det(A − λB) = (2 − λ)(2 − 4λ) − 1 = 4λ² − 10λ + 3, so λ = (10 ± √52)/8 = 2.1514 and 0.3486. Generalized Rayleigh: λ_min(A, B) ≤ xᵀAx/xᵀBx ≤ λ_max(A, B).

### A.5.4 Singular values for rectangular systems

**SVD.** Every A ∈ R^{m×n} of rank r factors as A = UΣVᵀ = Σᵢ σᵢuᵢvᵢᵀ. Here U ∈ R^{m×r} and V ∈ R^{n×r} have orthonormal columns and σ₁ ≥ ⋯ ≥ σᵣ > 0. Relation to eigenvalues: AᵀA = VΣ²Vᵀ, so σᵢ = λᵢ(AᵀA)^{1/2}. Further facts:

- R(A) = span(U) and N(A) = span(V)⊥;
- ‖A‖₂ = σ₁ and ‖A‖_F = (Σσᵢ²)^{1/2};
- for square invertible A, the condition number is σ₁/σₙ.

Small singular values signal directions that inverting A amplifies, so poorly conditioned least-squares problems deserve a look at them. Example: A = [[3, 0], [4, 5]] has AᵀA = [[25, 20], [20, 25]] with eigenvalues 45 and 5, so σ = (√45, √5) = (6.7082, 2.2361), ‖A‖₂ = 6.7082 and the condition number is 3.

**Pseudo-inverse.** A† = VΣ⁻¹Uᵀ ∈ R^{n×m}. Properties:

- A† = (AᵀA)⁻¹Aᵀ if A has full column rank; A† = Aᵀ(AAᵀ)⁻¹ if A has full row rank; A† = A⁻¹ if A is invertible;
- AA† = UUᵀ is the orthogonal projector onto R(A), and A†A = VVᵀ projects onto R(Aᵀ);
- x = A†b is the **minimum-norm least-squares solution**: it minimizes ‖Ax − b‖₂, and among all minimizers it has the smallest ‖x‖₂. *Sketch:* Ax − b = U(ΣVᵀx − Uᵀb) − (I − UUᵀ)b, and the second term does not depend on x. Setting Vᵀx = Σ⁻¹Uᵀb kills the first term, and taking the component of x in N(A) = span(V)⊥ to be zero minimizes ‖x‖.

### A.5.5 Reading a coupled block via reduction

Let

```text
X = ⎡ A   B ⎤ ∈ S^{k+l},   A ∈ Sᵏ invertible,     Schur complement  S = C − BᵀA⁻¹B.
    ⎣ Bᵀ  C ⎦
```

**Theorem.**
(i) X ≻ 0 ⇔ A ≻ 0 and S ≻ 0.
(ii) If A ≻ 0, then X ⪰ 0 ⇔ S ⪰ 0.
(iii) det X = det A · det S.

*Proof by block elimination.* Check by multiplication that

```text
X = ⎡ I        0 ⎤ ⎡ A  0 ⎤ ⎡ I  A⁻¹B ⎤  =  Lᵀ D L,      L = ⎡ I  A⁻¹B ⎤ (invertible, det L = 1).
    ⎣ BᵀA⁻¹    I ⎦ ⎣ 0  S ⎦ ⎣ 0  I    ⎦                      ⎣ 0  I    ⎦
```

For any w, wᵀXw = (Lw)ᵀD(Lw), and Lw ranges over all vectors as w does. So X ⪰ 0 ⇔ D ⪰ 0 ⇔ A ⪰ 0 and S ⪰ 0, and the same holds with ≻. This gives (i), and also (ii) because A ≻ 0 is assumed. Taking determinants gives (iii). ∎

*Second proof of (ii), by minimization.* For fixed v, the quadratic uᵀAu + 2vᵀBᵀu + vᵀCv in u is minimized at u = −A⁻¹Bv (A ≻ 0), with minimum value vᵀ(C − BᵀA⁻¹B)v. So the quadratic form of X is nonnegative for all (u, v) iff vᵀSv ≥ 0 for all v.

When A is only semidefinite, the general statement (stated without proof) is: X ⪰ 0 ⇔ A ⪰ 0, (I − AA†)B = 0 and C − BᵀA†B ⪰ 0. In practice, compute S with solves or a Cholesky factor of A rather than forming A⁻¹.

**Typical use.** A quadratic inequality becomes a linear matrix inequality: (Ax + b)ᵀ(Ax + b) ≤ cᵀx + d holds iff [[I, Ax + b], [(Ax + b)ᵀ, cᵀx + d]] ⪰ 0 (apply (ii) with the leading block I ≻ 0). This is how SOC and quadratic constraints are written as SDP constraints (chapter 4).

**Worked example 3 (Schur test).** For which c is

```text
X = ⎡ 4  2  0 ⎤
    ⎢ 2  2  1 ⎥
    ⎣ 0  1  c ⎦   positive semidefinite?
```

Take A = [[4, 2], [2, 2]] (det 4 > 0 and trace 6 > 0, so A ≻ 0), B = (0, 1)ᵀ and C = c. Then A⁻¹ = (1/4)[[2, −2], [−2, 4]] = [[0.5, −0.5], [−0.5, 1]], so BᵀA⁻¹B = (A⁻¹)₂₂ = 1 and S = c − 1. By (ii), X ⪰ 0 ⇔ c ≥ 1, and by (i), X ≻ 0 ⇔ c > 1. Check at c = 1: the eigenvalues are 0, 1.6972 and 5.3028, and det X = det A·S = 4·0 = 0 ✓ (numpy).

## Common mistakes

- Taking the dual of ℓ₁ to be ℓ₁. Dual pairs are (1, ∞), (2, 2), (p, q) with 1/p + 1/q = 1, and (P, P⁻¹).
- Writing ∇(xᵀAx) = 2Ax for nonsymmetric A (it is (A + Aᵀ)x).
- Wrong order or a missing transpose in the chain rule (∇h = Dfᵀ∇g).
- Dropping the g′(f)∇²f term in the second-order chain rule (see worked check 2).
- Treating inf as min: p* can be finite and unattained.
- Applying the Schur test (ii) without checking A ≻ 0. For example, [[0, 1], [1, 0]] has no invertible leading block, and it is indefinite.

## Cheat sheet

```text
Cauchy–Schwarz      |xᵀy| ≤ ‖x‖₂‖y‖₂
norm chain          ‖x‖∞ ≤ ‖x‖₂ ≤ ‖x‖₁ ≤ √n‖x‖₂ ≤ n‖x‖∞
dual norm           ‖z‖_* = sup{zᵀx : ‖x‖ ≤ 1},   zᵀx ≤ ‖x‖‖z‖_*
pairs               ℓ₁↔ℓ∞, ℓ₂↔ℓ₂, ℓp↔ℓq, ‖·‖_P↔‖·‖_{P⁻¹}, spectral↔nuclear
operator norms      ℓ₂: σ_max,  ℓ₁: max column sum,  ℓ∞: max row sum
gradients           ∇(qᵀx)=q, ∇(xᵀPx)=2Px, ∇‖Ax−b‖²=2Aᵀ(Ax−b), ∇tr(AX)=Aᵀ
log det             ∇ = X⁻¹,  D²[V,V] = −tr(X⁻¹VX⁻¹V),  D(X⁻¹)[V] = −X⁻¹VX⁻¹
chain rule          Dh = Dg(f)Df;  ∇g(Ax+b) → Aᵀ∇g,  ∇²g(Ax+b) → Aᵀ∇²gA
subspaces           N(A) = R(Aᵀ)⊥,  dim N(A) = n − rank A
spectral            A = QΛQᵀ;  λ_min‖x‖² ≤ xᵀAx ≤ λ_max‖x‖²
SVD / pinv          A = UΣVᵀ,  A† = VΣ⁻¹Uᵀ,  A†b = min-norm LS solution
Schur               A ≻ 0: X ⪰ 0 ⇔ C − BᵀA⁻¹B ⪰ 0;  det X = det A det S
```

## Worked checks

- **Question:** For z=(−4,2), maximize zᵀx subject to ‖x‖₁≤1. **Answer:** 4 at x=(−1,0), consistent with ‖z‖∞=4.
- **Question:** For g(t)=t² and f(x)=x²+1, why is (g∘f)″(1) not just g″(f(1))f′(1)²? **Answer:** The omitted term is g′(2)f″(1)=8. Both terms are 8, so the second derivative is 16.

## Practice problems

**1.** Prove that the dual of ‖·‖∞ is ‖·‖₁, and evaluate sup{zᵀx : ‖x‖∞ ≤ 2} for z = (1, −3, 0.5).

**Solution.** If |xᵢ| ≤ 1 for all i, then zᵀx ≤ Σ|zᵢ||xᵢ| ≤ Σ|zᵢ| = ‖z‖₁. The bound is attained at x = sign(z) (any value in [−1, 1] where zᵢ = 0). With radius 2, the supremum is 2‖z‖₁ = 2(1 + 3 + 0.5) = 9, attained at x = (2, −2, 2).

**2.** For the logistic loss f(x) = log(1 + e^{aᵀx}), compute ∇f and ∇²f, and show f is convex.

**Solution.** Write f = g(aᵀx) with g(u) = log(1 + eᵘ), g′(u) = eᵘ/(1 + eᵘ) = σ(u) and g″(u) = σ(u)(1 − σ(u)). The affine chain rule gives ∇f = σ(aᵀx)a and ∇²f = σ(aᵀx)(1 − σ(aᵀx))aaᵀ. Since 0 < σ < 1, ∇²f = (positive)·aaᵀ ⪰ 0, so f is convex. It is rank one, so f is flat in directions orthogonal to a.

**3.** Find the gradient of f(X) = tr(X⁻¹) on Sⁿ₊₊.

**Solution.** Using D(X⁻¹)[ΔX] = −X⁻¹ΔX X⁻¹, f(X + ΔX) ≈ tr X⁻¹ − tr(X⁻¹ΔX X⁻¹) = tr X⁻¹ − tr(X⁻²ΔX) (cyclicity). Matching with tr(∇f(X)ᵀΔX) gives ∇f(X) = −X⁻², which is symmetric. Check with n = 1: d/dx (1/x) = −1/x² ✓.

**4.** For A = [[1, 0, 1], [2, 0, 2]], find R(A), N(A), A† and the minimum-norm solution of Ax = (1, 2).

**Solution.** Both rows are multiples of (1, 0, 1), so rank A = 1, R(A) = span{(1, 2)}, and N(A) = {x : x₁ + x₃ = 0} = span{(0, 1, 0), (1, 0, −1)}, of dimension 2 = 3 − 1 ✓. A = uvᵀ with u = (1, 2) and v = (1, 0, 1). For a rank-one matrix, A† = vuᵀ/(‖u‖²‖v‖²) = vuᵀ/10 = [[0.1, 0.2], [0, 0], [0.1, 0.2]]. Then x = A†(1, 2) = (0.5, 0, 0.5). It satisfies Ax = (1, 2) and is orthogonal to N(A), so it has minimum norm (matches numpy's pinv).

**5.** For x ∈ Rⁿ and y > 0, use a Schur complement to show [[t, xᵀ], [x, yI]] ⪰ 0 ⇔ xᵀx/y ≤ t, and deduce that the quadratic-over-linear function xᵀx/y is convex on y > 0.

**Solution.** The block yI ≻ 0 for y > 0, so apply (ii) with that block as the pivot (reorder the blocks by a permutation congruence, which preserves semidefiniteness). The complement is t − xᵀ(yI)⁻¹x = t − xᵀx/y, so the matrix is PSD iff xᵀx/y ≤ t. The matrix is affine in (x, y, t), so the set of (x, y, t) satisfying it is convex (the preimage of S₊ under an affine map). That set is the epigraph of xᵀx/y on y > 0, so the function is convex.
