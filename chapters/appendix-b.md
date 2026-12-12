# B · Problems involving two quadratic functions

[Author-hosted reference, Appendix B](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=667) · Printed pages 653–659. Original study notes and exercises.

## Learning outcomes

- Write the Lagrange dual of a (possibly nonconvex) quadratic problem with one quadratic constraint as an SDP, and its SDP relaxation.
- State and prove strong duality for that problem under strict feasibility, including the homogenization step and the “zero scale” case.
- State the S-procedure (S-lemma) and use it to certify implications between quadratic inequalities.
- Prove that the joint range {(xᵀAx, xᵀBx)} of two quadratic forms is convex, and give counterexamples for the unit sphere and for three forms.
- Solve trust-region problems (minimize a nonconvex quadratic over a ball) by duality and the secular equation, including the hard case.

**Notation and a basic lemma.** Throughout, fᵢ(x) = xᵀPᵢx + 2qᵢᵀx + rᵢ with Pᵢ ∈ Sⁿ (not necessarily PSD). Homogenize with z = (x, 1) ∈ Rⁿ⁺¹:

```text
fᵢ(x) = zᵀ Mᵢ z,     Mᵢ = [ Pᵢ   qᵢ ]        E = e_{n+1}e_{n+1}ᵀ = [ 0  0 ]
                          [ qᵢᵀ  rᵢ ]                              [ 0  1 ]
```

**Lemma.** f(x) ≥ 0 for all x ∈ Rⁿ iff M ⪰ 0. *Proof.* (⇐) Take z = (x, 1). (⇒) For z = (y, t) with t ≠ 0, zᵀMz = t²f(y/t) ≥ 0. For t = 0, zᵀMz is the limit of (y, ε)ᵀM(y, ε) ≥ 0 as ε → 0. ∎ Consequently f(x) ≥ γ for all x iff M − γE ⪰ 0. This is the only place where nonconvex quadratics become convex objects: “globally nonnegative” is an LMI in the coefficients.

## B.1 Exact dual bounds with one quadratic constraint

Write the minimizing objective as f₀(x) and constrain f₁(x)≤0, both quadratic. For λ≥0, the unconstrained infimum of f₀+λf₁ is a lower bound on the constrained optimum. With a strictly feasible point and a finite optimum value, maximizing that lower bound recovers the optimum value even when the original objective or constraint is nonconvex. This is useful for a trust-region subproblem, not a license to presume equality for arbitrary collections of quadratic constraints.

For quadratics fᵢ=xᵀPᵢx+2qᵢᵀx+rᵢ, a candidate bound γ is equivalent to a positive semidefinite block matrix with blocks P₀+λP₁, q₀+λq₁, and r₀+λr₁−γ. The equivalence follows by homogenizing the quadratic with a final coordinate of one and extending by continuity to zero in that coordinate.

**The problem and its dual.**

```text
(QP1)   minimize f₀(x)   subject to  f₁(x) ≤ 0,        optimal value p*.
```

The dual function is g(λ) = inf_x (f₀ + λf₁)(x) = sup{γ : f₀ + λf₁ − γ ≥ 0 everywhere}, and by the lemma

```text
g(λ) = sup { γ : M₀ + λM₁ − γE ⪰ 0 }

(D)     maximize  γ
        subject to  [ P₀ + λP₁        q₀ + λq₁       ]  ⪰ 0,    λ ≥ 0.
                    [ (q₀ + λq₁)ᵀ     r₀ + λr₁ − γ   ]
```

(D) is an SDP in the two scalars (λ, γ). Explicitly, by the Schur complement: if P₀ + λP₁ ≻ 0 then g(λ) = r₀ + λr₁ − (q₀ + λq₁)ᵀ(P₀ + λP₁)⁻¹(q₀ + λq₁). If P₀ + λP₁ ⪰ 0 is singular, g(λ) is finite iff q₀ + λq₁ ∈ range(P₀ + λP₁), with the pseudo-inverse in place of the inverse. If P₀ + λP₁ has a negative eigenvalue, g(λ) = −∞.

**Theorem (strong duality).** If some x̄ has f₁(x̄) < 0 and p* > −∞, then d* = p* and the dual optimum is attained. Neither f₀ nor f₁ needs to be convex. (Proof in B.4.)

**Global optimality conditions.** Under the theorem's hypotheses, x* is optimal iff there is λ* with

```text
f₁(x*) ≤ 0,  λ* ≥ 0,  λ* f₁(x*) = 0,  (P₀ + λ*P₁)x* + q₀ + λ*q₁ = 0,  P₀ + λ*P₁ ⪰ 0.
```

Sufficiency is elementary: P₀ + λ*P₁ ⪰ 0 makes f₀ + λ*f₁ a convex quadratic, and the gradient condition says x* minimizes it, so g(λ*) = f₀(x*) + λ*f₁(x*) = f₀(x*), and x* is optimal by weak duality. The last condition (curvature) is what replaces convexity of the problem. Necessity: by the theorem λ* exists, and complementary slackness says x* minimizes f₀ + λ*f₁, which forces the gradient to vanish and the Hessian 2(P₀ + λ*P₁) to be PSD.

**SDP relaxation.** Write f₀(x) = tr(P₀xxᵀ) + 2q₀ᵀx + r₀ and replace xxᵀ by a matrix X ⪰ xxᵀ:

```text
(R)     minimize  tr(P₀X) + 2q₀ᵀx + r₀
        subject to  tr(P₁X) + 2q₁ᵀx + r₁ ≤ 0,     Y = [ X   x ]  ⪰ 0.
                                                      [ xᵀ  1 ]
```

By the Schur complement Y ⪰ 0 ⇔ X ⪰ xxᵀ, and X = xxᵀ is feasible for (R) whenever x is feasible for (QP1), so r* ≤ p*. Conversely, for (R)-feasible Y and (D)-feasible (λ, γ):

```text
0 ≤ tr((M₀ + λM₁ − γE)Y) = tr(M₀Y) + λ tr(M₁Y) − γ ≤ tr(M₀Y) − γ,
```

using tr(EY) = 1 and tr(M₁Y) ≤ 0. So r* ≥ d*. Under strict feasibility, d* = p*, hence **d* = r* = p***: the relaxation is tight. An optimal x is recovered from λ* through the global optimality conditions, and Y* = (x*, 1)(x*, 1)ᵀ is a rank-one optimal solution of (R). With many quadratic constraints the relaxation is generally *not* tight: in the two-way partitioning example of [chapter 5](05.md) (n = 4 equality constraints), the SDP bound −12.817 is strictly below p* = −12.

**Trust-region problem.** minimize xᵀPx + 2qᵀx subject to xᵀx ≤ 1, with P ∈ Sⁿ possibly indefinite. Here P₁ = I, q₁ = 0, r₁ = −1, and x = 0 is strictly feasible, so strong duality holds. Let P = Σ μᵢvᵢvᵢᵀ (orthonormal eigenvectors, μ₁ ≤ ⋯ ≤ μₙ) and q̃ᵢ = vᵢᵀq.

```text
f₀ + λf₁ = xᵀ(P + λI)x + 2qᵀx − λ
g(λ) = −Σᵢ q̃ᵢ²/(μᵢ + λ) − λ          for λ > −μ₁
g(−μ₁) = same sum over i with μᵢ > μ₁, if q̃ᵢ = 0 whenever μᵢ = μ₁ (else −∞)
g(λ) = −∞                            for λ < −μ₁
dual: maximize g(λ) over λ ≥ max(0, −μ₁)      (a one-dimensional concave problem)
```

The optimality conditions become (P + λ*I)x* = −q, P + λ*I ⪰ 0 (i.e. λ* ≥ −μ₁), ‖x*‖₂ ≤ 1, λ*(1 − ‖x*‖₂²) = 0. Solving them:

1. **Interior case.** If P ≻ 0 and ‖P⁻¹q‖₂ ≤ 1, then λ* = 0 and x* = −P⁻¹q.
2. **Boundary, easy case.** If neither case 1 nor case 3 applies, λ* > max(0, −μ₁) and ‖x(λ)‖₂ = 1 with x(λ) = −(P + λI)⁻¹q, i.e. the **secular equation**

   ```text
   φ(λ) = Σᵢ q̃ᵢ² / (μᵢ + λ)² = 1.
   ```

   φ is strictly decreasing on (−μ₁, ∞) and tends to 0, so the root is unique when φ exceeds 1 near the left end (always true if q̃₁ ≠ 0, since φ → ∞ as λ ↓ −μ₁). Note that g′(λ) = φ(λ) − 1, so the secular equation is exactly the stationarity condition of the dual.
3. **Hard case.** If case 1 does not apply, μ₁ ≤ 0, q̃ᵢ = 0 for all i with μᵢ = μ₁, and Σ_{μᵢ>μ₁} q̃ᵢ²/(μᵢ − μ₁)² ≤ 1, then λ* = −μ₁, and x* = −(P − μ₁I)†q + τv₁ with τ chosen to make ‖x*‖₂ = 1.

**Worked trust-region example.** P = diag(−1, 2), q = (0.6, 3.2). P is indefinite (μ₁ = −1), so the solution is on the boundary with λ* > 1. Secular equation: 0.36/(λ − 1)² + 10.24/(λ + 2)² = 1. Try λ = 2: 0.36/1 + 10.24/16 = 0.36 + 0.64 = 1 ✓, and the root is unique on (1, ∞). Then

```text
x* = −(P + 2I)⁻¹q = −(0.6/1, 3.2/4) = (−0.6, −0.8),    ‖x*‖₂ = 1
p* = x*ᵀPx* + 2qᵀx* = (−0.36 + 1.28) + 2(−0.36 − 2.56) = 0.92 − 5.84 = −4.92
g(2) = −(0.36/1 + 10.24/4) − 2 = −2.92 − 2 = −4.92.
```

The values match, so x* is globally optimal and λ* = 2 is the optimal multiplier. In the SDP form (D) with λ = 2, γ = −4.92 the matrix is [1 0 0.6; 0 4 3.2; 0.6 3.2 2.92]; its Schur complement 2.92 − (0.36 + 2.56) = 0 shows it is PSD and singular, with null vector (x*, 1) = (−0.6, −0.8, 1). Python check: minimizing over 2,000,001 boundary points and a fine interior grid both give −4.92; the eigenvalues of the 3×3 matrix are (0, 1.188, 6.732).

## B.2 Certifying an implication between quadratics

To certify f₂(x)≤0 ⇒ f₁(x)≥0, find λ≥0 such that f₁+λf₂ is globally nonnegative. On feasible points, f₁≥−λf₂≥0. With a strictly feasible point for f₂, the S-lemma says that the certificate is also necessary. Necessity can fail if there is no strict point: x²≤0 implies x≥0, but x+λx² is negative at some x arbitrarily close to zero for every finite λ≥0.

**S-procedure (S-lemma).** Let f₁, f₂ be quadratics with f₂(x̄) < 0 for some x̄. Then

```text
[ f₂(x) ≤ 0  ⇒  f₁(x) ≥ 0  for all x ]    ⇔    ∃ λ ≥ 0 :  M₁ + λM₂ ⪰ 0.
```

*Proof.* (⇐) is the certificate argument above together with the lemma. (⇒) The implication says that p* = inf{f₁(x) : f₂(x) ≤ 0} ≥ 0; p* < +∞ because x̄ is feasible. B.1's theorem (with objective f₁ and constraint f₂) gives λ ≥ 0 with M₁ + λM₂ − p*E ⪰ 0, hence M₁ + λM₂ ⪰ p*E ⪰ 0. ∎

Testing the right-hand side is an LMI feasibility problem in one scalar, so the S-procedure turns a statement about infinitely many x into a convex test. For two or more constraints f₂,…,f_k ≤ 0, the condition “∃λ ⪰ 0 with M₁ + ΣλᵢMᵢ ⪰ 0” remains **sufficient** but is no longer necessary in general (the procedure is “lossy”), which is why it is used as a conservative tool in robust control and robust optimization.

**Example 1.** Does ‖x‖₂² ≤ 1 imply x₁ + x₂ ≤ √2 (x ∈ R²)? Take f₁ = √2 − x₁ − x₂ and f₂ = x₁² + x₂² − 1. f₁ + λf₂ is minimized at x = (1, 1)/(2λ), with value √2 − 1/(2λ) − λ. This is ≥ 0 iff λ² − √2λ + ½ ≤ 0, i.e. (λ − 1/√2)² ≤ 0, so λ = 1/√2 is the (unique) certificate. In matrix form,

```text
M₁ + λM₂ = [ 1/√2   0     −1/2 ]
           [ 0      1/√2  −1/2 ]      eigenvalues 0, 0.7071, 1.4142 (checked)  ⇒  ⪰ 0.
           [ −1/2  −1/2   1/√2 ]
```

**Example 2 (the trust-region bound as an implication).** The worked example of B.1 says ‖x‖₂² ≤ 1 ⇒ xᵀPx + 2qᵀx + 4.92 ≥ 0, with certificate λ = 2: xᵀ(P + 2I)x + 2qᵀx + 4.92 − 2 = (x − x*)ᵀ(P + 2I)(x − x*) ≥ 0, a sum of squares (using (P + 2I)x* = −q and x*ᵀ(P + 2I)x* = 2.92).

## B.3 The two coordinates that preserve convexity

For symmetric A and B, look at the pairs (xᵀAx,xᵀBx) with unrestricted x. This set is a convex cone and equals the image of all positive semidefinite X under X↦(tr(AX),tr(BX)). Consequently, replacing xxᵀ by general positive semidefinite X does not enlarge the set of measured pairs. The unit-vector image is a different object and need not be convex; with A=diag(1,−1) and B having off-diagonal entries 1 and diagonal entries 0, the unit-vector pairs form a circle.

**Theorem (convexity of the joint range).** W = {(xᵀAx, xᵀBx) : x ∈ Rⁿ} is a convex cone.

*Proof.* It is a cone: (√s x) gives s times the pair, for s ≥ 0. For convexity, fix x, y and restrict to the plane z = sx + ty, (s, t) ∈ R². Both forms become binary quadratic forms, and on the unit circle (s, t) = (cos φ, sin φ) each one equals

```text
a cos²φ + 2b sinφ cosφ + c sin²φ = (a + c)/2 + ((a − c)/2) cos 2φ + b sin 2φ.
```

So, as φ runs over [0, π), the pair traces the curve C = {c₀ + T(cos ψ, sin ψ) : ψ ∈ [0, 2π)} for some vector c₀ and 2×2 matrix T: an ellipse, possibly degenerate (a segment or a point), traversed completely. Let Ĉ = c₀ + T·(unit disk) be the filled ellipse, a compact convex set. The image of the plane is {r·w : r ≥ 0, w ∈ C}. This equals the cone K̂ = {r·w : r ≥ 0, w ∈ Ĉ}: if T is singular then C = Ĉ; otherwise C is the boundary of Ĉ, and for w ∈ Ĉ, w ≠ 0, the ray {sw : s > 0} leaves the compact set Ĉ at a boundary point s₂w ∈ C with s₂ > 0, so rw = (r/s₂)(s₂w) lies in the cone over C. A cone generated by a convex set is convex. Hence the image of the plane is convex, and it contains the pairs of both x and y, so it contains the segment between them. ∎

**PSD image.** {(tr(AX), tr(BX)) : X ⪰ 0} = W. Indeed X = xxᵀ gives W ⊆ image. Conversely X = Σ vⱼvⱼᵀ (eigendecomposition) gives (tr(AX), tr(BX)) = Σⱼ (vⱼᵀAvⱼ, vⱼᵀBvⱼ), a sum of points of the convex cone W, which lies in W. So for two quadratic forms, the rank-one constraint X = xxᵀ can be dropped at no cost. This is the engine behind the tight relaxation of B.1.

**What fails.**

- *Unit vectors (existing example).* With A = diag(1, −1), B = [0 1; 1 0] and x = (cos θ, sin θ): (xᵀAx, xᵀBx) = (cos 2θ, sin 2θ), the unit circle, which is not convex (it misses its centre). The full image W, however, is the whole plane, as the theorem predicts.
- *Three forms.* The map x ↦ (x₁², x₂², x₁x₂) on R² has image {(a, b, c) : a, b ≥ 0, c² = ab}. It contains (1, 0, 0) and (0, 1, 0) but not their midpoint (½, ½, 0), since 0² ≠ ¼. So the theorem does not extend to three forms (for general n), which is why one quadratic constraint (objective + constraint = two forms after homogenization, plus the fixed coordinate handled in B.4) is the boundary of exactness.

## B.4 How the separation proof handles zero scale

The proof homogenizes both quadratics with a shared extra coordinate, applies the convexity of B.3 to the two resulting forms, separates their joint range from the open “strictly better and strictly feasible” quadrant, and uses strict feasibility to normalize the separator. The only delicate point is a homogenized witness whose extra coordinate is zero: it represents a direction, not a point of Rⁿ, and must be pushed back to nonzero scale before it can be rescaled.

**Proof of the strong-duality theorem of B.1.** Assume f₁(x̄) < 0 and p* finite. Let M₀′ = M₀ − p*E, so zᵀM₀′z = f₀(x) − p* at z = (x, 1).

1. **A convex cone.** By B.3 applied to the symmetric matrices M₁ and M₀′ in Rⁿ⁺¹, S = {(zᵀM₁z, zᵀM₀′z) : z ∈ Rⁿ⁺¹} is a convex cone.
2. **Disjointness from the open quadrant** Q = {(u, w) : u < 0, w < 0}. Suppose z = (x, t) has zᵀM₁z < 0 and zᵀM₀′z < 0.
   - If t ≠ 0, then dividing by t² gives f₁(x/t) < 0 and f₀(x/t) < p*, contradicting the definition of p*.
   - If t = 0 (the zero-scale case), both inequalities are strict and the quadratic forms are continuous, so (x, ε) satisfies them too for small ε ≠ 0. That reduces to the first case.

   Strictness is what makes this perturbation legitimate; with a nonstrict inequality (zᵀM₁z ≤ 0) a perturbation could break feasibility. That is why the proof separates from the *open* quadrant.
3. **Separation.** S and Q are disjoint convex sets, so there are (μ, ν) ≠ 0 and α with μu + νw ≥ α on S and μu + νw ≤ α on Q. Since S is a cone containing 0, α ≤ 0 and in fact μu + νw ≥ 0 on S (a negative value could be scaled to −∞). Letting u → −∞ or w → −∞ in Q shows μ ≥ 0 and ν ≥ 0.
4. **Normalization (uses strict feasibility).** If ν = 0, then μ > 0 and μ·f₁(x̄) ≥ 0 at z = (x̄, 1), contradicting f₁(x̄) < 0. So ν > 0. Put λ = μ/ν ≥ 0. Then zᵀ(M₀′ + λM₁)z ≥ 0 for all z, i.e.

   ```text
   M₀ + λM₁ − p*E ⪰ 0,
   ```

   so (λ, γ = p*) is feasible for (D), d* ≥ p*. Weak duality gives d* = p*, attained at (λ, p*). ∎

Where each hypothesis is used: convexity of S (B.3) needs exactly two forms; strict feasibility is used only in step 4 (the analogue of ruling out a vertical hyperplane in Slater's theorem); finiteness of p* is needed to define M₀′. If there is no strictly feasible point, the existing B.2 example (x² ≤ 0) shows that a multiplier may fail to exist.

## Worked check

**Question:** Minimize −x² over x²−9≤0 and supply a global certificate. **Answer:** x=±3 achieves −9. At λ=1, the Lagrangian is −x²+(x²−9)=−9 for every x, establishing a matching lower bound. This proof does not require the objective to be convex.

(Check against the global optimality conditions: P₀ + λ*P₁ = −1 + 1 = 0 ⪰ 0, the gradient (P₀ + λ*P₁)x* = 0 vanishes, and f₁(±3) = 0 gives complementary slackness. The Hessian condition holds with equality, which is why every x minimizes the Lagrangian.)

## Common mistakes and exam traps

- **Assuming exactness with several quadratic constraints.** Zero gap and a tight SDP relaxation are guaranteed for *one* constraint (under strict feasibility); with two or more they generally fail.
- **Forgetting the curvature condition.** For nonconvex quadratics, stationarity plus complementary slackness is not enough: P₀ + λ*P₁ ⪰ 0 is part of the global optimality conditions. A stationary point on the sphere with P + λI indefinite is not the global minimizer.
- **Dropping strict feasibility.** Without a point with f₁(x̄) < 0, the S-lemma and dual attainment can fail (x² ≤ 0 ⇒ x ≥ 0 has no certificate).
- **Confusing W with the image of the unit sphere.** The range over all x is convex; over unit vectors it can be a circle.
- **Missing the hard case** in trust-region problems: if q is orthogonal to the bottom eigenvector, the secular equation may have no root with λ > −μ₁; then λ* = −μ₁ and a multiple of v₁ is added.
- **Sign of the constant in the trust-region dual:** f₁ = xᵀx − 1 contributes −λ to g.

## Cheat sheet

```text
fᵢ(x) = xᵀPᵢx + 2qᵢᵀx + rᵢ = (x,1)ᵀMᵢ(x,1);   f ≥ γ everywhere ⇔ M − γE ⪰ 0
Dual of min f₀ s.t. f₁ ≤ 0:    max γ  s.t.  M₀ + λM₁ − γE ⪰ 0,  λ ≥ 0
Strong duality:                f₁(x̄) < 0 and p* finite ⇒ d* = p*, dual attained
Global optimality:             (P₀+λP₁)x + q₀+λq₁ = 0,  P₀+λP₁ ⪰ 0,  λ ≥ 0,  λf₁(x) = 0,  f₁(x) ≤ 0
SDP relaxation:                X ⪰ xxᵀ, linear in (X, x); tight: r* = d* = p*
S-lemma:                       [f₂ ≤ 0 ⇒ f₁ ≥ 0] ⇔ ∃λ ≥ 0: M₁ + λM₂ ⪰ 0   (if f₂(x̄) < 0)
Joint range:                   {(xᵀAx, xᵀBx)} convex cone = {(tr AX, tr BX) : X ⪰ 0}
Trust region:                  g(λ) = −Σ q̃ᵢ²/(μᵢ+λ) − λ,  λ ≥ max(0, −μ₁)
                               secular: Σ q̃ᵢ²/(μᵢ+λ)² = 1;  hard case λ* = −μ₁
```

## Practice problems

**1.** Minimize x₁² − 3x₂² subject to x₁² + x₂² ≤ 1. Give p*, the dual and λ*.

**Solution.** Here q = 0, so g(λ) = inf xᵀ(P + λI)x − λ = −λ when P + λI = diag(1 + λ, λ − 3) ⪰ 0, i.e. λ ≥ 3, and −∞ otherwise. The dual maximizes −λ over λ ≥ 3: d* = −3 at λ* = 3. Primal: x₁² − 3x₂² ≥ −3(x₁² + x₂²) ≥ −3 on the disk, with equality at x = (0, ±1), so p* = −3 = d*. Conditions: (P + 3I)x* = diag(4, 0)(0, ±1) = 0 = −q ✓, P + 3I ⪰ 0 ✓, ‖x*‖ = 1 ✓. Since q = 0 is orthogonal to the bottom eigenvector, this is a (trivial) hard case: λ* = −μ₁ = 3.

**2.** Minimize −x² + 2x subject to x² ≤ 4 (x ∈ R) by duality.

**Solution.** f₀ + λf₁ = (λ − 1)x² + 2x − 4λ. For λ > 1 it is minimized at x = −1/(λ − 1), so g(λ) = −1/(λ − 1) − 4λ; for λ ≤ 1, g = −∞ (at λ = 1 the function is linear). g′(λ) = 1/(λ − 1)² − 4 = 0 gives λ − 1 = ½, λ* = 1.5, d* = −2 − 6 = −8. The corresponding x* = −1/(0.5) = −2 is feasible with f₀(−2) = −4 − 4 = −8 = d*, so it is optimal (the other endpoint gives f₀(2) = 0). Strict feasibility (x = 0) guarantees this zero gap even though the objective is concave.

**3.** Find the largest c such that ‖x‖₂ ≤ 1 implies x₁x₂ ≥ c for x ∈ R², with an S-procedure certificate.

**Solution.** By symmetry the minimum of x₁x₂ on the disk is at x = (1, −1)/√2, value −½, so c = −½. Certificate with f₁ = x₁x₂ + ½ and f₂ = x₁² + x₂² − 1: λ = ½ gives f₁ + ½f₂ = ½(x₁² + 2x₁x₂ + x₂²) = ½(x₁ + x₂)² ≥ 0. So ‖x‖ ≤ 1 ⇒ x₁x₂ + ½ ≥ −½f₂ ≥ 0. For any c > −½ the point (1, −1)/√2 violates the implication, so no certificate exists for it.

**4.** For P = diag(−1, 2) and q = (0, 1), solve the trust-region problem minimize xᵀPx + 2qᵀx subject to ‖x‖₂ ≤ 1.

**Solution.** μ₁ = −1 with v₁ = e₁, and q̃₁ = 0: hard-case candidate. The secular function on λ > 1 is φ(λ) = 1/(λ + 2)² ≤ 1/9 < 1, so it has no root and λ* = −μ₁ = 1. Then (P + I)x = −q means 0·x₁ = 0 and 3x₂ = −1, so x₂ = −1/3 and x₁ = τ is free; ‖x‖ = 1 gives τ = ±√8/3 ≈ ±0.9428. Value: −8/9 + 2/9 − 2/3 = −4/3. Dual: g(1) = −q̃₂²/(μ₂ + 1) − 1 = −1/3 − 1 = −4/3, matching (the range condition q ∈ range(P + I) holds). A boundary scan in Python gives the minimum −1.3333 at (±0.9428, −0.3333).

**5.** Show that the three-form range of B.3 fails to be convex, and explain why this does not contradict the tightness of the SDP relaxation of B.1, which involves three matrices M₀, M₁, E.

**Solution.** The set {(x₁², x₂², x₁x₂)} contains (1, 0, 0) and (0, 1, 0) but not (½, ½, 0), as shown in B.3. The proof of B.1 never needs the joint range of three forms. The fixed coordinate (zᵀEz = t² = 1) is handled by homogenization: S involves only M₁ and M₀′ = M₀ − p*E, two forms, and the zero-scale case t = 0 is removed by perturbation (B.4). Tightness of the relaxation then follows from weak conic duality r* ≥ d* combined with d* = p*, not from convexity of a three-dimensional range.
