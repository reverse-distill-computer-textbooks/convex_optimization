# B · Problems involving two quadratic functions

[Author-hosted reference, Appendix B](https://web.stanford.edu/~boyd/cvxbook/bv_cvxbook.pdf#page=667) · Printed pages 653–659. Original study notes and exercises.

## B.1 Exact dual bounds with one quadratic constraint

Write the minimizing objective as f₀(x) and constrain f₁(x)≤0, both quadratic. For λ≥0, the unconstrained infimum of f₀+λf₁ is a lower bound on the constrained optimum. With a strictly feasible point and a finite optimum value, maximizing that lower bound recovers the optimum value even when the original objective or constraint is nonconvex. This is useful for a trust-region subproblem, not a license to presume equality for arbitrary collections of quadratic constraints.

For quadratics fᵢ=xᵀPᵢx+2qᵢᵀx+rᵢ, a candidate bound γ is equivalent to a positive semidefinite block matrix with blocks P₀+λP₁, q₀+λq₁, and r₀+λr₁−γ. The equivalence follows by homogenizing the quadratic with a final coordinate of one and extending by continuity to zero in that coordinate.

## B.2 Certifying an implication between quadratics

To certify f₂(x)≤0 ⇒ f₁(x)≥0, find λ≥0 such that f₁+λf₂ is globally nonnegative. On feasible points, f₁≥−λf₂≥0. With a strictly feasible point for f₂, the S-lemma says that the certificate is also necessary. Necessity can fail if there is no strict point: x²≤0 implies x≥0, but x+λx² is negative at some x arbitrarily close to zero for every finite λ≥0.

## B.3 The two coordinates that preserve convexity

For symmetric A and B, look at the pairs (xᵀAx,xᵀBx) with unrestricted x. This set is a convex cone and equals the image of all positive semidefinite X under X↦(tr(AX),tr(BX)). Consequently, replacing xxᵀ by general positive semidefinite X does not enlarge the set of measured pairs. The unit-vector image is a different object and need not be convex; with A=diag(1,−1) and B having off-diagonal entries 1 and diagonal entries 0, the unit-vector pairs form a circle.

## B.4 How the separation proof handles zero scale

Homogenize both quadratics with a shared extra coordinate to obtain the two-dimensional cone from B.3. An infeasible strict violation gives separation from the violating quadrant; strict feasibility lets the separator be normalized to an objective coefficient of one and a nonnegative constraint multiplier. A cone pair represented with nonzero last coordinate gives an ordinary witness by rescaling. A potential witness at last coordinate zero represents a direction, not a finite feasible point. If its constraint value is only zero, mix in a strictly feasible homogenized pair and use the convex cone property before rescaling or taking a feasible ray. This is why omitting either strict feasibility or the zero-coordinate case breaks the proof.

## Worked check

**Question:** Minimize −x² over x²−9≤0 and supply a global certificate. **Answer:** x=±3 achieves −9. At λ=1, the Lagrangian is −x²+(x²−9)=−9 for every x, establishing a matching lower bound. This proof does not require the objective to be convex.
