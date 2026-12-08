# Reading plan

## Recognize a model before choosing a solver

Start with [convex sets](02.md) and [convex functions](03.md). Write the domain alongside each formula. Then use [optimization problems](04.md) to separate a convex model from a nonconvex expression that may admit an equivalent convex reformulation. For an equality constraint, ask whether the feasible condition is affine before invoking convex-programming guarantees.

## Decide what would certify success

Read [duality](05.md) before treating a solver's stopping message as evidence. A feasible primal point supplies an upper bound for a minimization; a feasible dual point supplies a lower bound. To compare two solvers, record their bounds and residuals on the original model, not merely the objective value at a possibly infeasible point.

| If you need to… | Read… | Check… |
| --- | --- | --- |
| Allocate a constrained budget | [4](04.md) and [5](05.md) | Are nonnegativity, units and equality residuals correct? |
| Fit noisy data | [6](06.md) and [7](07.md) | Does the loss represent the error you actually care about? |
| Find the nearest feasible point | [8](08.md) and the [simplex lab](simplex-lab.md) | Is the displacement in the appropriate normal cone? |
| Diagnose a solver | [9](09.md), [10](10.md), [11](11.md) and the [barrier lab](barrier-lab.md) | Do descent, feasibility and gap checks answer different questions? |

## Consult the reference appendices as needed

[Appendix A](appendix-a.md) covers mathematical conventions, [B](appendix-b.md) revisits two-quadratic problems, and [C](appendix-c.md) connects numerical linear algebra to structured solves. Numbered sections and subsections point to the [authors' corrected printing](https://web.stanford.edu/~boyd/cvxbook/); all explanations, review questions and examples in this guide are original.
