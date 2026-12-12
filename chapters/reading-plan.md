# Reading plan

These notes are written to be studied on their own. Each chapter states learning outcomes, gives precise definitions and results with the derivations an exam asks for, works examples through every step, lists common mistakes, ends with a cheat sheet, and closes with practice problems that have full solutions. You can learn the material from the notes alone; the book is useful as a second explanation and as a reference, not as a requirement.

## Prerequisites

- **Linear algebra:** matrix–vector products, rank, range and nullspace, solving linear systems, inverses, orthogonality and projections, eigenvalues and eigenvectors of symmetric matrices, positive (semi)definite matrices, norms. If "AᵀA is positive definite when A has independent columns" is not obvious to you, review this first.
- **Multivariable calculus:** partial derivatives, gradients ∇f and Hessians ∇²f, the chain rule, first- and second-order Taylor approximations, and conditions for local minima of smooth functions.
- **Helpful but not required:** basic probability (expectations, Gaussian distributions) for [Chapter 7](07.md), and some programming in Python for the labs.

[Appendix A](appendix-a.md) collects the linear algebra and calculus facts the notes rely on; skim it before you start and return to it whenever a step uses an unfamiliar identity.

## Suggested order

1. **Introduction:** [Chapter 1](01.md) for the vocabulary, the three tractable classes (least squares, linear programming, convex optimization) and the problem-solving workflow.
2. **Theory core, in order:** [convex sets](02.md), [convex functions](03.md), [convex optimization problems](04.md), [duality](05.md). Each depends on the previous one; do the practice problems before moving on. Duality is the hardest and most examined part, so budget the most time for it.
3. **Algorithms:** [unconstrained minimization](09.md), [equality-constrained minimization](10.md), [interior-point methods](11.md), with the [barrier lab](barrier-lab.md) after Chapter 11. These need Chapters 3–5, not the application chapters.
4. **Applications, in any order:** [approximation and fitting](06.md), [statistical estimation](07.md), [geometric problems](08.md) with the [simplex lab](simplex-lab.md). Each chapter mostly reuses Part I.
5. **Reference appendices** as needed: [B](appendix-b.md) for problems with two quadratic functions and [C](appendix-c.md) for numerical linear algebra behind fast Newton steps.

A course that ends before the algorithms usually covers 1–5 plus parts of 6–8; a course focused on methods covers 1–5 and 9–11. For exam preparation, rework the worked examples without looking, then attempt each practice problem before reading its solution.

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
