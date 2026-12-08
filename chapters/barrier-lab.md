# Lab · Read the gap along a central path

## Parameterize the strict interior

Minimize c₁x₁+c₂x₂ subject to x₁+x₂=1 and x≥0. The exact optimum is min(c₁,c₂), attained at a corner unless the costs tie. To follow the logarithmic barrier path, minimize t·cᵀx−log x₁−log x₂ for t>0 and x strictly positive along the line.

Let u be the higher-cost coordinate (at most 1/2), and let s=t·|c₁−c₂|. The stationary equation after clearing positive denominators is su(1−u)+2u−1=0. Bisection brackets the root on [0,1/2]. The code checks it against the rationalized small root 2/(2+s+√(s²+4)), including s=0.

## Certify the original LP, not just the barrier problem

The perturbed complementarity multipliers are λᵢ=1/(t xᵢ). With equality multiplier ν, stationarity requires cᵢ+ν−λᵢ=0. The dual objective is −ν with cᵢ+ν≥0. The test checks agreement of both inferred ν values and takes the larger for its numerical bound. At exact centrality the primal–dual gap equals Σxᵢλᵢ=2/t, not the barrier objective. A duality-gap certificate concerns the original LP.

## Try it

- [Python source](../examples/barrier.py)
- [Rust source](../examples/barrier.rs)

```sh
python3 examples/barrier.py
rustc --edition=2021 -D warnings examples/barrier.rs -o barrier-lab
./barrier-lab
```

Each implementation verifies 81 pairs of costs at eight t values (648 points), plus the equal-cost and invalid-t cases. Increase t within the tested range and compare the gap with the actual error to min(c₁,c₂). The bound need not be tight. See [duality](05.md) and [interior-point methods](11.md).
