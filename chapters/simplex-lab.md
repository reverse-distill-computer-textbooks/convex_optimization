# Lab · Project onto a simplex

## Derive the threshold from stationarity

Minimize half the squared Euclidean distance from v to x subject to x≥0 and Σxᵢ=m, with m>0. Use θ on the equality and μᵢ≥0 on −xᵢ≤0. Stationarity gives xᵢ−vᵢ+θ−μᵢ=0; complementary slackness gives xᵢμᵢ=0. Thus xᵢ=max(vᵢ−θ,0), with θ chosen to make the coordinates sum to m.

![A point outside a two-coordinate simplex and its perpendicular projection](../diagrams/simplex.svg)

For strictly positive coordinates, θ=(sum of their vᵢ values−m)/k, where k is the number of positive coordinates. After sorting v in descending order, the positive support is a prefix. Once the prefix test first fails, adding a still smaller value cannot restore it. A coordinate equal to θ is zero and is not counted in the strict support.

## Use an independent feasibility oracle

For small integer inputs, enumerate every nonempty subset instead of sorting. If a subset has k entries, compute integer values k·vᵢ−(Σsupport vⱼ−m) and test whether their positivity matches the subset. Each accepted numerator divided by k gives a projected coordinate after clipping to zero. The oracle uses exact integer signs; the tested sort-based implementation also checks primal feasibility, stationarity and complementary slackness in floating point.

## Try it

- [Python source](../examples/simplex.py)
- [Rust source](../examples/simplex.rs)

```sh
python3 examples/simplex.py
rustc --edition=2021 -D warnings examples/simplex.rs -o simplex-lab
./simplex-lab
```

Both versions check 11,715 grid-and-mass cases, a threshold tie, and three invalid inputs. The inputs are moderate in scale. Huge offsets and tiny mass can make the threshold representation numerically unsuitable; use a properly scaled solver for production data. See [duality](05.md) and [projection](08.md).
