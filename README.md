# Convex Optimization: study companion

Original notes for Stephen Boyd and Lieven Vandenberghe’s *Convex Optimization* (Cambridge University Press, 2004, ISBN 9780521833783). Section IDs and order follow the corrected seventh printing (2009) on the [authors’ book site](https://web.stanford.edu/~boyd/cvxbook/). The topic labels, explanations, checks, diagram, and runnable labs are original. Each chapter is written to be studied on its own, with derivations, proofs, worked examples and solved practice problems; the book remains the reference for its exercises and wider treatment.

## Read locally

From the repository root, run `python3 -m http.server 8000 --bind 127.0.0.1` and open `http://localhost:8000/`. The reader supports chapter and section bookmarks, full-text search, and syntax-highlighted previews. It fetches pinned rendering, sanitization and highlighting scripts from CDNs; the same Markdown is also readable directly under [chapters](chapters/).

## Run the labs

Use Python 3.10+ and a Rust compiler with edition 2021 support. Neither lab needs third-party packages.

```sh
python3 examples/simplex.py
rustc --edition=2021 -D warnings examples/simplex.rs -o simplex-lab
./simplex-lab

python3 examples/barrier.py
rustc --edition=2021 -D warnings examples/barrier.rs -o barrier-lab
./barrier-lab
```

[Simplex projection](chapters/simplex-lab.md) checks the projected point against an exact support search. The [two-variable central path](chapters/barrier-lab.md) compares bisection with a closed-form point and checks the duality gap. These are small examples with moderate input scales, not general-purpose solvers.

The [MIT license](LICENSE) applies to the original companion, not to the referenced book or the reader’s third-party libraries.
