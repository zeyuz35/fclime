# fclime

A fork and overhaul of the original `fastclime` package (Pang, Liu, and
Vanderbei, 2014) with a focus on thread and memory safety.
The original `fastclime` package relied on custom memory macros and pointer
operations that were error prone.

`fclime` rewrites the core C routines with improved safety guarantees, adds
grid-mode evaluation, incremental zero-restart stepping (`fclime_init()` /
`fclime_step()`), degeneracy guards, and two design-constrained CLIME variants
(`fclime.BK17()` and `fclime.ZKL15()`).

```r
remotes::install_github("zeyuz35/fclime@dev")
```

## Cross-Platform Note

Due to the nature of the parametric simplex algorithm — which makes discrete
pivot decisions at each iteration — different CPU architectures (x86 vs ARM)
can produce up to ~20% divergence in any individual solution along the
regularization path.
This is expected behavior: both solutions are mathematically valid CLIME
estimates, they simply converge along different valid trajectories.
