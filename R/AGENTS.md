# R/ — R Source Code

## Key Functions

- `fclime()` — main solver, auto-detects data vs covariance matrix by symmetry
- `fclime.selector()` — selects solution path for given lambda
- `dantzig()`, `dantzig.generator()`, `dantzig.selector()` — Dantzig selector
- `fastlp()`, `paralp()` — LP solvers
- `fclime.generator()` — synthetic data, supports `graph` param: "random", "band", "cluster", "hub"

## Conventions

- Use roxygen2 for documentation
- Export only via NAMESPACE (roxygen handles this)
- S3 methods: `print`/`plot`/`coef` for `fclime`, `fclime.BK17`, `fclime.ZKL15`; `plot` for `fclime.selector`; `print` for `fclime_state` and `dantzig.generator`; `print`/`plot` for `fclime.generator`; `print`/`coef` for `dantzig`
- Matrix input: `fclime()` accepts n×d data matrix OR d×d covariance matrix
- `fclime.selector(object, lambda, adj = TRUE)` and `dantzig.selector(object, lambda)` take their model objects directly

## Gotchas

- Do not use `pryr` for memory profiling — use `rlang`, `lobstr`, `sloop`
- When adding exports: add roxygen `@export` tag → run `roxygen2::roxygenize()`
