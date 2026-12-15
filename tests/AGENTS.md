# tests/ — Test Suite

## Running Tests

```bash
devtools::test()                          # All tests
devtools::test(filter = "CVXR")           # CVXR ground-truth parity
devtools::test(filter = "memory")         # Memory and threading tests
R CMD check --as-cran .                   # Full package check
```

## Test Layout (SSOT)

- `setup.R` — CVXR ground-truth `CLIME_CVXR()` helper (centered ML covariance, `CVXR::psolve()`).
- `test-fastclime.R` — Generator topology/identity oracles, orthogonal `dantzig` hand oracle, `dantzig` and `fastclime` LP feasibility, `fastclime.selector` symmetrization/adjacency hand oracle, `fastlp` and `paralp` hand oracles.
- `test-memory-threading.R` — Closed-form diagonal inverse, early-stopping memory bound, carry-forward, `max_steps = 1L`, `data.frame`/integer inputs, C sparsity formula oracle, `sparsity = FALSE`, `adj = FALSE`, single-row selector regression, and `nthreads` serial-vs-parallel parity.
- `test-CVXR-parity.R` — Ground-truth parity against `CLIME_CVXR` (Frobenius relative error < 0.15, correlation > 0.95).
- `test-input-validation.R` — `dantzig.selector` exact index oracle and representative input guards for `dantzig`, `fastlp`, `paralp`, `fastclime`, and `fastclime.selector`.
- `test-methods.R` — S3 `print`/`plot`/`coef` methods for `"fastclime.generator"`, `"dantzig.generator"`, `"dantzig"`, `"fastclime"`, and `"fastclime.selector"`.

## Conventions

- Edition 3 (`Config/testthat/edition: 3` in `DESCRIPTION`).
- Use `withr::local_seed(27935248)` (incrementing by 1 if multiple seeds are needed) and `withr::local_pdf(NULL)` for base-graphics tests.
- Name fixture objects `<class>_obj` (avoid `fit`).
