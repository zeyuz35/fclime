# fclime

R package (fork/overhaul of `fastclime`) for sparse precision matrix estimation via parametric simplex method.

## Verification Protocol

**CVXR ground truth implementations:**

- Vanilla CLIME: `tests/testthat/setup.R`

The fclime C implementation must produce results consistent with CVXR.

**Running tests:**

```bash
devtools::test(filter = "CVXR")      # Vanilla ground truth tests
```

**Tolerances:**

- Frobenius relative error < 0.15 (15%)
- Correlation > 0.95

If fclime diverges significantly, the C code has a bug.

---

### Known/Expected Issues

| Issue | Severity | Status | Notes |
|-------|----------|--------|-------|
| Cross-platform divergence (x86 vs ARM ~20%) | Low | **KNOWN** | Expected behavior, mathematically valid |
| Lambda threshold warning | Low | **EXPECTED** | Algorithm behavior - some columns may not reach lambda |

---

## Directory Agents

Each subdirectory has its own `AGENTS.md` with specialized guidance:

- **[R/](R/AGENTS.md)** — R source code conventions
- **[src/](src/AGENTS.md)** — C code and memory safety
- **[tests/](tests/AGENTS.md)** — testing guide
- **[scratch/](scratch/AGENTS.md)** — development scripts
- **[smoke/](smoke/AGENTS.md)** — parity reference scripts
- **[data/](data/AGENTS.md)** — package data

---

## Build & Check

```bash
R CMD INSTALL .
R CMD check --as-cran .
devtools::test()
```

## Architecture

- `R/` — R wrapper functions
- `src/` — compiled C source (dantzig.c, fastlp.c, paralp.c, lu.c, linalg.c, parametric.c, tree.c, heap.c)
- `src/myalloc.h` — custom memory macros: MALLOC, CALLOC, REALLOC, FREE
- `tests/testthat/` — test suite (testthat edition 3)
- `scratch/` — CV loop development scripts
- `smoke/` — parity reference scripts

## Core Functions

- `fclime(x, ...)` — main solver
- `fclime_init(x, ...)` / `fclime_step(state, ...)` / `fclime_free(state)` — incremental stepper
- `fclime.BK17(X, ...)` / `fclime.ZKL15(X, ...)` — design-constrained CLIME variants
- `fclime.selector(object, lambda, adj = TRUE)` — solution path selector
- `dantzig(X, y, lambda, nlambda)` — Dantzig selector
- `fastlp(obj, mat, rhs)` — generic LP solver
- `paralp(obj, mat, rhs, obj_bar, rhs_bar)` — parametric LP solver

## Key Test Tolerances

| Check | Tolerance |
|-------|-----------|
| Diagonal values | `0.2` |
| Numerical results | `1e-6` |
| Matrix symmetry | `1e-12` |

## Style

- R code: roxygen2 for docs (`roxygen2::roxygenize()`)
- C code: use `memory.h` and `FC_CALLOC`/`FC_FREE` macros.
