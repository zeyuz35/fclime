# src/ — C Source Code

## Critical: Use Custom Memory Macros

All C code MUST use macros from `memory.h` — do not use standard `malloc`/`free`:

```c
#include "memory.h"

FC_MALLOC(ptr, size, type);
FC_CALLOC(ptr, size, type);
FC_REALLOC(ptr, size, type);
FC_FREE(ptr);  // Sets ptr = NULL after free
```

## Memory Leak Pattern

When allocating inside loops, free before next iteration:
```c
for (lambda_idx = 0; lambda_idx < nlambda; lambda_idx++) {
    FC_CALLOC(output_vec, d, double);
    // ... use output_vec ...
    FC_FREE(output_vec);  // Must free each iteration
}
```

## Files

- `dantzig.c` — Dantzig selector solver
- `fastlp.c` — generic LP solver
- `paralp.c` — parametric LP solver
- `lu.c`, `linalg.c`, `tree.c`, `heap.c`, `solver_core.c` — core LU and simplex routines
- `parametric_core.h`, `parametric_core.c` — shared CLIME CSC matrix, cursor, guards, atomic floor, and parallel dispatcher
- `parametric.c` — one-shot parametric CLIME solver (raw-pivot and grid-evaluated modes)
- `parametric_step.c` — incremental / resumable stateful handle (`C_parametric_init`/`step`/`free`)
- `memory.h` — memory macros (FC_MALLOC, FC_CALLOC, FC_REALLOC, FC_FREE)
- `*.h` — headers, do not edit compiled `.o`/`.so` files

## Build & Static Analysis

```bash
R CMD INSTALL .  # Rebuilds everything
make lint-c      # Run clang-tidy (.clang-tidy) and cppcheck (.cppcheck-suppressions)
make lint-c-all  # Run both analyzers across all src/*.c files
make format-c    # Format src/*.c and src/*.h with clang-format
```

## Cross-Platform

x86 vs ARM can diverge ~20% on individual solutions — expected behavior.
