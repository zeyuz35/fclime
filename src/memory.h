#ifndef FASTCLIME_MEMORY_H
#define FASTCLIME_MEMORY_H

#include <R.h>
#include <setjmp.h>
#include <stdint.h>
#include <stdlib.h>

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L &&                \
    !defined(__STDC_NO_THREADS__)
#define FC_THREAD_LOCAL _Thread_local
#elif defined(__GNUC__) || defined(__clang__)
#define FC_THREAD_LOCAL __thread
#elif defined(_MSC_VER)
#define FC_THREAD_LOCAL __declspec(thread)
#else
#define FC_THREAD_LOCAL
#endif

#if defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L
#define FC_NORETURN _Noreturn
#elif defined(__GNUC__) || defined(__clang__)
#define FC_NORETURN __attribute__((noreturn))
#else
#define FC_NORETURN
#endif

extern FC_THREAD_LOCAL jmp_buf *fc_oom_jmp_buf;

static inline FC_NORETURN void fc_oom_fail(const char *msg) {
    if (fc_oom_jmp_buf != NULL) {
        longjmp(*fc_oom_jmp_buf, 1);
    }
    Rf_error("%s", msg);
}

static inline void *fc_malloc_safe(size_t n, size_t size) {
    if (n == 0)
        n = 1;
    if (size == 0)
        size = 1;
    if (n > SIZE_MAX / size) {
        fc_oom_fail("Allocation size overflow");
    }
    void *ptr = malloc(n * size);
    if (!ptr) {
        fc_oom_fail("Memory allocation failed");
    }
    return ptr;
}

static inline void *fc_calloc_safe(size_t n, size_t size) {
    if (n == 0)
        n = 1;
    if (size == 0)
        size = 1;
    if (n > SIZE_MAX / size) {
        fc_oom_fail("Allocation size overflow");
    }
    void *ptr = calloc(n, size);
    if (!ptr) {
        fc_oom_fail("Memory allocation failed");
    }
    return ptr;
}

static inline void *fc_realloc_safe(void *old_ptr, size_t n, size_t size) {
    if (n == 0)
        n = 1;
    if (size == 0)
        size = 1;
    if (n > SIZE_MAX / size) {
        fc_oom_fail("Allocation size overflow");
    }
    void *new_ptr = realloc(old_ptr, n * size);
    if (!new_ptr) {
        fc_oom_fail("Memory allocation failed");
    }
    return new_ptr;
}

#define FC_MALLOC(n, size) fc_malloc_safe((n), (size))
#define FC_CALLOC(n, size) fc_calloc_safe((n), (size))
#define FC_REALLOC(ptr, n, size) fc_realloc_safe((ptr), (n), (size))

// Free and nullify macro.
#define FC_FREE(ptr)                                                           \
    do {                                                                       \
        if ((ptr) != NULL) {                                                   \
            free((ptr));                                                       \
            (ptr) = NULL;                                                      \
        }                                                                      \
    } while (0)

#endif // FASTCLIME_MEMORY_H
