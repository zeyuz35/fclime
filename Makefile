CLANG_TIDY ?= $(shell command -v clang-tidy || echo /opt/homebrew/opt/llvm/bin/clang-tidy)
CPPCHECK   ?= cppcheck
R_INCLUDE  := $(shell R RHOME)/include
SDK_FLAGS  := $(shell if [ "$$(uname -s)" = "Darwin" ]; then printf -- "-isysroot %s" "$$(xcrun --show-sdk-path)"; fi)
OMP_INC    := $(shell if [ -d /opt/homebrew/opt/libomp/include ]; then printf -- "-isystem /opt/homebrew/opt/libomp/include -Xclang -fopenmp"; fi)
MAX_LINES  ?= 1000
C_FILES    ?= src/parametric_core.c src/parametric.c src/parametric_step.c
ALL_C_FILES := $(wildcard src/*.c)

.PHONY: lint-c lint-c-all clang-tidy cppcheck check-line-limit format-c

lint-c: check-line-limit clang-tidy cppcheck

lint-c-all:
	$(MAKE) lint-c C_FILES="$(ALL_C_FILES)"

check-line-limit:
	@fail=0; \
	for f in src/*.c src/*.h; do \
		lines=$$(wc -l < "$$f"); \
		if [ "$$lines" -gt "$(MAX_LINES)" ]; then \
			echo "$$f: $$lines lines (exceeds $(MAX_LINES)-line limit)"; \
			fail=1; \
		fi; \
	done; \
	exit $$fail

clang-tidy:
	@test -x "$(CLANG_TIDY)" || { echo "clang-tidy not found (set CLANG_TIDY=...)"; exit 1; }
	$(CLANG_TIDY) --warnings-as-errors='*' $(C_FILES) -- \
		-isystem "$(R_INCLUDE)" $(OMP_INC) $(SDK_FLAGS)

cppcheck:
	$(CPPCHECK) --enable=warning,style,performance,portability \
		--suppressions-list=.cppcheck-suppressions \
		--inline-suppr --error-exitcode=1 -D_OPENMP $(C_FILES)

format-c:
	clang-format -i src/*.c src/*.h
