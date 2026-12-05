# Makefile for pcst_fast C++ library and Python bindings

CXX = g++
CXXFLAGS_BASE = -std=c++23 -O3 -Wall -Wextra -pedantic -fPIC -ffp-contract=off
# No -ffast-math: it breaks the infinity handling of the core algorithm (see setup.py).
# -ffp-contract=off: no fused multiply-add contraction, so that results (and the golden corpus
# fingerprints) do not depend on the compiler or the target CPU.
CXXFLAGS_RELEASE = $(CXXFLAGS_BASE) -DNDEBUG -march=native -fomit-frame-pointer -flto
CXXFLAGS_DEBUG = $(CXXFLAGS_BASE) -g
LDFLAGS =
LDFLAGS_RELEASE = -O3 -flto
LDLIBS = -pthread

SRCDIR = src
INCLUDEDIR = include
TESTDIR = tests
BINDINGSDIR = bindings/python
EXTERNALDIR = external

OBJDIR = obj
OBJDIR_RELEASE = $(OBJDIR)/release
OBJDIR_DEBUG = $(OBJDIR)/debug
BINDIR = bin
LIBDIR = lib
PYTHON_MODULE_DIR = .

PYTHON = python3
RM = rm -f
RMDIR = rm -rf
MKDIR_P = mkdir -p

MIN_GCC_MAJOR := 13
MIN_GCC_MINOR := 0
MIN_CLANG_MAJOR := 15
MIN_CLANG_MINOR := 0

INCLUDES = -I$(INCLUDEDIR) \
           -I$(EXTERNALDIR)/googletest/googletest/include \
           -I$(EXTERNALDIR)/pybind11/include

# Headers of the interpreter itself ($(PYTHON)-config does not exist in virtual environments).
PYTHON_CFLAGS := -I$(shell $(PYTHON) -c "import sysconfig; print(sysconfig.get_paths()['include'])")
# Extension modules must not link against libpython (the interpreter provides the symbols);
# linking it breaks statically-linked Python builds. macOS needs dynamic lookup instead.
ifeq ($(shell uname -s),Darwin)
    PYTHON_LDFLAGS := -undefined dynamic_lookup
else
    PYTHON_LDFLAGS :=
endif

CORE_SRCS = $(wildcard $(SRCDIR)/*.cc $(SRCDIR)/pruning/*.cc)
TEST_NAMES = logger end_to_end pcst_core_algorithm radix_queue no_pruner simple_pruner gw_pruner strong_pruner golden_corpus differential pcst_performance
TEST_BASE_SRCS = $(foreach test,$(TEST_NAMES),$(TESTDIR)/$(test)_test.cc)
BINDING_SRC = $(BINDINGSDIR)/pcst_fast_pybind.cc
GTEST_SRCS = $(EXTERNALDIR)/googletest/googletest/src/gtest-all.cc
GTEST_MAIN_SRCS = $(EXTERNALDIR)/googletest/googletest/src/gtest_main.cc

CORE_OBJS_RELEASE = $(patsubst $(SRCDIR)/%.cc,$(OBJDIR_RELEASE)/src/%.o,$(filter %.cc,$(CORE_SRCS)))
BINDING_OBJS_RELEASE = $(patsubst $(BINDINGSDIR)/%.cc,$(OBJDIR_RELEASE)/bindings/%.o,$(filter %.cc,$(BINDING_SRC)))
CORE_OBJS_DEBUG = $(patsubst $(SRCDIR)/%.cc,$(OBJDIR_DEBUG)/src/%.o,$(filter %.cc,$(CORE_SRCS)))
TEST_BASE_OBJS_DEBUG = $(patsubst $(TESTDIR)/%.cc,$(OBJDIR_DEBUG)/tests/%.o,$(filter %.cc,$(TEST_BASE_SRCS)))
GTEST_OBJS_DEBUG = $(patsubst $(EXTERNALDIR)/googletest/googletest/src/%.cc,$(OBJDIR_DEBUG)/gtest/%.o,$(GTEST_SRCS))
GTEST_MAIN_OBJS_DEBUG = $(patsubst $(EXTERNALDIR)/googletest/googletest/src/%.cc,$(OBJDIR_DEBUG)/gtest/%.o,$(GTEST_MAIN_SRCS))
# The original pcst_fast package (tests/reference), reference implementation of the tests below.
ORIGINAL_OBJS_DEBUG = $(OBJDIR_DEBUG)/tests/reference/original_pcst.o
TESTS_WITH_ORIGINAL = differential pcst_core_algorithm

TEST_EXECS = $(patsubst $(TESTDIR)/%.cc,$(BINDIR)/%,$(filter %.cc,$(TEST_BASE_SRCS)))
PYTHON_MODULE_NAME = pcst_fast
_PYTHON_EXT_CMD = $(PYTHON) -c "import sysconfig; suffix = sysconfig.get_config_var('EXT_SUFFIX'); print(suffix if suffix is not None else sysconfig.get_config_var('SO'))"
_PYTHON_EXT_RAW := $(shell $(_PYTHON_EXT_CMD))
ifeq ($(_PYTHON_EXT_RAW),)
    $(warning Failed to get Python EXT_SUFFIX/SO using command: $(_PYTHON_EXT_CMD))
	PYTHON_MODULE_EXT := .so
else
	PYTHON_MODULE_EXT := $(strip $(_PYTHON_EXT_RAW))
endif
ifeq ($(strip $(PYTHON_MODULE_DIR)),.)
    PYTHON_MODULE = $(PYTHON_MODULE_NAME)$(PYTHON_MODULE_EXT)
else
    PYTHON_MODULE = $(PYTHON_MODULE_DIR)/$(PYTHON_MODULE_NAME)$(PYTHON_MODULE_EXT)
endif

# Dynamic Release target directory inclusion
DIRS_TO_CREATE = $(filter-out ., $(OBJDIR_RELEASE)/src $(OBJDIR_RELEASE)/src/pruning $(OBJDIR_RELEASE)/bindings \
                   $(OBJDIR_RELEASE)/tests $(OBJDIR_RELEASE)/tests/pruning $(OBJDIR_RELEASE)/gtest \
                   $(OBJDIR_DEBUG)/src $(OBJDIR_DEBUG)/src/pruning $(OBJDIR_DEBUG)/tests $(OBJDIR_DEBUG)/tests/pruning $(OBJDIR_DEBUG)/tests/reference $(OBJDIR_DEBUG)/gtest \
                   $(BINDIR) $(LIBDIR) $(PYTHON_MODULE_DIR))

.PHONY: all test test_python clean python_binding run_tests build_tests check_compiler astyle content benchmark

check_compiler:
	@echo "--- Checking Compiler Version ---"
	@{ \
	CXX_TO_CHECK='$(CXX)'; \
	CXX_BASENAME=$$(basename $$CXX_TO_CHECK); \
	CXX_VERSION_STR=$$($$CXX_TO_CHECK --version 2>/dev/null || echo "unknown"); \
	CXX_MAJOR_VER=0; \
	CXX_MINOR_VER=0; \
	COMPILER_TYPE=unknown; \
	IS_GCC=0; IS_CLANG=0; \
	if echo "$$CXX_BASENAME" | grep -q -E 'g\+\+'; then IS_GCC=1; \
	elif echo "$$CXX_BASENAME" | grep -q -E 'gcc'; then IS_GCC=1; \
	elif echo "$$CXX_VERSION_STR" | grep -i -q 'gcc' && ! echo "$$CXX_VERSION_STR" | grep -i -q 'clang'; then IS_GCC=1; fi; \
	if echo "$$CXX_BASENAME" | grep -q -E 'clang\+\+'; then IS_CLANG=1; \
	elif echo "$$CXX_VERSION_STR" | grep -i -q 'clang'; then IS_CLANG=1; fi; \
	if [ $$IS_GCC -eq 1 ]; then \
		COMPILER_TYPE=g++; MIN_MAJOR_REQ=$(MIN_GCC_MAJOR); MIN_MINOR_REQ=$(MIN_GCC_MINOR); \
		VER_PARSED=$$(echo "$$CXX_VERSION_STR" | grep -o -E '[0-9]+\.[0-9]+\.?[0-9]*' | head -n 1); \
		if [ -n "$$VER_PARSED" ]; then \
			CXX_MAJOR_VER=$$(echo $$VER_PARSED | cut -d. -f1); \
			CXX_MINOR_VER=$$(echo $$VER_PARSED | cut -d. -f2); \
		fi; \
	elif [ $$IS_CLANG -eq 1 ]; then \
		COMPILER_TYPE=clang++; MIN_MAJOR_REQ=$(MIN_CLANG_MAJOR); MIN_MINOR_REQ=$(MIN_CLANG_MINOR); \
		VER_PARSED=$$(echo "$$CXX_VERSION_STR" | grep -o -E 'version [0-9]+\.[0-9]+\.?[0-9]*' | head -n 1 | grep -o -E '[0-9]+\.[0-9]+\.?[0-9]*'); \
		if [ -n "$$VER_PARSED" ]; then \
			CXX_MAJOR_VER=$$(echo $$VER_PARSED | cut -d. -f1); \
			CXX_MINOR_VER=$$(echo $$VER_PARSED | cut -d. -f2); \
		fi; \
	fi; \
	echo "Compiler: $$COMPILER_TYPE ($$CXX_TO_CHECK), Version: $$CXX_MAJOR_VER.$$CXX_MINOR_VER"; \
	echo "Minimum Required: $$MIN_MAJOR_REQ.$$MIN_MINOR_REQ"; \
	if [ "$$COMPILER_TYPE" = "unknown" ]; then \
		echo "Warning: Compiler type not recognized. Skipping version check."; \
	elif ! ( [ $$CXX_MAJOR_VER -gt $$MIN_MAJOR_REQ ] || { [ $$CXX_MAJOR_VER -eq $$MIN_MAJOR_REQ ] && [ $$CXX_MINOR_VER -ge $$MIN_MINOR_REQ ]; } ); then \
		echo "Error: Minimum required $$COMPILER_TYPE version is $$MIN_MAJOR_REQ.$$MIN_MINOR_REQ. Found $$CXX_MAJOR_VER.$$CXX_MINOR_VER." >&2; \
		exit 1; \
	else \
		echo "Version check passed."; \
	fi; \
	}
	@echo "--- End Compiler Version Check ---"


all: check_compiler python_binding

astyle:
	@echo "Formatting C++ files"
	astyle --style=google --mode=c --recursive --suffix=none --exclude=tests/reference/original "src/*.cc" "include/*.h" "tests/*.cc" "tests/*.h" "bindings/*.cc"

content:
	@echo "Generate repository content"
	@if [ -f content.py ]; then $(PYTHON) content.py; else echo "content.py not found (it is not part of the repository)." >&2; exit 1; fi

python_binding: check_compiler $(PYTHON_MODULE)

$(PYTHON_MODULE): | $(PYTHON_MODULE_DIR) $(DIRS_TO_CREATE)

$(PYTHON_MODULE): $(BINDING_OBJS_RELEASE) $(CORE_OBJS_RELEASE)
	@echo "Linking Python module $@"
	$(CXX) $(CXXFLAGS_RELEASE) $(LDFLAGS_RELEASE) $(BINDING_OBJS_RELEASE) $(CORE_OBJS_RELEASE) $(PYTHON_CFLAGS) $(PYTHON_LDFLAGS) -o "$@" -shared $(LDLIBS)

# The Python tests run after the C++ ones, also with -j (not as a parallel prerequisite).
test: check_compiler run_tests
	@$(MAKE) --no-print-directory test_python

# Python tests (tests/test_pcst_fast.py, standard unittest; pytest collects them too). They run
# the module built by python_binding for $(PYTHON), so they need numpy, like the module itself:
# without numpy they are skipped with a warning (REQUIRE_PYTHON_TESTS=1 makes that an error).
# Example with a virtual environment: make test PYTHON=.venv/bin/python
test_python:
	@if $(PYTHON) -c "import numpy" 2>/dev/null; then \
		$(MAKE) --no-print-directory python_binding && \
		echo "--- Running Python tests ($(PYTHON)) ---" && \
		PYTHONPATH="$(CURDIR)$${PYTHONPATH:+:$$PYTHONPATH}" $(PYTHON) -m unittest discover -s $(TESTDIR) -p 'test_*.py' && \
		echo "Python tests passed."; \
	elif [ "$(REQUIRE_PYTHON_TESTS)" = "1" ]; then \
		echo "Error: $(PYTHON) cannot import numpy: the Python tests cannot run." >&2; \
		exit 1; \
	else \
		echo "WARNING: Python tests SKIPPED: $(PYTHON) cannot import numpy (run e.g. make test PYTHON=/path/to/python; REQUIRE_PYTHON_TESTS=1 makes this an error)." >&2; \
	fi

build_tests: check_compiler $(TEST_EXECS)

$(BINDIR)/%_test: | $(BINDIR) $(DIRS_TO_CREATE)

$(BINDIR)/%_test: $(OBJDIR_DEBUG)/tests/%_test.o $(CORE_OBJS_DEBUG) $(GTEST_OBJS_DEBUG) $(GTEST_MAIN_OBJS_DEBUG)
	@echo "Linking test executable $@"
	$(CXX) $(CXXFLAGS_DEBUG) $(LDFLAGS) $^ -o $@ $(LDLIBS)

$(foreach test,$(TESTS_WITH_ORIGINAL),$(BINDIR)/$(test)_test): $(ORIGINAL_OBJS_DEBUG)

run_tests: build_tests
	@echo "Running tests..."
	@for testexec in $(TEST_EXECS); do \
		echo "--- Running $$testexec ---"; \
		./$$testexec || exit 1; \
		echo ""; \
	done
	@echo "All tests passed."

# Aggressive Release-optimized benchmark compilation targets
benchmark: check_compiler $(BINDIR)/pcst_performance_benchmark
	@echo "--- Running Highly Optimized Performance Benchmark ---"
	./$(BINDIR)/pcst_performance_benchmark

$(BINDIR)/pcst_performance_benchmark: $(OBJDIR_RELEASE)/tests/pcst_performance_test.o $(CORE_OBJS_RELEASE) $(OBJDIR_RELEASE)/gtest/gtest-all.o $(OBJDIR_RELEASE)/gtest/gtest_main.o
	@echo "Linking release benchmark executable $@"
	$(CXX) $(CXXFLAGS_RELEASE) $(LDFLAGS_RELEASE) $^ -o $@ $(LDLIBS)

$(OBJDIR_RELEASE)/tests/%.o: $(TESTDIR)/%.cc | $(OBJDIR_RELEASE)/tests $(DIRS_TO_CREATE)
	@echo "Compiling (Release Test) $<"
	$(CXX) $(CXXFLAGS_RELEASE) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_RELEASE)/gtest/%.o: $(EXTERNALDIR)/googletest/googletest/src/%.cc | $(OBJDIR_RELEASE)/gtest $(DIRS_TO_CREATE)
	@echo "Compiling gtest (Release) $*.cc"
	$(CXX) $(CXXFLAGS_RELEASE) $(INCLUDES) -I$(EXTERNALDIR)/googletest/googletest -c $< -o $@

$(OBJDIR_RELEASE)/src/%.o: $(SRCDIR)/%.cc | $(OBJDIR_RELEASE)/src $(DIRS_TO_CREATE)
	@echo "Compiling (Release) $<"
	$(CXX) $(CXXFLAGS_RELEASE) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_RELEASE)/src/pruning/%.o: $(SRCDIR)/pruning/%.cc | $(OBJDIR_RELEASE)/src/pruning $(DIRS_TO_CREATE)
	@echo "Compiling (Release) $<"
	$(CXX) $(CXXFLAGS_RELEASE) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_RELEASE)/bindings/%.o: $(BINDINGSDIR)/%.cc | $(OBJDIR_RELEASE)/bindings $(DIRS_TO_CREATE)
	@echo "Compiling (Release) $<"
	$(CXX) $(CXXFLAGS_RELEASE) $(INCLUDES) $(PYTHON_CFLAGS) -MMD -MP -c $< -o $@

$(OBJDIR_DEBUG)/src/%.o: $(SRCDIR)/%.cc | $(OBJDIR_DEBUG)/src $(DIRS_TO_CREATE)
	@echo "Compiling (Debug) $<"
	$(CXX) $(CXXFLAGS_DEBUG) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_DEBUG)/src/pruning/%.o: $(SRCDIR)/pruning/%.cc | $(OBJDIR_DEBUG)/src/pruning $(DIRS_TO_CREATE)
	@echo "Compiling (Debug) $<"
	$(CXX) $(CXXFLAGS_DEBUG) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_DEBUG)/tests/%.o: $(TESTDIR)/%.cc | $(OBJDIR_DEBUG)/tests $(DIRS_TO_CREATE)
	@echo "Compiling (Debug) $<"
	$(CXX) $(CXXFLAGS_DEBUG) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_DEBUG)/tests/pruning/%.o: $(TESTDIR)/pruning/%.cc | $(OBJDIR_DEBUG)/tests/pruning $(DIRS_TO_CREATE)
	@echo "Compiling (Debug) $<"
	$(CXX) $(CXXFLAGS_DEBUG) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJDIR_DEBUG)/gtest/%.o: $(EXTERNALDIR)/googletest/googletest/src/%.cc | $(OBJDIR_DEBUG)/gtest $(DIRS_TO_CREATE)
	@echo "Compiling gtest (Debug) $*.cc"
	$(CXX) $(CXXFLAGS_DEBUG) $(INCLUDES) -I$(EXTERNALDIR)/googletest/googletest -c $< -o $@

$(DIRS_TO_CREATE):
	@$(MKDIR_P) $@

clean:
	@echo "Cleaning build files..."
	$(RMDIR) $(OBJDIR) $(BINDIR) $(LIBDIR)
	@echo "Attempting to remove Python module pattern: $(PYTHON_MODULE)"
	$(RM) $(PYTHON_MODULE) || echo "Python module '$(PYTHON_MODULE)' not found or already removed."
	@echo "Clean complete."

DEPFILES_RELEASE = $(CORE_OBJS_RELEASE:.o=.d) $(BINDING_OBJS_RELEASE:.o=.d) $(OBJDIR_RELEASE)/tests/pcst_performance_test.d
DEPFILES_DEBUG = $(CORE_OBJS_DEBUG:.o=.d) $(TEST_BASE_OBJS_DEBUG:.o=.d) $(ORIGINAL_OBJS_DEBUG:.o=.d) $(GTEST_OBJS_DEBUG:.o=.d) $(GTEST_MAIN_OBJS_DEBUG:.o=.d)
-include $(DEPFILES_RELEASE) $(DEPFILES_DEBUG)