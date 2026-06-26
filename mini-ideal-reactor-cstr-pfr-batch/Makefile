# Makefile for mini-ideal-reactor-cstr-pfr-batch
# Chemical Reaction Engineering — Ideal Reactors (CSTR/PFR/Batch)
#
# Reference: Levenspiel (1999), Fogler (2016)
#
# Targets:
#   make          — build all examples and tests
#   make test     — build and run tests
#   make examples — build example programs
#   make clean    — remove built artifacts

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -Iinclude -D_USE_MATH_DEFINES
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

# Source files (library)
SRC = src/ideal_reactor.c \
      src/design_equation.c \
      src/kinetics.c \
      src/rtd.c \
      src/energy_balance.c \
      src/reactor_comparison.c

OBJ = $(SRC:.c=.o)

# Headers
HEADERS = include/ideal_reactor.h \
          include/design_equation.h \
          include/kinetics.h \
          include/rtd.h \
          include/energy_balance.h \
          include/reactor_comparison.h

# Test
TEST_SRC = tests/test_all.c
TEST_BIN = build/test_all

# Examples
EXAMPLE_SRC = examples/example_cstr_sizing.c \
              examples/example_pfr_batch.c \
              examples/example_rtd_analysis.c

EXAMPLE_BIN = $(EXAMPLE_SRC:examples/%.c=build/%)

# Static library
LIB = build/libidealreactor.a

# Build directories
BUILD_DIR = build

.PHONY: all test examples clean lib

all: lib test examples

# Create build directory
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# Compile source files
$(BUILD_DIR)/%.o: src/%.c $(HEADERS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Build static library
lib: $(LIB)

$(LIB): $(OBJ:src/%.o=$(BUILD_DIR)/%.o) | $(BUILD_DIR)
	$(AR) $(ARFLAGS) $@ $(OBJ:src/%.o=$(BUILD_DIR)/%.o)

# Tests
$(TEST_BIN): $(TEST_SRC) $(LIB) $(HEADERS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -lidealreactor $(LDFLAGS) -o $@

test: $(TEST_BIN)
	./$(TEST_BIN)

# Example programs
build/example_cstr_sizing: examples/example_cstr_sizing.c $(LIB) $(HEADERS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -lidealreactor $(LDFLAGS) -o $@

build/example_pfr_batch: examples/example_pfr_batch.c $(LIB) $(HEADERS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -lidealreactor $(LDFLAGS) -o $@

build/example_rtd_analysis: examples/example_rtd_analysis.c $(LIB) $(HEADERS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -lidealreactor $(LDFLAGS) -o $@

examples: $(EXAMPLE_BIN)

# Clean
clean:
	rm -rf $(BUILD_DIR) src/*.o

# Help
help:
	@echo "Available targets:"
	@echo "  make          - Build library, tests, and examples"
	@echo "  make test     - Run test suite"
	@echo "  make examples - Build example programs"
	@echo "  make clean    - Remove build artifacts"
	@echo "  make lib      - Build static library only"
	@echo ""
	@echo "Run examples:"
	@echo "  ./build/example_cstr_sizing"
	@echo "  ./build/example_pfr_batch"
	@echo "  ./build/example_rtd_analysis"
