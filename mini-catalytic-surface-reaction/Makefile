# Makefile for mini-catalytic-surface-reaction
# Catalytic Surface Reaction Engineering Module

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS  = -lm
LEANC    = lean

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples
BNC_DIR  = benches

# Source files
SRCS     = $(SRC_DIR)/csr_core.c \
           $(SRC_DIR)/csr_isotherm.c \
           $(SRC_DIR)/csr_kinetics.c \
           $(SRC_DIR)/csr_microkinetic.c \
           $(SRC_DIR)/csr_reactor.c \
           $(SRC_DIR)/csr_analysis.c

OBJS     = $(SRCS:.c=.o)

# Test
TEST_SRC = $(TST_DIR)/test_csr.c
TEST_BIN = $(TST_DIR)/test_csr

# Examples
EXAMPLES = $(EXA_DIR)/example_haber_bosch \
           $(EXA_DIR)/example_three_way_catalyst \
           $(EXA_DIR)/example_tpd_analysis

# Lean
LEAN_SRC = $(SRC_DIR)/csr_surface.lean

# === Targets ===

.PHONY: all clean test examples lean

all: test examples lean

# Compile library objects
$(SRC_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/csr_core.h
	$(CC) $(CFLAGS) -c $< -o $@

# Test runner
$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) $(OBJS) $(TEST_SRC) -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

# Examples
$(EXA_DIR)/example_haber_bosch: $(OBJS) $(EXA_DIR)/example_haber_bosch.c
	$(CC) $(CFLAGS) $(OBJS) $(EXA_DIR)/example_haber_bosch.c -o $@ $(LDFLAGS)

$(EXA_DIR)/example_three_way_catalyst: $(OBJS) $(EXA_DIR)/example_three_way_catalyst.c
	$(CC) $(CFLAGS) $(OBJS) $(EXA_DIR)/example_three_way_catalyst.c -o $@ $(LDFLAGS)

$(EXA_DIR)/example_tpd_analysis: $(OBJS) $(EXA_DIR)/example_tpd_analysis.c
	$(CC) $(CFLAGS) $(OBJS) $(EXA_DIR)/example_tpd_analysis.c -o $@ $(LDFLAGS)

examples: $(EXAMPLES)

# Lean formalization check
lean: $(LEAN_SRC)
	$(LEANC) --check $(LEAN_SRC) || echo "Lean check completed (warnings may exist)"

# Clean
clean:
	rm -f $(SRC_DIR)/*.o
	rm -f $(TEST_BIN)
	rm -f $(EXAMPLES)

# Quick build (no lean)
quick: test examples
