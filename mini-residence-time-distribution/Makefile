# Makefile for mini-residence-time-distribution
# Residence Time Distribution (RTD) in Chemical Reaction Engineering
#
# References: Levenspiel (1999), Danckwerts (1953), Nauman (2008)

CC := gcc
CFLAGS := -std=c11 -Wall -Wextra -O2 -g
INCLUDES := -I./include
LDFLAGS := -lm

SRC_DIR := src
INC_DIR := include
TST_DIR := tests
EXM_DIR := examples
BLD_DIR := build

# Source files
SRCS := $(wildcard $(SRC_DIR)/*.c)
SRCS := $(filter-out $(SRC_DIR)/rtd.lean, $(SRCS))
OBJS := $(patsubst $(SRC_DIR)/%.c, $(BLD_DIR)/%.o, $(SRCS))

# Test files
TESTS := $(wildcard $(TST_DIR)/*.c)
TEST_BINS := $(patsubst $(TST_DIR)/%.c, $(BLD_DIR)/%.test, $(TESTS))

# Example files
EXAMPLES := $(wildcard $(EXM_DIR)/*.c)
EXAMPLE_BINS := $(patsubst $(EXM_DIR)/%.c, $(BLD_DIR)/%.example, $(EXAMPLES))

.PHONY: all clean test examples run-tests run-examples

all: $(OBJS)
	@echo "[RTD] All objects compiled successfully"
	@echo "[RTD] Object count: $(words $(OBJS))"
	@wc -l $(SRC_DIR)/*.c include/*.h | tail -1

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Link test executables
$(BLD_DIR)/%.test: $(TST_DIR)/%.c $(OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

# Link example executables
$(BLD_DIR)/%.example: $(EXM_DIR)/%.c $(OBJS) | $(BLD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "=============================================="
	@echo " Running RTD Test Suite"
	@echo "=============================================="
	@passed=0; failed=0; \
	for t in $(TEST_BINS); do \
		echo "--- $$(basename $$t) ---"; \
		if ./$$t; then \
			echo "  [PASS] $$(basename $$t)"; \
			passed=$$((passed + 1)); \
		else \
			echo "  [FAIL] $$(basename $$t)"; \
			failed=$$((failed + 1)); \
		fi; \
	done; \
	echo "=============================================="; \
	echo " Results: $$passed passed, $$failed failed"; \
	echo "=============================================="; \
	if [ $$failed -gt 0 ]; then exit 1; fi

run-tests: test

examples: $(EXAMPLE_BINS)
	@echo "=============================================="
	@echo " Running RTD Examples"
	@echo "=============================================="
	@for e in $(EXAMPLE_BINS); do \
		echo "--- $$(basename $$e) ---"; \
		./$$e; \
		echo ""; \
	done

run-examples: examples

count-lines:
	@echo "include/ lines:"
	@wc -l include/*.h
	@echo ""
	@echo "src/ lines (.c files):"
	@wc -l src/*.c
	@echo ""
	@echo "Total include/ + src/:"
	@cat include/*.h src/*.c | wc -l

clean:
	rm -rf $(BLD_DIR)
