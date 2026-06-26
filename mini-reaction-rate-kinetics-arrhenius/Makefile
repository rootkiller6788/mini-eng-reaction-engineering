# Makefile for mini-reaction-rate-kinetics-arrhenius
# Reaction Rate Kinetics & Arrhenius Equation Module

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -pedantic -O2 -g
LDFLAGS  = -lm
INCLUDES = -Iinclude

SRC_DIR  = src
TEST_DIR = tests
EXAMPLE_DIR = examples
BENCH_DIR = benches
BUILD_DIR = build

SRCS = $(SRC_DIR)/arrhenius.c \
       $(SRC_DIR)/reaction_rate.c \
       $(SRC_DIR)/rate_integration.c \
       $(SRC_DIR)/arrhenius_fit.c \
       $(SRC_DIR)/eyring.c \
       $(SRC_DIR)/thermal_safety.c

OBJS = $(patsubst $(SRC_DIR)/%.c,$(BUILD_DIR)/%.o,$(SRCS))

.PHONY: all
all: $(OBJS)
	@echo "Library objects built: $(OBJS)"
	@echo "Run 'make test' to run tests."

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c
	@mkdir -p $(BUILD_DIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

.PHONY: test
test: $(TEST_DIR)/test_arrhenius $(TEST_DIR)/test_reaction_rate
	@echo "=== Running test_arrhenius ==="
	@$(TEST_DIR)/test_arrhenius
	@echo ""
	@echo "=== Running test_reaction_rate ==="
	@$(TEST_DIR)/test_reaction_rate

$(TEST_DIR)/test_arrhenius: $(TEST_DIR)/test_arrhenius.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(TEST_DIR)/test_reaction_rate: $(TEST_DIR)/test_reaction_rate.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: examples
examples: $(EXAMPLE_DIR)/example_shelf_life $(EXAMPLE_DIR)/example_reactor_sizing $(EXAMPLE_DIR)/example_thermal_runaway
	@echo "All examples built."

$(EXAMPLE_DIR)/example_shelf_life: $(EXAMPLE_DIR)/example_shelf_life.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLE_DIR)/example_reactor_sizing: $(EXAMPLE_DIR)/example_reactor_sizing.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

$(EXAMPLE_DIR)/example_thermal_runaway: $(EXAMPLE_DIR)/example_thermal_runaway.c $(OBJS)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: bench
bench: $(BENCH_DIR)/bench_arrhenius
	@$(BENCH_DIR)/bench_arrhenius

$(BENCH_DIR)/bench_arrhenius: $(BENCH_DIR)/bench_arrhenius.c $(OBJS)
	$(CC) $(CFLAGS) -O3 $(INCLUDES) $< $(OBJS) $(LDFLAGS) -o $@

.PHONY: clean
clean:
	rm -rf $(BUILD_DIR)
	rm -f $(TEST_DIR)/test_arrhenius $(TEST_DIR)/test_reaction_rate
	rm -f $(EXAMPLE_DIR)/example_shelf_life $(EXAMPLE_DIR)/example_reactor_sizing $(EXAMPLE_DIR)/example_thermal_runaway
	rm -f $(BENCH_DIR)/bench_arrhenius
	@echo "Clean done."

.PHONY: lines
lines:
	@echo "=== include/ ==="
	@wc -l include/*.h
	@echo "=== src/ (.c) ==="
	@wc -l src/*.c
	@echo "=== src/ (.lean) ==="
	@wc -l src/*.lean
	@echo "=== TOTAL include/ + src/ ==="
	@cat include/*.h src/*.c | wc -l
