# Mini Combustion Flame Structure - Makefile
# Knowledge: L1-L9 combustion flame structure and dynamics

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm
AR = ar
ARFLAGS = rcs

SRCS = src/flame_types.c src/flame_speed.c src/flame_structure.c \
       src/flame_stability.c src/flame_turbulent.c src/flame_emissions.c
OBJS = $(SRCS:.c=.o)
LIB = libflame.a

TEST_SRCS = tests/test_flame_types.c tests/test_flame_speed.c \
            tests/test_flame_structure.c tests/test_flame_stability.c \
            tests/test_flame_turbulent.c tests/test_flame_emissions.c
TEST_BINS = $(TEST_SRCS:.c=.test)

EXAMPLE_SRCS = examples/example_bunsen_flame.c \
               examples/example_diffusion_flame.c \
               examples/example_gas_turbine.c \
               examples/example_emissions.c
EXAMPLE_BINS = $(EXAMPLE_SRCS:.c=.exe)

.PHONY: all clean test examples

all: $(LIB)

$(LIB): $(OBJS)
	$(AR) $(ARFLAGS) $@ $^

src/%.o: src/%.c include/flame_types.h
	$(CC) $(CFLAGS) -c $< -o $@

tests/%.test: tests/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lflame $(LDFLAGS) -o $@

test: $(TEST_BINS)
	@echo "Running tests..."
	@passed=0; failed=0; \
	for t in $(TEST_BINS); do \
		if ./$$t 2>&1; then \
			echo "  PASS: $$t"; \
			passed=$$((passed+1)); \
		else \
			echo "  FAIL: $$t"; \
			failed=$$((failed+1)); \
		fi; \
	done; \
	echo ""; \
	echo "Results: $$passed passed, $$failed failed"; \
	if [ $$failed -gt 0 ]; then exit 1; fi

examples/%.exe: examples/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lflame $(LDFLAGS) -o $@

examples: $(EXAMPLE_BINS)

clean:
	rm -f $(OBJS) $(LIB) $(TEST_BINS) $(EXAMPLE_BINS)

lines:
	@echo "include/ lines: $$(cat include/*.h 2>/dev/null | wc -l)"
	@echo "src/ lines: $$(cat src/*.c 2>/dev/null | wc -l)"
	@echo "Total (include+src): $$(cat include/*.h src/*.c 2>/dev/null | wc -l)"
