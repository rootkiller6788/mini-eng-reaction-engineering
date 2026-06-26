# Makefile — mini-scale-up-laboratory-to-production
# Reactor scale-up from laboratory to production

CC       := gcc
CFLAGS   := -std=c11 -Wall -Wextra -O2 -g
LDFLAGS  := -lm
AR       := ar
ARFLAGS  := rcs

INCDIR   := include
SRCDIR   := src
TSTDIR   := tests
EXADIR   := examples
DEMDIR   := demos
BLDDIR   := build

# Library sources (C only)
LIB_SRCS := $(SRCDIR)/scale_up_core.c \
            $(SRCDIR)/similarity_analysis.c \
            $(SRCDIR)/scale_up_rules.c \
            $(SRCDIR)/dimensionless_groups.c \
            $(SRCDIR)/pilot_plant_design.c \
            $(SRCDIR)/regime_analysis.c

LIB_OBJS := $(patsubst $(SRCDIR)/%.c,$(BLDDIR)/%.o,$(LIB_SRCS))
LIB_NAME := $(BLDDIR)/libscaleup.a

TEST_SRCS := $(TSTDIR)/test_similarity.c $(TSTDIR)/test_rules.c
TEST_BINS := $(patsubst $(TSTDIR)/%.c,$(BLDDIR)/%,$(TEST_SRCS))

EXAMPLE_SRCS := $(EXADIR)/example_batch_scaleup.c \
                $(EXADIR)/example_cstr_scaleup.c \
                $(EXADIR)/example_fermenter_scaleup.c
EXAMPLE_BINS := $(patsubst $(EXADIR)/%.c,$(BLDDIR)/%,$(EXAMPLE_SRCS))

DEMO_SRC := $(DEMDIR)/scale_up_demo.c
DEMO_BIN := $(BLDDIR)/scale_up_demo

INCLUDES := -I$(INCDIR)

.PHONY: all clean test examples demo lib

all: lib examples demo

lib: $(LIB_NAME)

$(BLDDIR):
	mkdir -p $(BLDDIR)

$(BLDDIR)/%.o: $(SRCDIR)/%.c | $(BLDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

$(LIB_NAME): $(LIB_OBJS)
	$(AR) $(ARFLAGS) $@ $^

$(BLDDIR)/test_%: $(TSTDIR)/test_%.c $(LIB_NAME) | $(BLDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLDDIR) -lscaleup $(LDFLAGS) -o $@

$(BLDDIR)/example_%: $(EXADIR)/example_%.c $(LIB_NAME) | $(BLDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLDDIR) -lscaleup $(LDFLAGS) -o $@

$(DEMO_BIN): $(DEMO_SRC) $(LIB_NAME) | $(BLDDIR)
	$(CC) $(CFLAGS) $(INCLUDES) $< -L$(BLDDIR) -lscaleup $(LDFLAGS) -o $@

examples: $(EXAMPLE_BINS)

demo: $(DEMO_BIN)

test: $(TEST_BINS)
	@echo "=== Running similarity tests ==="
	@LD_LIBRARY_PATH=$(BLDDIR) $(BLDDIR)/test_similarity
	@echo ""
	@echo "=== Running rules & regime tests ==="
	@LD_LIBRARY_PATH=$(BLDDIR) $(BLDDIR)/test_rules
	@echo ""
	@echo "=== All tests passed ==="

clean:
	rm -rf $(BLDDIR)

count:
	@echo "include/ + src/ total lines:"
	@cat $(INCDIR)/*.h $(SRCDIR)/*.c | wc -l

safety:
	@echo "=== Filler detection scan ==="
	@grep -rn "_fn[0-9]" --include="*.c" --include="*.h" . ; test $$? -eq 1 || true
	@grep -rn "_aux[0-9]" --include="*.c" --include="*.h" . ; test $$? -eq 1 || true
	@grep -rn "sorry" --include="*.lean" . ; test $$? -eq 1 || true
	@echo "=== Safety scan done ==="
