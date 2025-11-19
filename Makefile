#dft_times(j)/fft_times(j) Compiler settings
FC = gfortran
FFLAGS = -O3 -march=native -ffast-math -Wall
DEBUG_FLAGS = -g -O0 -Wall -Wextra -fcheck=all -fbacktrace

# Directories
SRC_DIR = src
TEST_DIR = $(SRC_DIR)/tests
OBJ_DIR = obj
BIN_DIR = bin
DATA_DIR = data
FIG_DIR = figures
SCRIPT_DIR = scripts

# Module and object files
MODULES = ft_module wav_module
MOD_SRC  = $(addprefix $(SRC_DIR)/, $(addsuffix .f90, $(MODULES)))
MOD_OBJ  = $(addprefix $(OBJ_DIR)/, $(addsuffix .o, $(MODULES)))

# Test programs
TESTS = test_speed test_autocorrelation test_alpha test_owls test_owls_auto test_correlation test_grid
TEST_BINS = $(addprefix $(BIN_DIR)/, $(TESTS))

# Gnuplot
GNUPLOT = gnuplot
PLOT_SCRIPTS = $(wildcard $(SCRIPT_DIR)/*.gp)

# Default target
.PHONY: all
all: directories $(TEST_BINS)

# Create necessary directories
.PHONY: directories
directories:
	@mkdir -p $(OBJ_DIR) $(BIN_DIR)
	@mkdir -p $(DATA_DIR)/{gaussian,periodic,benchmark,correlation}
	@mkdir -p $(FIG_DIR)/{gaussian,periodic,benchmark,correlation}

# Compile the module
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90 | $(OBJ_DIR)
	$(FC) $(FFLAGS) -c $< -o $@ -J$(OBJ_DIR)

# Pattern rule for test programs
$(BIN_DIR)/test_%: $(TEST_DIR)/test_%.f90 $(MOD_OBJ) | $(BIN_DIR)
	$(FC) $(FFLAGS) -I$(OBJ_DIR) $(MOD_OBJ) $< -o $@
# Run all tests
.PHONY: run
run: all
	@echo "Running all tests..."
	@for test in $(TEST_BINS); do \
		echo ""; \
		echo "========================================"; \
		echo "Running $$test..."; \
		echo "========================================"; \
		cd $(DATA_DIR)/$$(basename $$test | sed 's/test_//') && ../../$$test; \
	done

# Run specific test
.PHONY: run-%
run-%: $(BIN_DIR)/test_%
	@echo "Running test_$*..."
	@cd $(DATA_DIR)/$* && ../../$(BIN_DIR)/test_$*

# Generate all plots
.PHONY: plot
plot: run
	@echo "Generating all plots..."
	@for test in $(TESTS); do \
		name=$(echo $test | sed 's/test_//'); \
		if [ -f $(SCRIPT_DIR)/plot_$name.gp ]; then \
			echo "Running gnuplot for $name..."; \
			cd $(DATA_DIR)/$name && $(GNUPLOT) ../../$(SCRIPT_DIR)/plot_$name.gp; \
		fi; \
	done

# Generate specific plot
.PHONY: plot-%
plot-%: 
	@echo "Generating plot for $*..."
	@cd $(DATA_DIR)/$* && $(GNUPLOT) ../../$(SCRIPT_DIR)/plot_$*.gp

# Complete workflow: compile, run, and plot
.PHONY: complete
complete: all run plot
	@echo "Complete workflow finished!"

# Debug build
.PHONY: debug
debug: FFLAGS = $(DEBUG_FLAGS)
debug: clean all

# Clean object and binary files
.PHONY: clean
clean:
	rm -rf $(OBJ_DIR) $(BIN_DIR)
	rm -f *.mod

# Clean everything including data and figures
.PHONY: distclean
distclean: clean
	rm -rf $(DATA_DIR)/* $(FIG_DIR)/*

# Help target
.PHONY: help
help:
	@echo "Available targets:"
	@echo "  all          - Compile all test programs (default)"
	@echo "  run          - Run all tests"
	@echo "  run-<name>   - Run specific test (e.g., make run-gaussian)"
	@echo "  plot         - Generate all plots"
	@echo "  plot-<name>  - Generate specific plot (e.g., make plot-gaussian)"
	@echo "  complete     - Compile, run, and plot everything"
	@echo "  debug        - Compile with debug flags"
	@echo "  clean        - Remove compiled files"
	@echo "  distclean    - Remove compiled files, data, and figures"
	@echo "  help         - Show this help message"
