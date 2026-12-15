# Makefile for the m=6 prime-field index calculus lane.
#
# Single-command entry point for downstream consumers and CI.  Each
# target corresponds to one reproducible verification plank of the
# lane; "make all" runs the entire pipeline.
#
# Conventions:
#   - PYTHON_DIR  = the Python lane top-level (where the runbook lives).
#   - RUST_DIR    = the Rust port subdirectory.
#   - The lane uses python3 + cargo; this Makefile shells out to
#     those directly.  Make is universal on the lane's CI images.

PYTHON_DIR   := research/cuberoot_fp_m6_20261206
RUST_DIR     := research/cuberoot_fp_m6_20261206_rust
PYTHON_TESTS := $(PYTHON_DIR)/tests
PYTEST       := python3 -m pytest

.PHONY: help all runbook python-tests rust-build rust-test \
        rust-clippy rust-fmt rust-bench rust-doc rust-audit \
        clean

# ---- help ---------------------------------------------------------------

help:
	@echo "m=6 lane Makefile (post-v47).  Targets:"
	@echo ""
	@echo "  make all           - run the entire 9-step runbook + Rust gates"
	@echo "  make runbook       - run_cuberoot_fp_m6_20261206/src/run_runbook.py"
	@echo "  make python-tests  - pytest against $(PYTHON_TESTS)/"
	@echo "  make rust-build    - cargo build --release --locked"
	@echo "  make rust-test     - cargo test --release --locked"
	@echo "  make rust-clippy   - cargo clippy --all-targets -- -D warnings"
	@echo "  make rust-fmt      - cargo fmt --check"
	@echo "  make rust-bench    - cargo bench --bench cuberoot_fp_m6 --no-run"
	@echo "  make rust-doc      - cargo doc --release --no-deps"
	@echo "  make rust-audit    - cargo audit --no-fetch"
	@echo "  make clean         - remove local build artifacts (target/, __pycache__, .pytest_cache/)"
	@echo ""

# ---- all ----------------------------------------------------------------

all: python-tests rust-build rust-test rust-clippy rust-fmt rust-bench rust-doc rust-audit runbook
	@echo "[make all] OK"

# ---- runbook / python ----------------------------------------------------

runbook:
	@echo "[runbook] $(PYTHON_DIR)/src/run_runbook.py"
	cd $(PYTHON_DIR) && python3 src/run_runbook.py

python-tests:
	@echo "[python-tests] pytest against $(PYTHON_TESTS)/"
	cd $(PYTHON_DIR) && $(PYTEST) tests/

# ---- rust ---------------------------------------------------------------

rust-build:
	cd $(RUST_DIR) && cargo build --release --locked

rust-test:
	cd $(RUST_DIR) && cargo test --release --locked

rust-clippy:
	cd $(RUST_DIR) && cargo clippy --release --no-deps --all-targets -- -D warnings

rust-fmt:
	cd $(RUST_DIR) && cargo fmt --check

rust-bench:
	cd $(RUST_DIR) && cargo bench --bench cuberoot_fp_m6 --no-run

rust-doc:
	cd $(RUST_DIR) && cargo doc --release --no-deps

rust-audit:
	@if command -v cargo-audit >/dev/null 2>&1 || cargo audit --help >/dev/null 2>&1; then \
		cd $(RUST_DIR) && cargo audit --no-fetch ; \
	else \
		echo "[rust-audit] cargo-audit not on PATH; skipping." >&2 ; \
	fi

# ---- clean ---------------------------------------------------------------

clean:
	rm -rf $(RUST_DIR)/target
	rm -rf $(PYTHON_DIR)/.pytest_cache
	find $(PYTHON_DIR) -type d -name __pycache__ -prune -exec rm -rf {} +

# Reproduce the published timing analysis offline.
.PHONY: aps-report aps-test
aps-report:
	cd tools/aps-report && cargo run --offline --locked --release

aps-test:
	cd tools/aps-report && cargo test --offline --locked
