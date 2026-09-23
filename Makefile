PY ?= python3
.PHONY: all verify figures palette
all: verify figures
verify:
	$(PY) code/verify.py
	$(PY) code/positivity.py
	$(PY) code/example_numbers.py
figures:
	$(PY) code/figures.py
palette:
	$(PY) code/palette_check.py
