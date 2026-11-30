# Common tasks. Every target runs through uv, so the pinned environment in uv.lock is used.
#   make figures   rebuild every figure from the committed tables
#   make derived   rebuild data/derived from the raw Zenodo outputs and compare with the committed tables
#   make format    format the code with ruff
#   make lint      lint the code with ruff
#   make check     formatting and lint checks without changing anything (use before committing)

CODE = analysis zenodo

.PHONY: figures derived format lint check

figures:
	uv run python analysis/make_figures.py

derived:
	uv run python analysis/make_derived.py --check

format:
	uv run ruff format $(CODE)

lint:
	uv run ruff check $(CODE)

check:
	uv run ruff format --check $(CODE)
	uv run ruff check $(CODE)
