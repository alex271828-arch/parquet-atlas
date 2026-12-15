PYTHON ?= python3
NODE ?= node
.PHONY: check atlas-check package

check:
	$(PYTHON) -I -B proof/check.py --evidence

atlas-check:
	$(NODE) atlas/check.mjs

package:
	git archive --format=zip --prefix=parquet-records/ --output=parquet-records-portable.zip HEAD proof results evidence $(shell git ls-tree --name-only HEAD release/snapshot.py)
