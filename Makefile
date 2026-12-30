PYTHON ?= python3
MDTEXPDF ?= mdtexpdf
PAPER_PDF := mixed-plaplacian-linear-reduction-sub-airy-dip.pdf

.PHONY: all check c99 figures pdf lean sums verify-sums clean

all: check c99 figures pdf

check:
	@mkdir -p results
	$(PYTHON) -B code/check_mixed_plap.py > results/check_mixed_plap.txt
	@tail -n 1 results/check_mixed_plap.txt

c99:
	bash code/verify_c99.sh
	@grep SUB_AIRY_DIP_CERTIFIED results/c99_cert.txt

figures:
	$(PYTHON) -B code/make_figures.py

pdf: $(PAPER_PDF) intro/intro.pdf

$(PAPER_PDF): paper.md $(wildcard figures/*.png)
	$(MDTEXPDF) convert --read-metadata $< $@

intro/intro.pdf: intro/intro.md $(wildcard figures/*.png)
	cd intro && $(MDTEXPDF) convert --read-metadata intro.md intro.pdf

lean:
	cd lean && lake exe cache get && lake build && lake env lean AxiomsCheck.lean && lake env leanchecker MixedPlapAiry.Basic

sums:
	find paper.md $(PAPER_PDF) intro code figures lean/MixedPlapAiry lean/MixedPlapAiry.lean lean/AxiomsCheck.lean lean/Challenge.lean lean/lakefile.lean lean/lean-toolchain lean/lake-manifest.json results -maxdepth 3 -type f ! -name SHA256SUMS ! -name '*.pyc' | LC_ALL=C sort | xargs sha256sum > results/SHA256SUMS

verify-sums:
	sha256sum -c --quiet results/SHA256SUMS

clean:
	rm -f $(PAPER_PDF) intro/intro.pdf
