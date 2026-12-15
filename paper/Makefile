# Run from this directory or use make -C paper from the repository root.
# Override BUILD to put intermediates outside the source tree.
BUILD ?= .build
DOC := quadratic-minimax
FIGS := bounds deletion counting cross-block
PICS := $(addprefix $(BUILD)/,$(addsuffix .pdf,$(FIGS)))
# Timestamp of the research snapshot. Use the same clock for Cairo and pdfTeX.
export SOURCE_DATE_EPOCH := 1797345897
export FORCE_SOURCE_DATE := 1
export TZ := UTC
LATEX := pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode
.PHONY: all
all: $(DOC).pdf

$(BUILD):
	mkdir -p "$@"

$(BUILD)/%.pdf: ../docs/figures/%.svg Makefile | $(BUILD)
	rsvg-convert --format=pdf --output="$@" "$<"

$(DOC).pdf: $(DOC).tex $(PICS) Makefile
	$(LATEX) -output-directory="$(BUILD)" "$<"
	$(LATEX) -output-directory="$(BUILD)" "$<"
	@! grep -E 'Overfull |undefined references|multiply defined|Rerun to get|^!' "$(BUILD)/$(DOC).log"
	cp "$(BUILD)/$@" "$@"
