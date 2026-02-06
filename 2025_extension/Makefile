REPORT_MD ?= $(shell ls -1t 2025_EXTENSION_REPORT_*.md 2>/dev/null | head -n 1)
REPORT_PDF ?= $(patsubst %.md,%.pdf,$(REPORT_MD))

PANDOC ?= pandoc
PDF_ENGINE ?= xelatex

.PHONY: help pdf clean

help:
	@echo "Targets:"
	@echo "  make pdf    Build PDF from the newest 2025_EXTENSION_REPORT_*.md"
	@echo "Variables:"
	@echo "  REPORT_MD=...     (default: newest 2025_EXTENSION_REPORT_*.md)"
	@echo "  PDF_ENGINE=...    (default: xelatex; try lualatex if needed)"

pdf:
	@test -n "$(REPORT_MD)" || (echo "No 2025_EXTENSION_REPORT_*.md found." && exit 1)
	@python make_total_aslr_extension_examples_figure.py
	@python make_supporting_diagnostics_figures.py
	@python plot_sigma_pred_undercoverage.py --out figures/sigma_pred_undercoverage_by_lead.png
	$(PANDOC) "$(REPORT_MD)" \
		--pdf-engine="$(PDF_ENGINE)" \
		-V mainfont="DejaVu Sans" \
		-V monofont="DejaVu Sans Mono" \
		-V linkcolor=blue \
		-o "$(REPORT_PDF)"
	@echo "Wrote $(REPORT_PDF)"

clean:
	@rm -f 2025_EXTENSION_REPORT_*.pdf
