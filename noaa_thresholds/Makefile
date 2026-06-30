.PHONY: report report-new-md

REPORT_TZ ?= UTC
REPORT_DATE:=$(shell TZ="$(REPORT_TZ)" date '+%Y-%m-%d')

# By default, we build a date-stamped report for "today" (in REPORT_TZ).
# If today's Markdown doesn't exist, `make report` will copy the most recently
# modified existing report into the dated name before building the PDF.
REPORT_MD ?= REPORT_NOAA_STND_NWS_EXCEEDANCES_$(REPORT_DATE).md
REPORT_PDF_DATED ?= REPORT_NOAA_STND_NWS_EXCEEDANCES_$(REPORT_DATE).pdf

# Optional override if you want to build a dated PDF from a specific source file:
#   make report REPORT_SRC_MD=REPORT_NOAA_STND_NWS_EXCEEDANCES_2026-01-21.md
REPORT_SRC_MD ?= $(REPORT_MD)
RUN_META=analysis_data/run_metadata.json

report: report-new-md $(REPORT_PDF_DATED)

report-new-md:
	@if [ -f "$(REPORT_MD)" ]; then \
		echo "Using existing $(REPORT_MD)"; \
	else \
		src="$$(ls -1t REPORT_NOAA_STND_NWS_EXCEEDANCES_*.md 2>/dev/null | head -n 1)"; \
		if [ -z "$$src" ]; then \
			echo "No existing REPORT_NOAA_STND_NWS_EXCEEDANCES_*.md found to seed $(REPORT_MD)" >&2; \
			exit 1; \
		fi; \
		echo "Seeding $(REPORT_MD) from $$src"; \
		cp -p "$$src" "$(REPORT_MD)"; \
	fi

$(RUN_META): write_run_metadata.py $(REPORT_SRC_MD)
	python write_run_metadata.py

$(REPORT_PDF_DATED): $(REPORT_SRC_MD) $(RUN_META) Makefile
	pandoc -f markdown+pipe_tables+raw_tex $(REPORT_SRC_MD) -o $(REPORT_PDF_DATED) \
		--pdf-engine=xelatex \
		--resource-path=.:figures \
		--metadata title="NOAA Flood-Day Exceedances Using CO-OPS / NWS Thresholds (STND) — Internal Report" \
		--metadata author="Daniel Gilford (co-authored with AI assistance)" \
		--metadata date="$$(TZ="$(REPORT_TZ)" date '+%Y-%m-%d')" \
		-V geometry:margin=1in \
		-V mainfont="Noto Sans" \
		-V monofont="Noto Sans Mono"
