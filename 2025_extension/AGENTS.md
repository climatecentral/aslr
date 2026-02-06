<INSTRUCTIONS>
## 2025_extension conventions (this directory tree)

- Treat the **authoritative 519-station set** (`combinedclosed_valid_i` minus `DeadIDs`) as the default population for all validation/diagnostic figures and summary statistics unless explicitly asked otherwise.
- When computing anything from quantiles, assume `q0.17`/`q0.83` numeric ordering may be reversed; use an ordered envelope (`min`/`max` around `q0.5`) before deriving spreads like `sigma_budget`.
- After any change that affects the report or its figures (`2025_EXTENSION_REPORT_*.md`, figure scripts, `Makefile`), **rebuild the PDF** via `make pdf`.
- Avoid calling the quantile widening step “optional” in report prose unless explicitly requested.
- Be explicit that `total_aslr_extended_mean` is the linearly extended ASLR time series on the upstream `scenario`/`quantile` grid (not a probabilistic mean across quantiles).
</INSTRUCTIONS>

