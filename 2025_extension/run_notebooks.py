#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path

DEFAULT_NOTEBOOKS = [
    "00_extend_total_aslr_to_2025.ipynb",
    "01_backtest_linear_vs_quadratic.ipynb",
    "02_compare_extension_methods.ipynb",
    "02a_weighted_linear_demo.ipynb",
    "02b_gpr_demo.ipynb",
    "04_inflate_quantiles_with_extension_sigma.ipynb",
    "05_sigma_ext_error_process.ipynb",
]


def execute_notebook(
    notebook_path: Path,
    *,
    cwd: Path,
    kernel_name: str | None,
    timeout: int,
) -> None:
    cmd = [
        "jupyter",
        "nbconvert",
        "--to",
        "notebook",
        "--execute",
        "--stdout",
        f"--ExecutePreprocessor.timeout={timeout}",
    ]
    if kernel_name:
        cmd.append(f"--ExecutePreprocessor.kernel_name={kernel_name}")
    cmd.append(str(notebook_path))

    result = subprocess.run(
        cmd,
        cwd=str(cwd),
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
        text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"Notebook execution failed: {notebook_path.name}\n{result.stderr}"
        )


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Execute notebooks (for validation) without writing an executed .ipynb."
        )
    )
    parser.add_argument(
        "notebooks",
        nargs="*",
        default=DEFAULT_NOTEBOOKS,
        help="Notebook paths (default: the two notebooks in this folder).",
    )
    parser.add_argument(
        "--kernel",
        default=None,
        help="Override kernel name (otherwise use notebook metadata / default).",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=600,
        help="Per-cell timeout in seconds (default: 600).",
    )
    parser.add_argument(
        "--skip-station-plots",
        action="store_true",
        help=(
            "Skip generating per-station PNG plots from the quantile-inflation logic "
            "(default: generate them after notebook execution)."
        ),
    )
    parser.add_argument(
        "--station-plots-scenario",
        default="MID",
        choices=["LOW", "MID", "HIGH"],
        help="Scenario for per-station plots (default: MID).",
    )
    parser.add_argument(
        "--station-plots-limit",
        type=int,
        default=None,
        help="Optional debugging limit for station plots (process only first N).",
    )
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    cwd = root
    os.chdir(cwd)

    notebooks = [Path(p) for p in args.notebooks]
    for nb_path in notebooks:
        if not nb_path.is_absolute():
            nb_path = root / nb_path
        if not nb_path.exists():
            raise FileNotFoundError(str(nb_path))

        print(f"[run_notebooks] executing {nb_path.name} ...", flush=True)
        execute_notebook(
            nb_path, cwd=cwd, kernel_name=args.kernel, timeout=args.timeout
        )

    if not args.skip_station_plots:
        print(
            f"[run_notebooks] generating station plots (scenario={args.station_plots_scenario}) ...",
            flush=True,
        )
        cmd = [
            "python",
            "make_station_quantile_inflation_plots.py",
            "--scenario",
            str(args.station_plots_scenario),
        ]
        if args.station_plots_limit is not None:
            cmd += ["--limit", str(int(args.station_plots_limit))]
        result = subprocess.run(
            cmd,
            cwd=str(cwd),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        if result.returncode != 0:
            raise RuntimeError(
                "Station plot generation failed\n"
                + result.stdout
                + "\n"
                + result.stderr
            )
        print(result.stdout.rstrip(), flush=True)

    print("[run_notebooks] done", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
