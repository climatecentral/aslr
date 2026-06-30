#!/usr/bin/env python3
"""
Minimal notebook executor (no nbconvert/nbclient dependency).

Executes a notebook via a real IPython kernel using jupyter_client and writes an
executed copy. Designed for batch runs in environments where nbconvert is not
installed.
"""

from __future__ import annotations

import argparse
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, Iterable, Optional

import nbformat
from jupyter_client import KernelManager
from nbformat import NotebookNode


def _kernel_cmd() -> list[str]:
    return [sys.executable, "-m", "ipykernel_launcher", "-f", "{connection_file}"]


def _iter_code_cells(nb: NotebookNode) -> Iterable[tuple[int, NotebookNode]]:
    for idx, cell in enumerate(nb.cells):
        if cell.get("cell_type") == "code":
            yield idx, cell


def _mk_output_stream(name: str, text: str) -> NotebookNode:
    return nbformat.v4.new_output("stream", name=name, text=text)


def _mk_output_error(
    ename: str, evalue: str, traceback: list[str]
) -> NotebookNode:
    return nbformat.v4.new_output(
        "error", ename=ename, evalue=evalue, traceback=traceback
    )


def _mk_output_data(
    output_type: str, data: Dict[str, Any], metadata: Optional[Dict[str, Any]] = None
) -> NotebookNode:
    return nbformat.v4.new_output(
        output_type, data=data, metadata=metadata or {}
    )


def execute_notebook(
    input_path: Path,
    output_path: Path,
    *,
    cwd: Path,
    env_overrides: Optional[Dict[str, str]] = None,
    stop_on_error: bool = True,
    log_every_cell: bool = True,
) -> None:
    nb = nbformat.read(str(input_path), as_version=4)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    kernel_env = dict(os.environ)
    if env_overrides:
        kernel_env.update({k: str(v) for k, v in env_overrides.items()})

    km = KernelManager(kernel_cmd=_kernel_cmd())
    km.start_kernel(cwd=str(cwd), env=kernel_env)
    kc = km.client()
    kc.start_channels()

    try:
        kc.wait_for_ready(timeout=60)
    except Exception as exc:  # pragma: no cover
        kc.stop_channels()
        km.shutdown_kernel(now=True)
        raise RuntimeError(f"Kernel did not become ready: {exc}") from exc

    execution_count = 0
    started = time.time()

    try:
        for idx, cell in _iter_code_cells(nb):
            execution_count += 1
            cell.execution_count = execution_count
            cell.outputs = []

            if log_every_cell:
                preview = (cell.source or "").strip().splitlines()[:1]
                preview_text = preview[0][:120] if preview else ""
                print(f"[{execution_count}] cell {idx}: {preview_text}", flush=True)

            msg_id = kc.execute(cell.source)

            while True:
                msg = kc.get_iopub_msg(timeout=None)
                msg_type = msg["header"]["msg_type"]
                content = msg["content"]

                parent_id = msg.get("parent_header", {}).get("msg_id")
                if parent_id != msg_id:
                    continue

                if msg_type == "stream":
                    cell.outputs.append(
                        _mk_output_stream(content.get("name", "stdout"), content.get("text", ""))
                    )
                elif msg_type in ("display_data", "execute_result"):
                    cell.outputs.append(
                        _mk_output_data(
                            msg_type, content.get("data", {}), content.get("metadata", {})
                        )
                    )
                elif msg_type == "error":
                    cell.outputs.append(
                        _mk_output_error(
                            content.get("ename", ""),
                            content.get("evalue", ""),
                            content.get("traceback", []),
                        )
                    )
                    if stop_on_error:
                        raise RuntimeError(
                            f"Notebook execution failed in cell {idx}: "
                            f"{content.get('ename')}: {content.get('evalue')}"
                        )
                elif msg_type == "status" and content.get("execution_state") == "idle":
                    break

    finally:
        try:
            kc.stop_channels()
        finally:
            km.shutdown_kernel(now=True)

    nb.metadata.setdefault("execution", {})
    nb.metadata["execution"]["ended"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    nb.metadata["execution"]["elapsed_seconds"] = round(time.time() - started, 3)

    nbformat.write(nb, str(output_path))


def _parse_env_kv_pairs(pairs: list[str]) -> Dict[str, str]:
    env: Dict[str, str] = {}
    for item in pairs:
        if "=" not in item:
            raise ValueError(f"Invalid --env value (expected KEY=VALUE): {item}")
        key, value = item.split("=", 1)
        env[key] = value
    return env


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path, help="Input .ipynb path")
    parser.add_argument("output", type=Path, help="Output executed .ipynb path")
    parser.add_argument(
        "--cwd",
        type=Path,
        default=Path.cwd(),
        help="Working directory for notebook execution",
    )
    parser.add_argument(
        "--env",
        action="append",
        default=[],
        help="Environment override in KEY=VALUE form (repeatable)",
    )
    parser.add_argument(
        "--no-stop-on-error",
        action="store_true",
        help="Continue executing after errors",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Do not print per-cell progress",
    )
    args = parser.parse_args(argv)

    env_overrides = _parse_env_kv_pairs(args.env)
    execute_notebook(
        args.input,
        args.output,
        cwd=args.cwd,
        env_overrides=env_overrides,
        stop_on_error=not args.no_stop_on_error,
        log_every_cell=not args.quiet,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
