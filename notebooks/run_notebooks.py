"""Execute revision notebooks in fresh kernels using this Python executable."""

import argparse
import asyncio
from pathlib import Path
import sys

import nbformat
from nbclient import NotebookClient


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=["reproduction", "benchmarks", "all"])
    parser.add_argument("files", nargs="*", help="Notebook filenames relative to notebooks/")
    args = parser.parse_args()
    if args.only and args.files:
        parser.error("Choose a preset or explicit files")
    if sys.platform == "win32":
        asyncio.set_event_loop_policy(asyncio.WindowsSelectorEventLoopPolicy())
    here = Path(__file__).resolve().parent
    targets = {
        "reproduction": "06_reproduce_model_results.ipynb",
    }
    mode = args.only or "all"
    if not args.files and mode in ("benchmarks", "all"):
        from revision.summary import archived

        archived()
    filenames = args.files or [v for k, v in targets.items() if mode in ("all", k)]
    for filename in filenames:
        path = (here / filename).resolve()
        if path.parent != here or path.suffix != ".ipynb" or not path.is_file():
            parser.error(f"Unknown notebook: {filename}")
        nb = nbformat.read(path, as_version=4)
        for index, cell in enumerate(nb.cells):
            if cell.cell_type == "code":
                compile(cell.source, f"{filename}:cell_{index}", "exec")
                cell.outputs, cell.execution_count = [], None
        print(f"Executing {filename} with Python {sys.version.split()[0]}", flush=True)

        def report_cell(cell, cell_index, **kwargs):
            if cell.cell_type == "code":
                print(f"  Starting code cell {cell_index}", flush=True)

        client = NotebookClient(
            nb, timeout=36000, kernel_name="python3", allow_errors=False, on_cell_start=report_cell
        )
        # Use the invoking environment without changing the user's kernelspecs.
        client.km = client.create_kernel_manager()
        client.km.kernel_spec.argv = [
            sys.executable,
            "-m",
            "ipykernel_launcher",
            "-f",
            "{connection_file}",
        ]
        client.execute(cwd=str(here.parent))
        nbformat.validate(nb)
        errors = [
            out
            for cell in nb.cells
            if cell.cell_type == "code"
            for out in cell.outputs
            if out.output_type == "error"
        ]
        if errors:
            raise RuntimeError(f"Execution errors in {filename}")
        nbformat.write(nb, path)
        print(f"Completed {filename}: no error outputs", flush=True)


if __name__ == "__main__":
    main()
