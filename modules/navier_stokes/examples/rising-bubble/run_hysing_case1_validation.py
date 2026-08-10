#!/usr/bin/env python3

"""Run the uniform-grid Hysing test-case-1 refinement sequence."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path


def parse_args() -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    module_dir = script_dir.parent.parent
    parser = argparse.ArgumentParser()
    parser.add_argument("--app", type=Path, default=module_dir / "navier_stokes-opt")
    parser.add_argument("--input", type=Path, default=script_dir / "hysing_level_set_case1.i")
    parser.add_argument("--output-dir", type=Path, default=script_dir / "validation-output")
    parser.add_argument("--resolutions", type=int, nargs="+", default=[40, 80, 160])
    parser.add_argument("--end-time", type=float, default=3.0)
    parser.add_argument("--amr-levels", type=int, default=0)
    parser.add_argument("--mpi-ranks", type=int, default=1)
    parser.add_argument("--exodus", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    manifest = []

    for nx in args.resolutions:
        ny = 2 * nx
        finest_nx = nx * 2**args.amr_levels
        dt = 1.0 / (16.0 * finest_nx)
        label = f"case1_nx{nx}_amr{args.amr_levels}"
        output_base = args.output_dir / label
        application_command = [
            str(args.app.resolve()),
            "-i",
            str(args.input.resolve()),
            f"Nx={nx}",
            f"Ny={ny}",
            f"dt={dt:.17g}",
            f"end_time={args.end_time:.17g}",
            f"amr_levels={args.amr_levels}",
            f"Adaptivity/cycles_per_step={1 if args.amr_levels else 0}",
            f"Outputs/exodus={'true' if args.exodus else 'false'}",
            f"Outputs/file_base={output_base}",
        ]
        if args.mpi_ranks > 1:
            mpiexec = shutil.which("mpiexec")
            if not mpiexec:
                raise FileNotFoundError("mpiexec is not available in PATH")
            application_command.append("Mesh/parallel_type=distributed")
            command = [mpiexec, "-n", str(args.mpi_ranks), *application_command]
        else:
            command = application_command
        manifest.append(
            {
                "label": label,
                "nx": nx,
                "ny": ny,
                "finest_h": 1.0 / finest_nx,
                "dt": dt,
                "end_time": args.end_time,
                "amr_levels": args.amr_levels,
                "mpi_ranks": args.mpi_ranks,
                "command": command,
            }
        )
        with (args.output_dir / "manifest.json").open("w", encoding="utf-8") as stream:
            json.dump(manifest, stream, indent=2)
            stream.write("\n")
        print(" ".join(command), flush=True)
        if not args.dry_run:
            with (args.output_dir / f"{label}.log").open("w", encoding="utf-8") as log:
                subprocess.run(
                    command,
                    cwd=args.output_dir,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                )


if __name__ == "__main__":
    main()
