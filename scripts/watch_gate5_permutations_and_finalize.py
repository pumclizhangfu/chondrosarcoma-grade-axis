#!/usr/bin/env python3
"""Wait for the active Gate 5 permutation run, then finalize only if all 200 passed."""

from __future__ import annotations

import argparse
import datetime as dt
import os
import subprocess
import time
from pathlib import Path


def alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def log(handle, message: str) -> None:
    stamp = dt.datetime.now().astimezone().isoformat(timespec="seconds")
    line = f"[{stamp}] {message}"
    print(line, flush=True)
    handle.write(line + "\n")
    handle.flush()


def run_logged(handle, command: list[str], cwd: Path) -> None:
    log(handle, "RUN " + " ".join(command))
    completed = subprocess.run(command, cwd=cwd, text=True, capture_output=True, check=False)
    if completed.stdout:
        handle.write(completed.stdout)
    if completed.stderr:
        handle.write(completed.stderr)
    handle.flush()
    if completed.returncode:
        raise RuntimeError(f"Command failed with exit code {completed.returncode}: {' '.join(command)}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pid", type=int, required=True)
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--results-name", default="gate5_permutations")
    parser.add_argument("--poll-seconds", type=int, default=60)
    args = parser.parse_args()

    root = args.project_root.resolve()
    results = root / "results" / args.results_name
    checkpoints = results / "checkpoints"
    log_path = results / "gate5_permutation_postprocess_watcher.log"
    status_path = results / "gate5_permutation_postprocess_status.txt"
    with log_path.open("a", encoding="utf-8") as handle:
        log(handle, f"Watching PID {args.pid}; finalization requires exactly 200 COMPLETE.json markers")
        while alive(args.pid):
            count = sum(1 for _ in checkpoints.glob("P*/COMPLETE.json"))
            log(handle, f"Main process alive; complete permutations={count}/200")
            time.sleep(max(10, args.poll_seconds))

        count = sum(1 for _ in checkpoints.glob("P*/COMPLETE.json"))
        log(handle, f"Main process exited; complete permutations={count}/200")
        if count != 200:
            status_path.write_text(f"INCOMPLETE\t{count}/200\n", encoding="utf-8")
            log(handle, "INCOMPLETE: no retry and no finalization were attempted")
            raise SystemExit(2)

        # A resume-only pass loads the 200 markers and guarantees aggregate tables/figure exist.
        run_logged(
            handle,
            [
                str(root / "scripts" / "run_gate5_label_permutations.sh"),
                "--results-name",
                args.results_name,
                "--workers",
                "1",
                "--resume",
            ],
            root,
        )
        run_logged(
            handle,
            [
                str(root / ".venv-gate2" / "bin" / "python"),
                str(root / "scripts" / "gate5_finalize_permutation_audit.py"),
                "--project-root",
                str(root),
                "--results-name",
                args.results_name,
            ],
            root,
        )
        run_logged(
            handle,
            [str(root / ".venv-gate2" / "bin" / "python"), str(root / "scripts" / "gate5_refresh_output_manifest.py")],
            root,
        )
        status_path.write_text("COMPLETE\t200/200\n", encoding="utf-8")
        log(handle, "COMPLETE: aggregate, integrity audit, G5_F08, report, and manifest finalized")


if __name__ == "__main__":
    main()
