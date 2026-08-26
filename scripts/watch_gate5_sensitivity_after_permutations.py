#!/usr/bin/env python3
"""Run Gate 5 sensitivity benchmarks only after the permutation gate is complete."""

from __future__ import annotations

import datetime as dt
import subprocess
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
LOG_PATH = RESULTS / "gate5_sensitivity" / "gate5_sensitivity_scheduler.log"
STATUS_PATH = RESULTS / "gate5_sensitivity" / "gate5_sensitivity_scheduler_status.txt"


def log(handle, message: str) -> None:
    line = f"[{dt.datetime.now().astimezone().isoformat(timespec='seconds')}] {message}"
    print(line, flush=True)
    handle.write(line + "\n")
    handle.flush()


def run(handle, command: list[str]) -> None:
    log(handle, "RUN " + " ".join(command))
    completed = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, check=False)
    handle.write(completed.stdout or "")
    handle.write(completed.stderr or "")
    handle.flush()
    if completed.returncode:
        raise RuntimeError(f"Exit {completed.returncode}: {' '.join(command)}")


def main() -> None:
    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    permutation_status = RESULTS / "gate5_permutations" / "gate5_permutation_postprocess_status.txt"
    launcher = str(ROOT / "scripts" / "run_gate5_full_benchmark.sh")
    freeze = RESULTS / "gate5_sensitivity_freeze"
    with LOG_PATH.open("a", encoding="utf-8") as handle:
        log(handle, "Waiting for the locked 200-permutation postprocess gate")
        while True:
            if permutation_status.is_file():
                status = permutation_status.read_text(encoding="utf-8").strip()
                log(handle, f"Permutation postprocess status: {status}")
                if status == "COMPLETE\t200/200":
                    break
                STATUS_PATH.write_text(f"BLOCKED_BY_PERMUTATION\t{status}\n", encoding="utf-8")
                raise SystemExit(2)
            log(handle, "Permutation postprocess status not yet available")
            time.sleep(60)

        try:
            run(
                handle,
                [
                    launcher,
                    "--results-name", "gate5_sensitivity_ny006",
                    "--matrix-path", str(freeze / "ny006_excluded_matrix.tsv.gz"),
                    "--metadata-path", str(freeze / "ny006_excluded_metadata.tsv"),
                    "--outer-path", str(freeze / "ny006_excluded_outer_splits.tsv.gz"),
                    "--inner-path", str(freeze / "ny006_excluded_inner_splits.tsv.gz"),
                    "--expected-samples", "55",
                    "--expected-outers", "100",
                    "--workers", "6",
                    "--resume",
                ],
            )
            log(handle, "NY006-excluded 100-fold benchmark completed")
            run(
                handle,
                [
                    launcher,
                    "--results-name", "gate5_sensitivity_center",
                    "--matrix-path", str(RESULTS / "gate4" / "emtab7264_rma_unambiguous_gene_matrix_G2_G3_development.tsv.gz"),
                    "--metadata-path", str(RESULTS / "gate4" / "emtab7264_G2_G3_development_sample_map.tsv"),
                    "--outer-path", str(freeze / "center_outer_splits.tsv.gz"),
                    "--inner-path", str(freeze / "center_inner_splits.tsv.gz"),
                    "--expected-samples", "56",
                    "--expected-outers", "4",
                    "--workers", "4",
                    "--resume",
                ],
            )
            log(handle, "Four eligible leave-center-out benchmarks completed")
            run(handle, [str(ROOT / ".venv-gate2" / "bin" / "python"), str(ROOT / "scripts" / "gate5_finalize_sensitivity.py")])
            run(handle, [str(ROOT / ".venv-gate2" / "bin" / "python"), str(ROOT / "scripts" / "gate5_refresh_output_manifest.py")])
        except Exception as exc:
            STATUS_PATH.write_text(f"FAILED\t{type(exc).__name__}\t{exc}\n", encoding="utf-8")
            log(handle, f"FAILED without retry: {type(exc).__name__}: {exc}")
            raise
        STATUS_PATH.write_text("COMPLETE\tNY006_100/100\tCENTER_4/4\n", encoding="utf-8")
        log(handle, "COMPLETE: G5_F09, sensitivity audit, and report finalized")


if __name__ == "__main__":
    main()
