#!/usr/bin/env python3
"""Create and verify the final model only after all Gate 5 sensitivity work passes."""

from __future__ import annotations

import datetime as dt
import subprocess
import time
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
LOG = RESULTS / "gate5_final_model_freeze" / "gate5_final_freeze_scheduler.log"
STATUS = RESULTS / "gate5_final_model_freeze" / "gate5_final_freeze_scheduler_status.txt"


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
    LOG.parent.mkdir(parents=True, exist_ok=True)
    sensitivity_status = RESULTS / "gate5_sensitivity" / "gate5_sensitivity_scheduler_status.txt"
    with LOG.open("a", encoding="utf-8") as handle:
        log(handle, "Waiting for NY006 and center sensitivity completion")
        while True:
            if sensitivity_status.is_file():
                observed = sensitivity_status.read_text().strip()
                log(handle, f"Sensitivity status: {observed}")
                if observed == "COMPLETE\tNY006_100/100\tCENTER_4/4":
                    break
                STATUS.write_text(f"BLOCKED_BY_SENSITIVITY\t{observed}\n")
                raise SystemExit(2)
            log(handle, "Sensitivity status not yet available")
            time.sleep(60)
        try:
            launcher = str(ROOT / "scripts" / "run_gate5_freeze_final_pca_model.sh")
            run(handle, [launcher, "--output-name", "gate5_final_model_freeze", "--status-label", "FROZEN_READY_FOR_EXTERNAL_OPEN_AWAITING_EXPLICIT_AUTHORIZATION"])
            run(handle, [launcher, "--output-name", "gate5_final_model_freeze_replay", "--status-label", "FORMAL_REPRODUCIBILITY_REPLAY"])
            run(
                handle,
                [
                    str(ROOT / ".venv-gate2" / "bin" / "python"),
                    str(ROOT / "scripts" / "gate5_verify_final_model_freeze.py"),
                    "--reference", str(RESULTS / "gate5_final_model_freeze"),
                    "--replay", str(RESULTS / "gate5_final_model_freeze_replay"),
                    "--output", str(RESULTS / "gate5_final_model_freeze" / "gate5_final_model_reproducibility_audit.tsv"),
                ],
            )
            run(handle, [str(ROOT / ".venv-gate2" / "bin" / "python"), str(ROOT / "scripts" / "gate5_finalize_external_open_gate.py")])
            run(handle, [str(ROOT / ".venv-gate2" / "bin" / "python"), str(ROOT / "scripts" / "gate5_refresh_output_manifest.py")])
        except Exception as exc:
            STATUS.write_text(f"FAILED\t{type(exc).__name__}\t{exc}\n")
            log(handle, f"FAILED without retry: {type(exc).__name__}: {exc}")
            raise
        STATUS.write_text("COMPLETE\tREADY_FOR_EXPLICIT_EXTERNAL_OPEN_AUTHORIZATION\n")
        log(handle, "COMPLETE: final model verified; external data remain sealed")


if __name__ == "__main__":
    main()
