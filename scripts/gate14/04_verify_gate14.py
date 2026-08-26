#!/usr/bin/env python3
"""Independent release checks for Gate 14 frozen MR/coloc outputs."""

from __future__ import annotations

import csv
import hashlib
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "results/gate14"
FIGURE = ROOT / "figures/gate14"
CONFIG = ROOT / "config"
SCRIPT = ROOT / "scripts/gate14"


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bh_adjust(values: list[float]) -> list[float]:
    n = len(values)
    order = sorted(range(n), key=values.__getitem__)
    adjusted = [math.nan] * n
    running = 1.0
    for rank_index in range(n - 1, -1, -1):
        original_index = order[rank_index]
        rank = rank_index + 1
        running = min(running, values[original_index] * n / rank)
        adjusted[original_index] = min(1.0, running)
    return adjusted


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


checks: list[dict[str, str]] = []


def check(check_id: str, description: str, condition: bool, observed: str) -> None:
    checks.append(
        {
            "check_id": check_id,
            "status": "PASS" if condition else "FAIL",
            "description": description,
            "observed": observed,
        }
    )


def main() -> None:
    exposure = rows(CONFIG / "gate14_exposure_gene_lock.tsv")
    instruments = rows(RESULT / "gate14_sentinel_instruments.tsv")
    wald = rows(RESULT / "gate14_wald_screen.tsv")
    counts = rows(RESULT / "gate14_finngen_region_counts.tsv")
    coloc = rows(RESULT / "gate14_coloc_summary.tsv")
    figure_status = rows(RESULT / "gate14_figure_status.tsv")

    evaluable = [r for r in instruments if r["instrument_status"] == "EVALUABLE"]
    unavailable = [r for r in instruments if r["instrument_status"] == "NO_VALID_INSTRUMENT"]
    check("V01", "Frozen exposure universe contains 27 unique genes",
          len(exposure) == 27 and len({r["gene_symbol"] for r in exposure}) == 27,
          f"rows={len(exposure)}; unique={len({r['gene_symbol'] for r in exposure})}")
    check("V02", "Instrument screen is exhaustive over frozen universe",
          len(instruments) == 27 and len(evaluable) == 13 and len(unavailable) == 14,
          f"total={len(instruments)}; evaluable={len(evaluable)}; unavailable={len(unavailable)}")
    check("V03", "Every retained sentinel satisfies frozen strength filters",
          all(float(r["p_exposure"]) < 5e-8 and float(r["F_stat"]) >= 10
              and int(r["N_exposure"]) >= 10000 for r in evaluable),
          "P<5e-8; F>=10; N>=10000 for all 13")

    raw_p = [float(r["p_wald"]) for r in wald]
    stored_bh = [float(r["BH_27_evaluable"]) for r in wald]
    recalculated_bh = bh_adjust(raw_p)
    max_bh_delta = max(abs(a - b) for a, b in zip(stored_bh, recalculated_bh))
    nominal = sorted(r["gene_symbol"] for r in wald if float(r["p_wald"]) < 0.05)
    fdr = sorted(r["gene_symbol"] for r in wald if float(r["BH_27_evaluable"]) < 0.05)
    check("V04", "Wald screen has one row per evaluable gene",
          len(wald) == 13 and {r["gene_symbol"] for r in wald} ==
          {r["gene_symbol"] for r in evaluable}, f"rows={len(wald)}")
    check("V05", "BH values independently reproduce",
          max_bh_delta < 1e-12, f"max_absolute_delta={max_bh_delta:.3g}")
    check("V06", "Only PLK1 and FLT1 are nominal; no FDR signal",
          nominal == ["FLT1", "PLK1"] and not fdr,
          f"nominal={','.join(nominal)}; FDR={','.join(fdr) or 'none'}")

    check("V07", "FinnGen outcome windows cover all evaluable genes",
          len(counts) == 13 and all(int(r["n_untruncated_finngen_variants"]) > 0 for r in counts),
          f"windows={len(counts)}; range={min(int(r['n_untruncated_finngen_variants']) for r in counts)}-"
          f"{max(int(r['n_untruncated_finngen_variants']) for r in counts)}")

    evaluated_coloc = [r for r in coloc if r["coloc_status"] in {"COLOC_PASS", "COLOC_FAIL"}]
    unevaluated_coloc = [r for r in coloc if r["coloc_status"].startswith("NOT_EVALUABLE")]
    coloc_passes = [r for r in coloc if r["coloc_status"] == "COLOC_PASS"]
    check("V08", "Coloc matrix has all 13x2 frozen gene-tissue pairs",
          len(coloc) == 26, f"pairs={len(coloc)}")
    check("V09", "Every evaluated coloc pair meets the >=100-overlap rule",
          len(evaluated_coloc) == 20 and all(int(r["n_overlap"]) >= 100 for r in evaluated_coloc),
          f"evaluated={len(evaluated_coloc)}; unevaluated={len(unevaluated_coloc)}")

    posterior_deviation = max(
        abs(sum(float(r[f"PP.H{i}"]) for i in range(5)) - 1.0)
        for r in evaluated_coloc
    )
    max_pph4 = max(float(r["PP.H4"]) for r in evaluated_coloc)
    max_ratio = max(float(r["H4_over_H3_H4"]) for r in evaluated_coloc)
    check("V10", "Coloc posterior probabilities sum to one",
          posterior_deviation < 1e-10,
          f"max_absolute_sum_deviation={posterior_deviation:.3g}")
    check("V11", "No pair passes both frozen coloc thresholds",
          not coloc_passes and max_pph4 < 0.70 and max_ratio < 0.80,
          f"passes={len(coloc_passes)}; max_PP.H4={max_pph4:.6f}; max_ratio={max_ratio:.6f}")
    check("V12", "No gene qualifies for causal upgrade",
          not fdr and all(r["causal_upgrade_coloc_pass"] == "FALSE" for r in coloc),
          "Wald_FDR=0; coloc_pass=0")

    status_map = {r["figure_id"]: r for r in figure_status}
    panel_pngs = sorted((FIGURE / "G14_F05_panels").glob("*.png"))
    required_figures = [
        FIGURE / "G14_F01_MR_forest.pdf",
        FIGURE / "G14_F01_MR_forest.png",
        FIGURE / "G14_F05_coloc_regional_scatter.pdf",
    ]
    check("V13", "Required published-prototype figures exist and are nonempty",
          all(p.exists() and p.stat().st_size > 1000 for p in required_figures)
          and len(panel_pngs) == 20,
          f"master_files={sum(p.exists() for p in required_figures)}/3; regional_pngs={len(panel_pngs)}")
    check("V14", "Invalid single-SNP sensitivity figures were not generated",
          all(status_map[f"G14_F0{i}"]["status"] == "NOT_GENERATED_BY_CONTRACT"
              for i in (2, 3, 4))
          and not any(FIGURE.glob("G14_F0[234]*")),
          "G14_F02/F03/F04 absent and contract-flagged")

    checklist_path = RESULT / "gate14_verification_checklist.tsv"
    with checklist_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["check_id", "status", "description", "observed"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(checks)

    release_files = [
        CONFIG / "gate14_asset_eligibility_lock.tsv",
        CONFIG / "gate14_exposure_gene_lock.tsv",
        CONFIG / "gate14_mr_analysis_lock.tsv",
        CONFIG / "gate14_figure_contract.tsv",
        CONFIG / "gate14_published_palette.tsv",
        SCRIPT / "00_map_gate14_genes.R",
        SCRIPT / "01_extract_gate14_instruments.py",
        SCRIPT / "02_extract_gate14_outcome_regions.py",
        SCRIPT / "03_run_gate14_coloc_and_figures.R",
        SCRIPT / "04_verify_gate14.py",
        RESULT / "gate14_frozen_gene_annotation.tsv",
        RESULT / "gate14_instrument_availability.tsv",
        RESULT / "gate14_sentinel_instruments.tsv",
        RESULT / "gate14_wald_screen.tsv",
        RESULT / "gate14_finngen_region_counts.tsv",
        RESULT / "gate14_coloc_summary.tsv",
        RESULT / "gate14_coloc_harmonized_regions.tsv.gz",
        RESULT / "gate14_figure_status.tsv",
        checklist_path,
        ROOT / "reports/29_gate14_mr_coloc_results.md",
        *required_figures,
        *panel_pngs,
    ]
    manifest_path = RESULT / "gate14_release_manifest.tsv"
    with manifest_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["relative_path", "bytes", "sha256"])
        for path in release_files:
            writer.writerow([path.relative_to(ROOT), path.stat().st_size, sha256(path)])

    failed = [r for r in checks if r["status"] != "PASS"]
    print(f"Gate 14 verification: {len(checks) - len(failed)}/{len(checks)} PASS")
    for row in checks:
        print(f"{row['check_id']}\t{row['status']}\t{row['observed']}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
