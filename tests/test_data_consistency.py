"""Every precomputed score equals 100 · Σ weight·axis, as the page's breakdown assumes."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from cancer_tool.scoring import DEFAULT_WEIGHTS

DATA = Path(__file__).resolve().parent.parent / "data"
GENE_FILES = sorted(p for p in DATA.glob("*.json") if p.name != "index.json")
AXES = ("recurrence", "pathogenicity", "druggability")


@pytest.mark.parametrize("path", GENE_FILES, ids=lambda p: p.stem)
def test_scores_match_weighted_sum(path):
    data = json.loads(path.read_text())
    weights = data["provenance"]["weights"]
    assert set(weights) == set(AXES)
    assert abs(sum(weights.values()) - 1.0) < 1e-6
    for row in data["priority"]:
        recomputed = 100 * sum(weights[k] * row[k] for k in AXES)
        # Rows store the score rounded to 0.1 and each axis to 0.001.
        assert abs(recomputed - row["score"]) <= 0.15, (path.stem, row["residue"])


@pytest.mark.parametrize("path", GENE_FILES, ids=lambda p: p.stem)
def test_weights_match_scoring_module(path):
    weights = json.loads(path.read_text())["provenance"]["weights"]
    for k in AXES:
        assert weights[k] == pytest.approx(DEFAULT_WEIGHTS[k], abs=1e-4)


def test_data_files_present():
    assert len(GENE_FILES) >= 8
