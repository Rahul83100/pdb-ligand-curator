"""Tests for the quality scoring logic."""
import pytest

from src.scoring import (
    compute_quality_score,
    score_ccd_validation,
    score_completeness,
    score_ligand_confidence,
    score_recency,
    score_resolution,
)


class TestResolutionScoring:
    """Test resolution component scoring."""

    def test_best_resolution_gets_max_score(self):
        assert score_resolution(1.0) == 40.0

    def test_worst_resolution_gets_zero(self):
        assert score_resolution(2.5) == 0.0

    def test_none_resolution_gets_zero(self):
        assert score_resolution(None) == 0.0

    def test_mid_resolution_gets_proportional_score(self):
        # 1.75 Å is exactly halfway between 1.0 and 2.5
        score = score_resolution(1.75)
        assert 19.0 <= score <= 21.0  # ~20 points

    def test_better_resolution_higher_score(self):
        assert score_resolution(1.2) > score_resolution(2.0)

    def test_very_good_resolution_gets_full_score(self):
        """Better than 1.0 Å still gets max."""
        assert score_resolution(0.8) == 40.0


class TestCompletenessScoring:
    def test_full_metadata_gets_max(self):
        assert score_completeness("") == 20.0

    def test_one_missing_field(self):
        assert score_completeness("organism") == 15.0

    def test_all_fields_missing(self):
        assert score_completeness("resolution|organism|deposition_date|release_date") == 0.0


class TestLigandConfidenceScoring:
    def test_no_flags_full_score(self):
        assert score_ligand_confidence(False, False) == 20.0

    def test_high_bfactor_deducts(self):
        assert score_ligand_confidence(True, False) == 10.0

    def test_both_flags_zero(self):
        assert score_ligand_confidence(True, True) == 0.0


class TestCCDValidation:
    def test_valid_full_score(self):
        assert score_ccd_validation(True) == 10.0

    def test_invalid_zero(self):
        assert score_ccd_validation(False) == 0.0


class TestRecencyScoring:
    def test_newest_gets_max(self):
        score = score_recency(
            "2023-12-01", ("2021-01-01", "2023-12-01")
        )
        assert score == 10.0

    def test_oldest_gets_zero(self):
        score = score_recency(
            "2021-01-01", ("2021-01-01", "2023-12-01")
        )
        assert score == 0.0

    def test_none_date_gets_midpoint(self):
        score = score_recency(None, ("2021-01-01", "2023-12-01"))
        assert score == 5.0


class TestCompositeScore:
    def test_perfect_structure_near_100(self, good_structure):
        good_structure["missing_fields"] = ""
        score = compute_quality_score(
            good_structure,
            date_range=("2021-01-01", "2024-01-01"),
        )
        # 1.8 Å resolution → ~18.7 pts, full completeness, no flags, validated, recent
        assert score > 50.0

    def test_flagged_structure_lower_score(self, flagged_structure):
        flagged_structure["missing_fields"] = ""
        score = compute_quality_score(
            flagged_structure,
            date_range=("2021-01-01", "2024-01-01"),
        )
        # Has both B-factor and occupancy flags, not CCD validated
        assert score < 50.0

    def test_score_in_valid_range(self, good_structure):
        good_structure["missing_fields"] = ""
        score = compute_quality_score(good_structure)
        assert 0.0 <= score <= 100.0
