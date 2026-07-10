"""Quality scoring for curated PDB structures.

Each accepted structure receives a composite quality score (0-100) based on
five components. The scoring logic is designed to be transparent and auditable.

Scoring Components
------------------
1. Resolution (40 pts): Linear scale from 1.0 Å (max) to 2.5 Å (zero).
   Rationale: Resolution is the single best predictor of atomic coordinate
   accuracy, which directly impacts MD simulation reliability.

2. Metadata Completeness (20 pts): Full metadata → 20 pts.
   Each missing required field deducts 5 pts.
   Rationale: Complete records are more useful for downstream analysis.

3. Ligand Confidence (20 pts): No B-factor/occupancy flags → 20 pts.
   Each flag (high B-factor, low occupancy) deducts 10 pts.
   Rationale: Ligand B-factor and occupancy reflect how well the ligand
   is resolved in the electron density — low confidence means the ligand
   pose may be unreliable for MD starting coordinates.

4. CCD Validation (10 pts): All ligands validated → 10 pts.
   Any unvalidated ligand → 0 pts.
   Rationale: If a ligand ID doesn't appear in the CCD, its identity
   may be incorrect, which would invalidate any simulation.

5. Recency (10 pts): Linear scale from oldest to newest structure in the set.
   Rationale: Newer structures benefit from improved data collection and
   refinement methods.

See METHODOLOGY.md for the full plain-English explanation.
"""
import logging
from typing import Any, Dict, List, Optional

from src.config import (
    DEFAULT_SCORING_WEIGHTS,
    RESOLUTION_CUTOFF,
    ScoringWeights,
)

logger = logging.getLogger("pdb_curator.scoring")

StructureRecord = Dict[str, Any]


def score_resolution(
    resolution: Optional[float],
    max_weight: float = DEFAULT_SCORING_WEIGHTS.resolution,
    best_resolution: float = 1.0,
    worst_resolution: float = RESOLUTION_CUTOFF,
) -> float:
    """Score resolution on a linear scale.

    1.0 Å → full points, 2.5 Å → 0 points.
    """
    if resolution is None:
        return 0.0
    if resolution <= best_resolution:
        return max_weight
    if resolution >= worst_resolution:
        return 0.0
    # Linear interpolation
    fraction = (worst_resolution - resolution) / (worst_resolution - best_resolution)
    return round(fraction * max_weight, 2)


def score_completeness(
    missing_fields: str,
    max_weight: float = DEFAULT_SCORING_WEIGHTS.completeness,
    penalty_per_field: float = 5.0,
) -> float:
    """Score metadata completeness.

    Full metadata → max points. Each missing field deducts penalty.
    """
    if not missing_fields:
        return max_weight
    count = len(missing_fields.split("|"))
    score = max(0.0, max_weight - count * penalty_per_field)
    return round(score, 2)


def score_ligand_confidence(
    has_high_bfactor: bool,
    has_low_occupancy: bool,
    max_weight: float = DEFAULT_SCORING_WEIGHTS.ligand_confidence,
    penalty_per_flag: float = 10.0,
) -> float:
    """Score ligand confidence based on B-factor and occupancy flags."""
    penalties = sum([
        penalty_per_flag if has_high_bfactor else 0.0,
        penalty_per_flag if has_low_occupancy else 0.0,
    ])
    return round(max(0.0, max_weight - penalties), 2)


def score_ccd_validation(
    ligand_validated: bool,
    max_weight: float = DEFAULT_SCORING_WEIGHTS.ccd_validation,
) -> float:
    """Score CCD validation: all valid → full points, any invalid → 0."""
    return max_weight if ligand_validated else 0.0


def score_recency(
    release_date: Optional[str],
    date_range: Optional[tuple] = None,
    max_weight: float = DEFAULT_SCORING_WEIGHTS.recency,
) -> float:
    """Score recency on a linear scale within the dataset's date range.

    Args:
        release_date: ISO date string for this structure.
        date_range: (oldest_date_str, newest_date_str) from the dataset.
        max_weight: Maximum points for recency.
    """
    if release_date is None or date_range is None:
        return max_weight / 2  # Default to midpoint if unknown

    try:
        from datetime import datetime
        # Handle both full ISO and date-only formats
        def parse_date(d: str) -> datetime:
            for fmt in ("%Y-%m-%dT%H:%M:%S.%f%z", "%Y-%m-%dT%H:%M:%S%z", "%Y-%m-%d"):
                try:
                    return datetime.strptime(d, fmt)
                except ValueError:
                    continue
            # Fallback: take first 10 chars as date
            return datetime.strptime(d[:10], "%Y-%m-%d")

        current = parse_date(release_date)
        oldest = parse_date(date_range[0])
        newest = parse_date(date_range[1])

        if newest == oldest:
            return max_weight

        # Make all naive for comparison
        current = current.replace(tzinfo=None)
        oldest = oldest.replace(tzinfo=None)
        newest = newest.replace(tzinfo=None)

        fraction = (current - oldest).total_seconds() / (newest - oldest).total_seconds()
        fraction = max(0.0, min(1.0, fraction))
        return round(fraction * max_weight, 2)
    except Exception:
        return max_weight / 2


def compute_quality_score(
    record: StructureRecord,
    date_range: Optional[tuple] = None,
    weights: ScoringWeights = DEFAULT_SCORING_WEIGHTS,
) -> float:
    """Compute the composite quality score for a single structure.

    Args:
        record: Curated structure record.
        date_range: (oldest_date, newest_date) for recency scaling.
        weights: Scoring weight configuration.

    Returns:
        Quality score in [0, 100].
    """
    res = score_resolution(record.get("resolution"), weights.resolution)
    comp = score_completeness(record.get("missing_fields", ""), weights.completeness)
    lig = score_ligand_confidence(
        record.get("has_high_bfactor_ligand", False),
        record.get("has_low_occupancy_ligand", False),
        weights.ligand_confidence,
    )
    ccd = score_ccd_validation(
        record.get("ligand_validated", True), weights.ccd_validation
    )
    rec = score_recency(
        record.get("release_date"), date_range, weights.recency
    )

    total = round(res + comp + lig + ccd + rec, 2)
    return min(100.0, max(0.0, total))


def score_all(
    records: List[StructureRecord],
    weights: ScoringWeights = DEFAULT_SCORING_WEIGHTS,
) -> List[StructureRecord]:
    """Compute quality scores for all accepted records.

    Also determines the date range from the dataset for recency scoring.

    Args:
        records: List of accepted structure records.
        weights: Scoring weight configuration.

    Returns:
        Records with 'quality_score' field populated.
    """
    # Determine date range for recency scoring
    dates = [
        r["release_date"]
        for r in records
        if r.get("release_date") is not None
    ]
    date_range = (min(dates), max(dates)) if dates else None

    for record in records:
        record["quality_score"] = compute_quality_score(
            record, date_range=date_range, weights=weights
        )

    logger.info(
        f"Scoring complete for {len(records)} records. "
        f"Mean score: {sum(r['quality_score'] for r in records) / max(len(records), 1):.1f}"
    )
    return records
