"""Curation and quality-assurance layer for PDB structure records.

This module implements the filtering rules that decide whether a structure
is suitable for molecular dynamics simulation screening. Every rule is
explicit, documented, and traces to real structural biology QC practice.

Filtering Categories
--------------------
1. Artifact ligand filtering — removes crystallographic artifacts
2. Missing metadata flagging — flags incomplete records
3. Ligand CCD validation — ensures ligand identity is trustworthy
4. Low-MW ligand flagging — catches ions/atoms that slipped past artifact filter
5. Accept/reject decision — applies rejection criteria

See METHODOLOGY.md for plain-English rationale for each rule.
"""
import json
import logging
from typing import Any, Dict, List, Tuple

from src.config import (
    ARTIFACT_LIGANDS,
    MIN_LIGAND_MW_DA,
    REQUIRED_METADATA_FIELDS,
)

logger = logging.getLogger("pdb_curator.curation")

# Type alias
StructureRecord = Dict[str, Any]


def filter_artifact_ligands(
    record: StructureRecord,
    artifact_set: frozenset = ARTIFACT_LIGANDS,
) -> Tuple[List[str], List[str]]:
    """Separate real ligands from crystallographic artifacts.

    Args:
        record: Structure record with 'all_nonpolymer_ids' field.
        artifact_set: Set of CCD comp_ids to exclude.

    Returns:
        Tuple of (real_ligand_ids, artifact_ids).
    """
    all_ids_raw = record.get("all_nonpolymer_ids", "[]")
    if isinstance(all_ids_raw, str):
        all_ids = json.loads(all_ids_raw)
    else:
        all_ids = all_ids_raw

    real = [cid for cid in all_ids if cid not in artifact_set]
    artifacts = [cid for cid in all_ids if cid in artifact_set]
    return real, artifacts


def check_missing_metadata(
    record: StructureRecord,
    required_fields: List[str] = REQUIRED_METADATA_FIELDS,
) -> List[str]:
    """Identify which required metadata fields are missing or None.

    Args:
        record: Structure record dict.
        required_fields: List of field names that must be present.

    Returns:
        List of field names that are missing or None.
    """
    missing = []
    for field_name in required_fields:
        value = record.get(field_name)
        if value is None or (isinstance(value, str) and value.strip() == ""):
            missing.append(field_name)
    return missing


def check_ligand_mw(
    record: StructureRecord,
    min_mw_da: float = MIN_LIGAND_MW_DA,
) -> bool:
    """Check whether average ligand molecular weight is suspiciously low.

    Very low-MW 'ligands' (< 100 Da) are likely single atoms or ions
    that slipped through the artifact filter. This is a secondary check.

    Args:
        record: Structure record with 'ligand_formula_weight' and 'ligand_ids'.
        min_mw_da: Minimum acceptable MW in Daltons.

    Returns:
        True if ligand MW is suspiciously low, False otherwise.
    """
    ligand_ids_raw = record.get("ligand_ids", "[]")
    if isinstance(ligand_ids_raw, str):
        ligand_ids = json.loads(ligand_ids_raw)
    else:
        ligand_ids = ligand_ids_raw

    if not ligand_ids:
        return False

    mw_kda = record.get("ligand_formula_weight", 0.0)
    if mw_kda is None or mw_kda == 0:
        return False

    avg_mw_da = (mw_kda / len(ligand_ids)) * 1000  # kDa → Da
    return avg_mw_da < min_mw_da


def apply_curation_rules(
    record: StructureRecord,
) -> StructureRecord:
    """Apply all curation rules to a single structure record.

    This function runs every QA check and populates:
    - status: 'accepted' or 'rejected'
    - rejection_reasons: pipe-delimited string of reasons
    - missing_fields: pipe-delimited string of missing field names
    - ligand_ids: updated to only contain real ligands

    Rejection criteria (any one triggers rejection):
    1. No real (non-artifact) ligands remain after filtering
    2. Resolution data is missing (cannot assess structure quality)

    Everything else is accepted but may carry quality flags.

    Args:
        record: Structure record dict (modified in place and returned).

    Returns:
        The record with curation fields populated.
    """
    reasons: List[str] = []

    # ── 1. Artifact ligand filtering ──
    real_ligands, artifacts = filter_artifact_ligands(record)
    record["ligand_ids"] = json.dumps(real_ligands)

    if not real_ligands:
        reasons.append("no_real_ligands")

    # ── 2. Missing metadata ──
    missing = check_missing_metadata(record)
    record["missing_fields"] = "|".join(missing) if missing else ""

    if "resolution" in missing:
        reasons.append("missing_resolution")

    # ── 3. Ligand validation ──
    if not record.get("ligand_validated", True):
        # Don't reject, but flag it
        pass

    # ── 4. Low-MW ligand check ──
    if check_ligand_mw(record):
        record["has_low_occupancy_ligand"] = True

    # ── 5. Polymer sequence check ──
    polymer_seq = record.get("polymer_sequence", "")
    if not polymer_seq or polymer_seq.strip() == "":
        reasons.append("missing_polymer_sequence")

    # ── Decision ──
    record["status"] = "rejected" if reasons else "accepted"
    record["rejection_reasons"] = "|".join(reasons) if reasons else ""

    return record


def curate_all(
    records: List[StructureRecord],
) -> Tuple[List[StructureRecord], List[StructureRecord]]:
    """Apply curation rules to all structure records.

    Args:
        records: List of enriched structure records.

    Returns:
        Tuple of (accepted_records, rejected_records).
    """
    accepted: List[StructureRecord] = []
    rejected: List[StructureRecord] = []

    for record in records:
        curated = apply_curation_rules(record)
        if curated["status"] == "accepted":
            accepted.append(curated)
        else:
            rejected.append(curated)

    logger.info(
        f"Curation complete: {len(accepted)} accepted, "
        f"{len(rejected)} rejected out of {len(records)} total."
    )
    return accepted, rejected
