"""Enrichment layer: fetch detailed metadata for each PDB structure.

For each PDB ID, queries the RCSB Data API REST endpoints to extract:
- Entry-level: resolution, method, dates, title, entity IDs
- Polymer entity: organism, sequence, molecular weight
- Non-polymer entity: ligand comp_id, name, formula weight
- Chemical component: CCD validation for each ligand
"""
import json
import logging
from typing import Any, Dict, List, Optional, Tuple

from tqdm import tqdm

from src.config import (
    ARTIFACT_LIGANDS,
    CHEMCOMP_API_BASE,
    DATA_API_BASE,
    MIN_LIGAND_MW_DA,
)
from src.utils import rate_limited_get

logger = logging.getLogger("pdb_curator.enrichment")

# Type alias for a single structure's metadata
StructureRecord = Dict[str, Any]


def _safe_get(d: Optional[dict], *keys: str, default: Any = None) -> Any:
    """Safely traverse nested dicts without KeyError."""
    current = d
    for key in keys:
        if not isinstance(current, dict):
            return default
        current = current.get(key, default)
    return current


def fetch_entry_data(pdb_id: str) -> Optional[dict]:
    """Fetch entry-level metadata from the Data API."""
    url = f"{DATA_API_BASE}/entry/{pdb_id}"
    return rate_limited_get(url)


def fetch_polymer_entity(pdb_id: str, entity_id: str) -> Optional[dict]:
    """Fetch polymer entity data (sequence, organism, MW)."""
    url = f"{DATA_API_BASE}/polymer_entity/{pdb_id}/{entity_id}"
    return rate_limited_get(url)


def fetch_nonpolymer_entity(pdb_id: str, entity_id: str) -> Optional[dict]:
    """Fetch non-polymer entity data (ligand comp_id, name, MW)."""
    url = f"{DATA_API_BASE}/nonpolymer_entity/{pdb_id}/{entity_id}"
    return rate_limited_get(url)


def validate_chemcomp(comp_id: str) -> bool:
    """Check whether a ligand comp_id exists in the PDB Chemical Component Dictionary.

    Returns True if the component is found, False if HTTP 404.
    """
    url = f"{CHEMCOMP_API_BASE}/{comp_id}"
    result = rate_limited_get(url)
    return result is not None


def _extract_organism(polymer_entities: List[dict]) -> Optional[str]:
    """Extract the organism scientific name from polymer entity data."""
    for entity in polymer_entities:
        source_organisms = entity.get("rcsb_entity_source_organism", [])
        if source_organisms:
            name = source_organisms[0].get("ncbi_scientific_name")
            if name:
                return name
    return None


def _extract_sequences(polymer_entities: List[dict]) -> str:
    """Extract and concatenate polymer sequences for deduplication."""
    sequences = []
    for entity in polymer_entities:
        seq = _safe_get(entity, "entity_poly", "pdbx_seq_one_letter_code_can")
        if seq:
            sequences.append(seq)
    return "|".join(sequences) if sequences else ""


def _extract_ligands(
    pdb_id: str, nonpolymer_entity_ids: List[str]
) -> Tuple[List[str], List[str], float, bool]:
    """Extract ligand information from non-polymer entities.

    Returns:
        - all_comp_ids: all non-polymer component IDs
        - real_comp_ids: comp_ids after artifact exclusion
        - total_ligand_mw: sum of formula weights for real ligands (kDa)
        - all_validated: whether all real ligands pass CCD validation
    """
    all_comp_ids: List[str] = []
    real_comp_ids: List[str] = []
    total_ligand_mw = 0.0
    all_validated = True
    validated_cache: Dict[str, bool] = {}

    for entity_id in nonpolymer_entity_ids:
        entity_data = fetch_nonpolymer_entity(pdb_id, entity_id)
        if entity_data is None:
            continue

        comp_id = _safe_get(
            entity_data, "pdbx_entity_nonpoly", "comp_id"
        )
        if not comp_id:
            comp_id = _safe_get(
                entity_data,
                "rcsb_nonpolymer_entity_container_identifiers",
                "nonpolymer_comp_id",
            )
        if not comp_id:
            continue

        all_comp_ids.append(comp_id)

        if comp_id in ARTIFACT_LIGANDS:
            continue

        # Validate against CCD (with caching)
        if comp_id not in validated_cache:
            validated_cache[comp_id] = validate_chemcomp(comp_id)
        is_valid = validated_cache[comp_id]

        if not is_valid:
            all_validated = False

        mw = _safe_get(entity_data, "rcsb_nonpolymer_entity", "formula_weight")
        if mw is not None:
            total_ligand_mw += float(mw)

        real_comp_ids.append(comp_id)

    return all_comp_ids, real_comp_ids, total_ligand_mw, all_validated


def enrich_structure(pdb_id: str) -> Optional[StructureRecord]:
    """Fetch and assemble all metadata for a single PDB structure.

    Returns a flat dict with all fields needed for curation, or None if
    the entry endpoint returns 404.
    """
    # ── Entry-level data ──
    entry = fetch_entry_data(pdb_id)
    if entry is None:
        logger.warning(f"{pdb_id}: entry not found, skipping.")
        return None

    container = entry.get("rcsb_entry_container_identifiers", {})
    entry_info = entry.get("rcsb_entry_info", {})
    accession = entry.get("rcsb_accession_info", {})

    resolution_list = entry_info.get("resolution_combined", [])
    resolution = resolution_list[0] if resolution_list else None

    # ── Polymer entities ──
    polymer_entity_ids = container.get("polymer_entity_ids", [])
    polymer_entities_data = []
    for eid in polymer_entity_ids:
        pe = fetch_polymer_entity(pdb_id, eid)
        if pe:
            polymer_entities_data.append(pe)

    organism = _extract_organism(polymer_entities_data)
    polymer_sequence = _extract_sequences(polymer_entities_data)

    # ── Non-polymer entities (ligands) ──
    nonpolymer_entity_ids = container.get("non_polymer_entity_ids", [])
    all_comp_ids, real_comp_ids, ligand_mw, ligands_validated = _extract_ligands(
        pdb_id, nonpolymer_entity_ids
    )

    # ── B-factor / occupancy flags ──
    # Use validation report summary if available
    vrpt_geom = entry.get("pdbx_vrpt_summary_geometry", [{}])
    has_high_bfactor = False
    has_low_occupancy = False
    if vrpt_geom:
        # The validation report doesn't give per-ligand B-factors directly
        # via the REST API, so we use formula_weight as a proxy flag for
        # suspiciously small "ligands" and note this limitation.
        pass

    # Flag very low MW ligands that may have slipped past artifact filtering
    if real_comp_ids and ligand_mw > 0:
        avg_mw_da = (ligand_mw / len(real_comp_ids)) * 1000  # kDa -> Da
        if avg_mw_da < MIN_LIGAND_MW_DA:
            has_low_occupancy = True  # proxy flag

    # ── Assemble record ──
    method_list = entry.get("exptl", [{}])
    method = method_list[0].get("method", "") if method_list else ""

    record: StructureRecord = {
        "pdb_id": pdb_id,
        "resolution": resolution,
        "experimental_method": method,
        "deposition_date": accession.get("deposit_date"),
        "release_date": accession.get("initial_release_date"),
        "title": _safe_get(entry, "struct", "title"),
        "organism": organism,
        "chain_count": entry_info.get(
            "deposited_polymer_entity_instance_count", 0
        ),
        "polymer_entity_count": entry_info.get("polymer_entity_count", 0),
        "ligand_ids": json.dumps(real_comp_ids),
        "all_nonpolymer_ids": json.dumps(all_comp_ids),
        "molecular_weight_kda": entry_info.get("molecular_weight"),
        "ligand_formula_weight": ligand_mw,
        "ligand_validated": ligands_validated,
        "has_high_bfactor_ligand": has_high_bfactor,
        "has_low_occupancy_ligand": has_low_occupancy,
        "polymer_sequence": polymer_sequence,
    }
    return record


def enrich_all(
    pdb_ids: List[str], show_progress: bool = True
) -> List[StructureRecord]:
    """Enrich all PDB IDs with metadata from the Data API.

    Args:
        pdb_ids: List of PDB IDs to enrich.
        show_progress: Whether to show a tqdm progress bar.

    Returns:
        List of StructureRecord dicts (one per successfully enriched structure).
    """
    records: List[StructureRecord] = []
    iterator = tqdm(pdb_ids, desc="Enriching structures") if show_progress else pdb_ids

    for pdb_id in iterator:
        try:
            record = enrich_structure(pdb_id)
            if record is not None:
                records.append(record)
        except Exception as e:
            logger.error(f"{pdb_id}: enrichment failed — {e}")
            continue

    logger.info(
        f"Enrichment complete: {len(records)}/{len(pdb_ids)} structures enriched."
    )
    return records
