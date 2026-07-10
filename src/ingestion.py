"""Ingestion layer: query the RCSB PDB Search API for protein-ligand structures.

Uses the Search API v2 to find X-ray crystal structures with:
- Resolution ≤ 2.5 Å
- Released after 2021-01-01 (~5 years)
- At least one non-polymer entity (potential ligand)
- Protein-only polymer content (no DNA/RNA complexes)
"""
import logging
from typing import List

from src.config import (
    DATE_CUTOFF,
    RESOLUTION_CUTOFF,
    SEARCH_API_URL,
    SEARCH_PAGE_SIZE,
    TARGET_STRUCTURE_COUNT,
)
from src.utils import rate_limited_post

logger = logging.getLogger("pdb_curator.ingestion")


def build_search_query(start: int = 0, rows: int = SEARCH_PAGE_SIZE) -> dict:
    """Build the PDB Search API query payload.

    The query uses boolean AND logic to combine:
    1. X-ray diffraction method only
    2. Resolution ≤ cutoff
    3. At least 1 non-polymer entity present
    4. Released after date cutoff
    5. Protein-only structures (excludes DNA/RNA complexes)

    Returns:
        JSON-serializable query dict for POST to the Search API.
    """
    return {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "X-RAY DIFFRACTION",
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.resolution_combined",
                        "operator": "less_or_equal",
                        "value": RESOLUTION_CUTOFF,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                        "operator": "greater",
                        "value": 0,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_accession_info.initial_release_date",
                        "operator": "greater",
                        "value": DATE_CUTOFF,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_entry_info.selected_polymer_entity_types",
                        "operator": "exact_match",
                        "value": "Protein (only)",
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": start, "rows": rows},
            "results_content_type": ["experimental"],
            "sort": [
                {
                    "sort_by": "rcsb_accession_info.initial_release_date",
                    "direction": "desc",
                }
            ],
        },
    }


def fetch_pdb_ids(max_structures: int = TARGET_STRUCTURE_COUNT) -> List[str]:
    """Fetch PDB IDs matching our search criteria, with pagination.

    Args:
        max_structures: Maximum number of PDB IDs to retrieve.

    Returns:
        List of PDB ID strings (e.g., ['8ABC', '7XYZ', ...]).
    """
    all_ids: List[str] = []
    start = 0

    logger.info(
        f"Querying PDB Search API for up to {max_structures} structures "
        f"(resolution ≤ {RESOLUTION_CUTOFF} Å, released after {DATE_CUTOFF})"
    )

    while len(all_ids) < max_structures:
        rows = min(SEARCH_PAGE_SIZE, max_structures - len(all_ids))
        query = build_search_query(start=start, rows=rows)

        try:
            response = rate_limited_post(SEARCH_API_URL, query)
        except Exception as e:
            logger.error(f"Search API request failed at offset {start}: {e}")
            break

        if response is None:
            logger.warning("Search API returned None — stopping pagination.")
            break

        total_count = response.get("total_count", 0)
        result_set = response.get("result_set", [])

        if not result_set:
            logger.info("No more results from Search API.")
            break

        page_ids = [hit["identifier"] for hit in result_set]
        all_ids.extend(page_ids)

        logger.info(
            f"  Page {start // SEARCH_PAGE_SIZE + 1}: "
            f"fetched {len(page_ids)} IDs "
            f"(total so far: {len(all_ids)}/{total_count} available)"
        )

        start += rows

        if start >= total_count:
            break

    final_ids = all_ids[:max_structures]
    logger.info(f"Ingestion complete: {len(final_ids)} PDB IDs collected.")
    return final_ids
