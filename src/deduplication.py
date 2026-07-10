"""Sequence-similarity deduplication for protein structures.

Multiple crystal structures of the same protein exist in the PDB (e.g.,
resolved at different resolutions, with different ligands, by different labs).
For dataset curation, we want to:
1. Identify clusters of near-identical protein sequences
2. Keep the best-resolution structure as the 'representative'
3. Flag others as duplicates (they stay in the dataset but are marked)

We use k-mer Jaccard similarity as a fast, alignment-free heuristic.
This avoids the BioPython dependency while providing reliable clustering
at the 95% identity threshold used for near-identical proteins.

See METHODOLOGY.md for why 95% identity was chosen.
"""
import hashlib
import logging
from collections import defaultdict
from typing import Any, Dict, FrozenSet, List, Optional, Set, Tuple

from src.config import KMER_SIZE, SEQUENCE_IDENTITY_THRESHOLD

logger = logging.getLogger("pdb_curator.deduplication")

StructureRecord = Dict[str, Any]


def sequence_to_kmers(sequence: str, k: int = KMER_SIZE) -> FrozenSet[str]:
    """Convert a protein sequence to a set of k-mers.

    Args:
        sequence: Amino acid sequence (one-letter codes).
        k: Length of each k-mer.

    Returns:
        Frozen set of k-mer strings.
    """
    if len(sequence) < k:
        return frozenset()
    # Remove non-standard characters and gaps
    clean = "".join(c for c in sequence.upper() if c.isalpha())
    return frozenset(clean[i : i + k] for i in range(len(clean) - k + 1))


def jaccard_similarity(set_a: FrozenSet[str], set_b: FrozenSet[str]) -> float:
    """Compute Jaccard similarity between two sets.

    J(A, B) = |A ∩ B| / |A ∪ B|

    Returns:
        Similarity in [0.0, 1.0]. Returns 0.0 if both sets are empty.
    """
    if not set_a and not set_b:
        return 0.0
    intersection = len(set_a & set_b)
    union = len(set_a | set_b)
    return intersection / union if union > 0 else 0.0


def sequence_hash(sequence: str) -> str:
    """Create a deterministic hash of a protein sequence for fast lookup."""
    clean = "".join(c for c in sequence.upper() if c.isalpha())
    return hashlib.md5(clean.encode()).hexdigest()


def cluster_by_sequence(
    records: List[StructureRecord],
    threshold: float = SEQUENCE_IDENTITY_THRESHOLD,
    k: int = KMER_SIZE,
) -> List[StructureRecord]:
    """Cluster structures by sequence similarity and mark duplicates.

    Uses single-linkage clustering with k-mer Jaccard similarity.
    Within each cluster, the structure with the best (lowest) resolution
    is chosen as the representative.

    Args:
        records: List of accepted structure records.
        threshold: Minimum Jaccard similarity to consider as 'same protein'.
        k: k-mer size for sequence comparison.

    Returns:
        Records with deduplication fields populated:
        - is_sequence_duplicate: True if not the cluster representative
        - duplicate_cluster_id: integer cluster ID
        - duplicate_representative: PDB ID of the cluster representative
        - polymer_sequence_hash: MD5 hash of the sequence
    """
    if not records:
        return records

    # ── Step 1: Extract sequences and compute k-mer sets ──
    kmer_sets: List[Tuple[int, FrozenSet[str]]] = []
    for idx, record in enumerate(records):
        seq = record.get("polymer_sequence", "")
        seq_parts = seq.split("|") if seq else []
        # Use the longest sequence as the representative
        longest = max(seq_parts, key=len) if seq_parts else ""
        kmers = sequence_to_kmers(longest, k)
        kmer_sets.append((idx, kmers))
        record["polymer_sequence_hash"] = sequence_hash(longest)

    # ── Step 2: Greedy single-linkage clustering ──
    n = len(records)
    cluster_assignment: List[int] = [-1] * n
    current_cluster = 0

    for i in range(n):
        if cluster_assignment[i] != -1:
            continue
        # Start new cluster with record i
        cluster_assignment[i] = current_cluster
        idx_i, kmers_i = kmer_sets[i]

        if not kmers_i:  # Empty sequence — own cluster
            current_cluster += 1
            continue

        # Find all unassigned records similar to i
        for j in range(i + 1, n):
            if cluster_assignment[j] != -1:
                continue
            idx_j, kmers_j = kmer_sets[j]
            if not kmers_j:
                continue
            sim = jaccard_similarity(kmers_i, kmers_j)
            if sim >= threshold:
                cluster_assignment[j] = current_cluster

        current_cluster += 1

    # ── Step 3: Pick representative per cluster (best resolution) ──
    clusters: Dict[int, List[int]] = defaultdict(list)
    for idx, cluster_id in enumerate(cluster_assignment):
        clusters[cluster_id].append(idx)

    dup_count = 0
    for cluster_id, member_indices in clusters.items():
        # Sort by resolution (ascending — lower is better), None last
        members = sorted(
            member_indices,
            key=lambda i: records[i].get("resolution") or 999.0,
        )
        representative_idx = members[0]
        representative_id = records[representative_idx]["pdb_id"]

        for idx in members:
            records[idx]["duplicate_cluster_id"] = cluster_id
            records[idx]["duplicate_representative"] = representative_id
            if idx == representative_idx:
                records[idx]["is_sequence_duplicate"] = False
            else:
                records[idx]["is_sequence_duplicate"] = True
                dup_count += 1

    unique_clusters = len(clusters)
    logger.info(
        f"Deduplication complete: {unique_clusters} unique sequence clusters, "
        f"{dup_count} duplicates flagged out of {n} structures."
    )
    return records
