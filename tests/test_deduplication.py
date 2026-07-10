"""Tests for sequence-similarity deduplication."""
import pytest

from src.deduplication import (
    cluster_by_sequence,
    jaccard_similarity,
    sequence_hash,
    sequence_to_kmers,
)


class TestKmerGeneration:
    def test_basic_kmer_extraction(self):
        kmers = sequence_to_kmers("ABCDE", k=3)
        assert kmers == frozenset({"ABC", "BCD", "CDE"})

    def test_short_sequence_returns_empty(self):
        kmers = sequence_to_kmers("AB", k=3)
        assert kmers == frozenset()

    def test_single_kmer(self):
        kmers = sequence_to_kmers("ABC", k=3)
        assert kmers == frozenset({"ABC"})

    def test_non_alpha_characters_removed(self):
        kmers = sequence_to_kmers("A-B-C-D-E", k=3)
        assert kmers == frozenset({"ABC", "BCD", "CDE"})


class TestJaccardSimilarity:
    def test_identical_sets(self):
        s = frozenset({"ABC", "BCD"})
        assert jaccard_similarity(s, s) == 1.0

    def test_disjoint_sets(self):
        a = frozenset({"ABC"})
        b = frozenset({"XYZ"})
        assert jaccard_similarity(a, b) == 0.0

    def test_partial_overlap(self):
        a = frozenset({"ABC", "BCD", "CDE"})
        b = frozenset({"ABC", "BCD", "XYZ"})
        # Intersection: 2, Union: 4
        assert jaccard_similarity(a, b) == 0.5

    def test_empty_sets(self):
        assert jaccard_similarity(frozenset(), frozenset()) == 0.0


class TestSequenceHash:
    def test_deterministic(self):
        assert sequence_hash("ABCDE") == sequence_hash("ABCDE")

    def test_case_insensitive(self):
        assert sequence_hash("abcde") == sequence_hash("ABCDE")

    def test_different_sequences_different_hashes(self):
        assert sequence_hash("ABCDE") != sequence_hash("FGHIJ")


class TestClustering:
    def test_identical_sequences_cluster_together(self, duplicate_structures):
        result = cluster_by_sequence(duplicate_structures)
        # 8AA1 and 8AA2 have identical sequences
        r1 = next(r for r in result if r["pdb_id"] == "8AA1")
        r2 = next(r for r in result if r["pdb_id"] == "8AA2")
        assert r1["duplicate_cluster_id"] == r2["duplicate_cluster_id"]

    def test_different_sequences_different_clusters(self, duplicate_structures):
        result = cluster_by_sequence(duplicate_structures)
        r1 = next(r for r in result if r["pdb_id"] == "8AA1")
        r3 = next(r for r in result if r["pdb_id"] == "8BB1")
        assert r1["duplicate_cluster_id"] != r3["duplicate_cluster_id"]

    def test_best_resolution_is_representative(self, duplicate_structures):
        result = cluster_by_sequence(duplicate_structures)
        r1 = next(r for r in result if r["pdb_id"] == "8AA1")
        r2 = next(r for r in result if r["pdb_id"] == "8AA2")
        # 8AA1 has resolution 1.5 (better) — should be representative
        assert r1["is_sequence_duplicate"] is False
        assert r2["is_sequence_duplicate"] is True
        assert r2["duplicate_representative"] == "8AA1"

    def test_empty_input(self):
        result = cluster_by_sequence([])
        assert result == []

    def test_single_structure(self, good_structure):
        result = cluster_by_sequence([good_structure])
        assert len(result) == 1
        assert result[0]["is_sequence_duplicate"] is False
