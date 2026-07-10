# Data Quality Report

*Auto-generated on 2026-07-10 21:40:37*

## Executive Summary

This report summarizes the quality of the curated PDB protein-ligand dataset
produced by the pipeline. The dataset is intended as candidate input for
molecular dynamics simulation screening in a computational drug discovery context.

| Metric | Value |
|---|---|
| Total structures processed | 100 |
| Accepted | 70 (70.0%) |
| Rejected | 30 (30.0%) |

---

## Rejection Breakdown

| Rejection Reason | Count | % of Rejected |
|---|---|---|
| No real (non-artifact) ligands | 30 | 100.0% |


---

## Resolution Distribution (Accepted Structures)

- **Count**: 70
- **Mean**: 1.75 Å
- **Median**: 1.73 Å
- **Std Dev**: 0.42 Å
- **Min**: 0.93 Å
- **Max**: 2.50 Å
- **< 1.5 Å**: 23 (32.9%)
- **1.5 – 2.0 Å**: 26 (37.1%)
- **2.0 – 2.5 Å**: 21 (30.0%)


---

## Top Ligands (Accepted Structures)

| Rank | Ligand ID | Occurrences |
|---|---|---|
| 1 | PRO | 5 |
| 2 | U5P | 4 |
| 3 | 44E | 3 |
| 4 | FAD | 2 |
| 5 | A1JO3 | 2 |
| 6 | AKG | 2 |
| 7 | SAH | 2 |
| 8 | A1DCD | 2 |
| 9 | A1DE3 | 2 |
| 10 | NAG | 2 |
| 11 | A1JPF | 1 |
| 12 | A1JH2 | 1 |
| 13 | A1JIG | 1 |
| 14 | A1JIH | 1 |
| 15 | A1JII | 1 |
| 16 | A1JIJ | 1 |
| 17 | A1JIK | 1 |
| 18 | A1JIL | 1 |
| 19 | A1JIM | 1 |
| 20 | A1JIN | 1 |

*Total unique ligands: 67*


---

## Organism Breakdown (Accepted Structures)

| Organism | Count | % of Total |
|---|---|---|
| Homo sapiens | 49 | 70.0% |
| unidentified | 2 | 2.9% |
| Aspergillus rugulosus | 2 | 2.9% |
| Cannabis sativa | 2 | 2.9% |
| Oceanicola granulosus HTCC2516 | 2 | 2.9% |
| Petroselinum crispum | 1 | 1.4% |
| Sulfurisphaera tokodaii str. 7 | 1 | 1.4% |
| Haemonchus contortus | 1 | 1.4% |
| Brugia malayi | 1 | 1.4% |
| Leishmania donovani | 1 | 1.4% |
| Severe acute respiratory syndrome coronavirus 2 | 1 | 1.4% |
| Streptomyces xanthophaeus | 1 | 1.4% |
| Schistosoma japonicum | 1 | 1.4% |
| Clostridioides difficile | 1 | 1.4% |
| Escherichia | 1 | 1.4% |
| Danio rerio | 1 | 1.4% |
| Vibrio vulnificus | 1 | 1.4% |
| Pseudomonas aeruginosa PAO1 | 1 | 1.4% |

*Total unique organisms: 18*


---

## Quality Score Distribution (Accepted Structures)

- **Mean**: 78.9
- **Median**: 78.3
- **Std Dev**: 12.4
- **Min**: 51.6
- **Max**: 100.0
- **Score ≥ 80**: 34 (48.6%)
- **Score 60-80**: 31 (44.3%)
- **Score < 60**: 5 (7.1%)


---

## Deduplication Summary (Accepted Structures)

- **Total accepted structures**: 70
- **Unique sequence clusters**: 36
- **Unique representatives**: 36
- **Flagged as duplicates**: 34 (48.6%)


---

## Known Limitations and Biases

1. **Selection bias toward well-studied proteins**: High-resolution structures
   are disproportionately from heavily-studied drug targets (kinases, proteases,
   GPCRs), which skews the dataset toward these protein families.

2. **B-factor / occupancy limitations**: The Data API REST endpoints do not
   expose per-atom B-factor or occupancy data. We use formula weight as a proxy
   for flagging suspicious ligands. Full B-factor analysis would require parsing
   mmCIF coordinate files directly.

3. **Sequence deduplication is approximate**: K-mer Jaccard similarity is a
   fast heuristic, not a rigorous sequence alignment. At 95% threshold with
   k=3, it may under-cluster distantly related proteins or over-cluster short
   peptides. For production use, a proper BLAST/MMseqs2 clustering would be
   more appropriate.

4. **Ligand identity ≠ binding mode**: Two structures with the same ligand ID
   may have the ligand bound in different orientations or sites. This dataset
   does not distinguish binding modes.

5. **No assessment of crystal contacts**: Some ligands may be bound at crystal
   packing interfaces rather than biologically relevant sites. This requires
   biological assembly analysis beyond the scope of this pipeline.

6. **Temporal bias**: Restricting to structures released after 2021 biases
   toward organisms and targets of recent research interest.
