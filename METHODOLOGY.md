# Methodology: PDB Protein-Ligand Dataset Curation

## What This Pipeline Does

This pipeline builds a curated dataset of protein-ligand crystal structures from the RCSB Protein Data Bank (PDB), suitable for molecular dynamics (MD) simulation screening. In drug discovery, researchers use MD simulations to study how drug candidates bind to protein targets — but the quality of these simulations depends entirely on the quality of the starting structures. This pipeline automates the work of selecting and validating those structures.

## Why Curation Matters

The PDB contains over 200,000 experimentally determined structures, but not all are suitable for MD simulations. Common problems include:

- **Crystallographic artifacts**: chemicals used during the experiment (buffers, cryoprotectants, detergents) appear in the structure but are not real drug targets
- **Low-resolution structures**: atomic positions are imprecise, leading to unreliable simulation starting points
- **Redundancy**: the same protein may be solved dozens of times by different labs
- **Missing data**: incomplete records make downstream analysis unreliable

Without curation, a researcher might waste weeks running MD simulations on structures with glycerol (a cryoprotectant) instead of actual drug molecules.

---

## Data Source

**RCSB Protein Data Bank** (https://www.rcsb.org/) — the global archive of experimentally determined 3D structures of biological macromolecules. We use two public APIs:

1. **Search API** (https://search.rcsb.org/rcsbsearch/v2/query) — finds structures matching our criteria
2. **Data API** (https://data.rcsb.org/rest/v1/core/) — retrieves detailed metadata for each structure

No authentication is required. We enforce conservative rate limits (4 requests/second) to respect RCSB's servers.

---

## Curation Decisions (and Why)

### 1. Resolution Cutoff: ≤ 2.5 Å

**What it means**: Resolution measures how precisely we can see individual atoms in the crystal structure. Lower numbers are better — 1.0 Å means we can distinguish individual atoms clearly, while 3.0 Å means we're working with a blurry picture.

**Why 2.5 Å**: This is the standard threshold used in computational drug discovery. At this resolution, we can reliably determine:
- The backbone structure of the protein
- Side chain orientations (important for understanding binding)
- Ligand positioning within the binding pocket

Above 2.5 Å, ligand positions become uncertain enough that MD simulations starting from these coordinates may not be physically meaningful. This threshold is widely used in the field (e.g., by D.E. Shaw Research, Schrödinger, and other computational chemistry groups).

### 2. X-ray Diffraction Only

**Why**: X-ray crystallography is the gold standard for determining atomic-resolution structures of protein-ligand complexes. Other methods (cryo-EM, NMR) are valuable but have different characteristics:
- **Cryo-EM**: excellent for large complexes but typically lower resolution for small-molecule binding details
- **NMR**: gives solution-state information but is limited to smaller proteins and doesn't always resolve ligand binding precisely

For MD simulation screening of drug-like small molecules, X-ray structures provide the most reliable starting coordinates.

### 3. Protein-Only Structures

**Why**: We filter for structures containing only protein polymer entities (no DNA, RNA, or hybrid complexes). This is because:
- MD force fields for protein-ligand systems are more mature and reliable
- The target use case (drug discovery screening) primarily involves protein targets
- DNA/RNA-ligand simulations require specialized force fields and setup

### 4. Recent Structures (Released After 2021)

**Why**: Newer structures benefit from:
- Improved data collection technology (better synchrotron beamlines, faster detectors)
- Modern refinement software (more accurate atomic positions)
- Updated validation standards (the PDB has progressively tightened quality requirements)

This also keeps the dataset size manageable (~1000 structures) while ensuring relevance.

### 5. Crystallographic Artifact Exclusion

**What**: We maintain a curated list of ~80 chemical components that are NOT real ligands but appear in crystal structures as a side effect of the experimental process.

**Categories and examples**:

| Category | Examples | Why They're Present |
|---|---|---|
| Solvents | HOH (water), DOD | Ubiquitous — not drug-relevant |
| Cryoprotectants | GOL (glycerol), EDO (ethylene glycol), MPD | Added to prevent ice crystal formation during X-ray data collection |
| Buffer ions | SO4 (sulfate), PO4 (phosphate), CL (chloride), TRS (Tris) | From purification and crystallization solutions |
| Metal ions | NA, MG, CA, ZN, K | Structural or from crystallization conditions — not drug-like |
| Reducing agents | BME (beta-mercaptoethanol), DTT | Used to prevent protein oxidation during purification |
| Detergents | BOG, LDA | Used for membrane protein solubilization |

This list is based on the PDB Chemical Component Dictionary and published best practices (Liebeschuetz et al., 2012, *J. Comput.-Aided Mol. Des.*).

**Why it matters**: If we don't exclude these, our dataset would be dominated by "structures bound to glycerol" instead of actual drug candidates. The exclusion list is explicit and configurable in `src/config.py`.

### 6. Ligand Validation Against the Chemical Component Dictionary (CCD)

**What**: Every ligand in the PDB has a 3-letter code (e.g., "STI" for imatinib, "ADP" for adenosine diphosphate). We verify each code against the official CCD to ensure the ligand identity is correct.

**Why**: Occasionally, ligand assignments contain errors or the component has been deprecated. Using unvalidated ligand identities could lead to parameterizing the wrong molecule for simulation.

### 7. Sequence-Based Deduplication (95% Identity)

**What**: Many proteins in the PDB have been solved multiple times — sometimes dozens of times — with different ligands, different crystal forms, or by different research groups. We cluster structures by protein sequence similarity and flag redundant entries.

**Why 95% identity**: This is the standard threshold for identifying "essentially the same protein" in structural bioinformatics:
- 95-100% identity = same protein, possibly minor mutations or truncations
- 70-95% = close homologs (same fold, different proteins)
- Below 30% = unrelated

We use k-mer Jaccard similarity (k=3) as a fast alignment-free heuristic. Within each cluster, we keep the structure with the best resolution as the "representative" — the others are flagged as duplicates but remain in the dataset for transparency.

### 8. Quality Scoring

**What**: Each accepted structure receives a quality score from 0-100 based on five weighted components:

| Component | Weight | Rationale |
|---|---|---|
| Resolution | 40% | Most important factor for atomic accuracy |
| Metadata completeness | 20% | Complete records enable downstream analysis |
| Ligand confidence | 20% | B-factor/occupancy flags indicate reliability |
| CCD validation | 10% | Confirms ligand identity |
| Recency | 10% | Newer methods and standards |

**Why these weights**: Resolution dominates because it's the single most predictive factor of whether a structure will produce a reliable MD simulation. The other factors provide secondary quality signals.

---

## What Gets Rejected (and Why It's Documented)

The rejected set is explicitly maintained with logged reasons because:

1. **Transparency**: Anyone reviewing this dataset can see exactly what was excluded and why
2. **Reproducibility**: Changing a threshold should produce a predictable change in the accept/reject boundary
3. **Auditability**: In a regulated environment (e.g., pharmaceutical R&D), data provenance is critical

A structure is rejected if:
- Its only non-polymer entities are crystallographic artifacts (no real ligands)
- Resolution data is missing (quality cannot be assessed)
- Polymer sequence data is missing (deduplication cannot be performed)

---

## Known Limitations

1. **B-factor data is approximate**: The PDB Data API doesn't expose per-atom B-factors through REST endpoints. We use formula weight as a proxy. Full B-factor analysis would require parsing mmCIF coordinate files.

2. **Deduplication is heuristic**: K-mer Jaccard similarity is fast but approximate. Production pipelines use BLAST or MMseqs2 for rigorous sequence clustering.

3. **No binding-site analysis**: We don't assess whether ligands are in biologically relevant binding sites vs. crystal contacts. This would require biological assembly analysis.

4. **Selection bias**: Restricting to recent, high-resolution X-ray structures biases toward well-funded, heavily-studied drug targets.

5. **Single-structure representation**: We select one representative per sequence cluster, but different ligand-bound conformations of the same protein may be scientifically valuable.

---

## References

- Liebeschuetz, J., Hennemann, J., Olsson, T., & Groom, C. R. (2012). The good, the bad and the twisted: a survey of ligand geometry in protein crystal structures. *J. Comput.-Aided Mol. Des.*, 26, 737-748.
- Berman, H. M., et al. (2000). The Protein Data Bank. *Nucleic Acids Res.*, 28, 235-242.
- Rose, Y., et al. (2020). RCSB Protein Data Bank: Architectural Advances. *J. Mol. Biol.*, 166230.
