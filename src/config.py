"""Centralized configuration for the PDB Ligand Curation Pipeline.

Every filtering threshold, exclusion list, and scoring weight is defined here
so that curation decisions are transparent, auditable, and easy to adjust.
"""
from dataclasses import dataclass, field
from typing import FrozenSet


# ── API Endpoints ──────────────────────────────────────────────────────────
SEARCH_API_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA_API_BASE = "https://data.rcsb.org/rest/v1/core"
CHEMCOMP_API_BASE = "https://data.rcsb.org/rest/v1/core/chemcomp"

# ── Rate Limiting ──────────────────────────────────────────────────────────
REQUEST_DELAY_SECONDS = 0.25  # 4 req/s — conservative for RCSB
MAX_RETRIES = 3
RETRY_BACKOFF_FACTOR = 2.0
REQUEST_TIMEOUT = 30  # seconds

# ── Search Parameters ──────────────────────────────────────────────────────
TARGET_STRUCTURE_COUNT = 1000
SEARCH_PAGE_SIZE = 250
RESOLUTION_CUTOFF = 2.5  # Angstroms
DATE_CUTOFF = "2021-01-01T00:00:00Z"  # ~5 years

# ── Crystallographic Artifact Exclusion List ────────────────────────────────
# These are common small molecules that appear in crystal structures but are
# NOT biologically relevant ligands. They are introduced during crystallization,
# cryoprotection, or purification. Sourced from:
#   - PDB Chemical Component Dictionary (CCD)
#   - Liebeschuetz et al. (2012) J. Comput.-Aided Mol. Des. 26:737-748
#   - Standard structural biology QC practice
#
# Each category is documented so reviewers can understand why it's excluded.

# Solvents — always present, never drug-relevant
SOLVENTS: FrozenSet[str] = frozenset({"HOH", "DOD"})

# Cryoprotectants — added to prevent ice crystal damage during X-ray data collection
CRYOPROTECTANTS: FrozenSet[str] = frozenset({
    "GOL",  # Glycerol
    "EDO",  # 1,2-Ethanediol (ethylene glycol)
    "MPD",  # (4S)-2-Methyl-2,4-pentanediol
    "PG4",  # Tetraethylene glycol
    "PEG",  # Di(hydroxyethyl)ether
    "P6G",  # Hexaethylene glycol
    "1PE",  # Pentaethylene glycol
    "2PE",  # Nonaethylene glycol
    "PGE",  # Triethylene glycol
    "PGO",  # S-1,2-Propanediol
})

# Buffer components — from purification/crystallization solutions
BUFFER_COMPONENTS: FrozenSet[str] = frozenset({
    "SO4",  # Sulfate ion
    "PO4",  # Phosphate ion
    "CL",   # Chloride ion
    "ACT",  # Acetate ion
    "FMT",  # Formate ion
    "CIT",  # Citrate
    "TRS",  # Tris(hydroxymethyl)aminomethane
    "MES",  # 2-(N-Morpholino)ethanesulfonic acid
    "HEP",  # HEPES — zwitterionic buffer
    "EPE",  # 4-(2-Hydroxyethyl)-1-piperazinepropanesulfonic acid
    "IPA",  # Isopropyl alcohol
    "AZI",  # Azide ion (preservative)
    "SCN",  # Thiocyanate ion
    "NO3",  # Nitrate
    "BR",   # Bromide
    "IOD",  # Iodide
    "F",    # Fluoride
})

# Common metal ions — crystallographic or structural, not drug-like
METAL_IONS: FrozenSet[str] = frozenset({
    "NA",  # Sodium
    "MG",  # Magnesium
    "CA",  # Calcium
    "ZN",  # Zinc
    "FE",  # Iron (ferrous/ferric — sometimes catalytic but not drug-like)
    "MN",  # Manganese
    "K",   # Potassium
    "CO",  # Cobalt
    "NI",  # Nickel
    "CU",  # Copper
    "CD",  # Cadmium
    "FE2", # Iron (II)
    "MO",  # Molybdenum
    "W",   # Tungsten (sometimes used as phasing agent)
    "SE",  # Selenium (from SeMet labeling)
    "HG",  # Mercury (heavy atom derivative)
    "PT",  # Platinum (heavy atom derivative)
    "AU",  # Gold
    "SR",  # Strontium
    "BA",  # Barium
    "CS",  # Cesium
    "RB",  # Rubidium
    "LI",  # Lithium
    "TL",  # Thallium
    "PB",  # Lead
    "YB",  # Ytterbium
    "LU",  # Lutetium
    "SM",  # Samarium
    "GD",  # Gadolinium
})

# Reducing agents & detergents — from protein purification
ADDITIVES: FrozenSet[str] = frozenset({
    "BME",  # Beta-mercaptoethanol
    "DTT",  # Dithiothreitol
    "DMS",  # Dimethyl sulfoxide
    "IMD",  # Imidazole (from Ni-NTA purification)
    "BOG",  # B-Octylglucoside (detergent)
    "LDA",  # Lauryl dimethylamine oxide (detergent)
    "SDS",  # Sodium dodecyl sulfate
    "OLC",  # Oleic acid
    "PLM",  # Palmitic acid
    "MYR",  # Myristic acid
    "UNX",  # Unknown ligand
    "UNL",  # Unknown ligand
})

# Combined exclusion set
ARTIFACT_LIGANDS: FrozenSet[str] = (
    SOLVENTS | CRYOPROTECTANTS | BUFFER_COMPONENTS | METAL_IONS | ADDITIVES
)


# ── Curation Thresholds ────────────────────────────────────────────────────
BFACTOR_THRESHOLD = 80.0      # Å² — ligands above this are flagged as low-confidence
OCCUPANCY_THRESHOLD = 0.8     # Ligand atoms below this occupancy are flagged
MIN_LIGAND_MW_DA = 100.0      # Daltons — below this likely a single atom/ion that slipped through

# ── Deduplication ──────────────────────────────────────────────────────────
SEQUENCE_IDENTITY_THRESHOLD = 0.95  # 95% — standard for near-identical protein clustering
KMER_SIZE = 3                        # For k-mer Jaccard similarity

# ── Quality Scoring Weights (must sum to 100) ──────────────────────────────
@dataclass(frozen=True)
class ScoringWeights:
    """Weights for the composite quality score (0-100 scale).
    
    Each component contributes proportionally to the final score.
    Weights are documented in METHODOLOGY.md.
    """
    resolution: float = 40.0       # Best predictor of atomic-level accuracy
    completeness: float = 20.0     # Full metadata = more useful downstream
    ligand_confidence: float = 20.0  # B-factor/occupancy directly affect MD reliability
    ccd_validation: float = 10.0   # Ensures ligand identity is trustworthy
    recency: float = 10.0          # Newer structures benefit from improved methods


DEFAULT_SCORING_WEIGHTS = ScoringWeights()

# ── Required Metadata Fields ───────────────────────────────────────────────
REQUIRED_METADATA_FIELDS = [
    "resolution",
    "organism",
    "deposition_date",
    "release_date",
]
