"""Reporting layer: auto-generate DATA_QUALITY_REPORT.md.

Produces a comprehensive data quality report with:
- Summary statistics (total, accepted, rejected)
- Rejection reason breakdown
- Resolution distribution
- Top ligands and organisms
- Quality score distribution
- Deduplication statistics
- Known limitations
"""
import json
import logging
import os
from collections import Counter
from datetime import datetime
from typing import Any, Dict, List

import pandas as pd

from src.database import load_dataframe

logger = logging.getLogger("pdb_curator.reporting")


def _rejection_breakdown(df_rejected: pd.DataFrame) -> str:
    """Generate rejection reason breakdown table."""
    if df_rejected.empty:
        return "No structures were rejected.\n"

    reasons_counter: Counter = Counter()
    for reasons_str in df_rejected["rejection_reasons"].dropna():
        for reason in reasons_str.split("|"):
            reason = reason.strip()
            if reason:
                reasons_counter[reason] += 1

    total = len(df_rejected)
    lines = ["| Rejection Reason | Count | % of Rejected |"]
    lines.append("|---|---|---|")
    for reason, count in reasons_counter.most_common():
        pct = (count / total) * 100
        # Human-readable reason names
        display = {
            "no_real_ligands": "No real (non-artifact) ligands",
            "missing_resolution": "Missing resolution data",
            "missing_polymer_sequence": "Missing polymer sequence",
        }.get(reason, reason)
        lines.append(f"| {display} | {count} | {pct:.1f}% |")

    return "\n".join(lines) + "\n"


def _resolution_stats(df: pd.DataFrame) -> str:
    """Generate resolution distribution statistics."""
    res = df["resolution"].dropna()
    if res.empty:
        return "No resolution data available.\n"

    lines = [
        f"- **Count**: {len(res)}",
        f"- **Mean**: {res.mean():.2f} Å",
        f"- **Median**: {res.median():.2f} Å",
        f"- **Std Dev**: {res.std():.2f} Å",
        f"- **Min**: {res.min():.2f} Å",
        f"- **Max**: {res.max():.2f} Å",
        f"- **< 1.5 Å**: {(res < 1.5).sum()} ({(res < 1.5).mean() * 100:.1f}%)",
        f"- **1.5 – 2.0 Å**: {((res >= 1.5) & (res < 2.0)).sum()} ({((res >= 1.5) & (res < 2.0)).mean() * 100:.1f}%)",
        f"- **2.0 – 2.5 Å**: {((res >= 2.0) & (res <= 2.5)).sum()} ({((res >= 2.0) & (res <= 2.5)).mean() * 100:.1f}%)",
    ]
    return "\n".join(lines) + "\n"


def _top_ligands(df: pd.DataFrame, top_n: int = 20) -> str:
    """Generate top ligand frequency table."""
    all_ligands: List[str] = []
    for ids_str in df["ligand_ids"].dropna():
        try:
            ids = json.loads(ids_str)
            all_ligands.extend(ids)
        except (json.JSONDecodeError, TypeError):
            continue

    if not all_ligands:
        return "No ligand data available.\n"

    counter = Counter(all_ligands)
    lines = ["| Rank | Ligand ID | Occurrences |"]
    lines.append("|---|---|---|")
    for rank, (lig, count) in enumerate(counter.most_common(top_n), 1):
        lines.append(f"| {rank} | {lig} | {count} |")

    lines.append(f"\n*Total unique ligands: {len(counter)}*")
    return "\n".join(lines) + "\n"


def _organism_breakdown(df: pd.DataFrame, top_n: int = 20) -> str:
    """Generate organism breakdown table."""
    organisms = df["organism"].dropna()
    if organisms.empty:
        return "No organism data available.\n"

    counter = Counter(organisms)
    total = len(organisms)
    lines = ["| Organism | Count | % of Total |"]
    lines.append("|---|---|---|")
    for org, count in counter.most_common(top_n):
        pct = (count / total) * 100
        lines.append(f"| {org} | {count} | {pct:.1f}% |")

    lines.append(f"\n*Total unique organisms: {len(counter)}*")
    return "\n".join(lines) + "\n"


def _quality_score_stats(df: pd.DataFrame) -> str:
    """Generate quality score distribution statistics."""
    scores = df["quality_score"].dropna()
    if scores.empty:
        return "No quality score data available.\n"

    lines = [
        f"- **Mean**: {scores.mean():.1f}",
        f"- **Median**: {scores.median():.1f}",
        f"- **Std Dev**: {scores.std():.1f}",
        f"- **Min**: {scores.min():.1f}",
        f"- **Max**: {scores.max():.1f}",
        f"- **Score ≥ 80**: {(scores >= 80).sum()} ({(scores >= 80).mean() * 100:.1f}%)",
        f"- **Score 60-80**: {((scores >= 60) & (scores < 80)).sum()} ({((scores >= 60) & (scores < 80)).mean() * 100:.1f}%)",
        f"- **Score < 60**: {(scores < 60).sum()} ({(scores < 60).mean() * 100:.1f}%)",
    ]
    return "\n".join(lines) + "\n"


def _dedup_stats(df: pd.DataFrame) -> str:
    """Generate deduplication statistics."""
    if "is_sequence_duplicate" not in df.columns:
        return "Deduplication not performed.\n"

    total = len(df)
    dups = df["is_sequence_duplicate"].sum()
    unique = total - dups
    clusters = df["duplicate_cluster_id"].nunique()

    lines = [
        f"- **Total accepted structures**: {total}",
        f"- **Unique sequence clusters**: {clusters}",
        f"- **Unique representatives**: {unique}",
        f"- **Flagged as duplicates**: {dups} ({(dups / max(total, 1)) * 100:.1f}%)",
    ]
    return "\n".join(lines) + "\n"


def generate_report(data_dir: str = "data", output_path: str = "DATA_QUALITY_REPORT.md") -> str:
    """Generate the full DATA_QUALITY_REPORT.md file.

    Args:
        data_dir: Directory containing the SQLite database.
        output_path: Path to write the report markdown file.

    Returns:
        The report content as a string.
    """
    df_all = load_dataframe(data_dir)
    df_accepted = load_dataframe(data_dir, status="accepted")
    df_rejected = load_dataframe(data_dir, status="rejected")

    total = len(df_all)
    accepted = len(df_accepted)
    rejected = len(df_rejected)
    accept_pct = (accepted / max(total, 1)) * 100
    reject_pct = (rejected / max(total, 1)) * 100

    report = f"""# Data Quality Report

*Auto-generated on {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}*

## Executive Summary

This report summarizes the quality of the curated PDB protein-ligand dataset
produced by the pipeline. The dataset is intended as candidate input for
molecular dynamics simulation screening in a computational drug discovery context.

| Metric | Value |
|---|---|
| Total structures processed | {total} |
| Accepted | {accepted} ({accept_pct:.1f}%) |
| Rejected | {rejected} ({reject_pct:.1f}%) |

---

## Rejection Breakdown

{_rejection_breakdown(df_rejected)}

---

## Resolution Distribution (Accepted Structures)

{_resolution_stats(df_accepted)}

---

## Top Ligands (Accepted Structures)

{_top_ligands(df_accepted)}

---

## Organism Breakdown (Accepted Structures)

{_organism_breakdown(df_accepted)}

---

## Quality Score Distribution (Accepted Structures)

{_quality_score_stats(df_accepted)}

---

## Deduplication Summary (Accepted Structures)

{_dedup_stats(df_accepted)}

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
"""

    # Write report
    with open(output_path, "w") as f:
        f.write(report)

    logger.info(f"Data quality report written to {output_path}")
    return report
