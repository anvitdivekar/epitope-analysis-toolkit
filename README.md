# Epitope Analysis Toolkit

A reusable Python toolkit for analyzing protein structures and identifying high-quality epitope targets for computational binder design.

## What It Does

Given an AlphaFold (or experimental) PDB file, this toolkit:

1. **Inspects** the structure — chain info, residue ranges, gaps, pLDDT confidence stats
2. **Scores** epitope candidates — ranks them by confidence, secondary structure, surface exposure, and size
3. **Generates PyMOL scripts** — ready-to-run `.pml` files for visualizing any epitope

## Installation

```bash
pip install biopython
# PyMOL required for visualization (https://pymol.org)
```

## Usage

### Inspect a PDB File

```bash
python epitope_analysis_toolkit.py inspect --pdb your_protein.pdb --chain A
```

```json
{
  "pdb_file": "AF-Q9ULI3-F1-model_v4.pdb",
  "chain": "A",
  "total_residues": 1381,
  "residue_range": "1-1381",
  "continuous": true,
  "avg_plddt": 42.3,
  "high_confidence_residues": 23
}
```

### Score Epitope Candidates

Create `epitopes.txt` (one candidate per line):

```text
# start end
1189 1203
1253 1272
1039 1050
1119 1132
```

```bash
python epitope_analysis_toolkit.py score --pdb your_protein.pdb --candidates epitopes.txt
```

```
1. 1253-1272   | Score 0.88 ★★★★★ | pLDDT  85.3 | Helix 100.0%
2. 1189-1203   | Score 0.86 ★★★★★ | pLDDT  86.1 | Helix 100.0%
3. 1039-1050   | Score 0.81 ★★★★☆ | pLDDT  89.5 | Helix  83.3%
```

Add `--json` for machine-readable output.

### Generate PyMOL Visualization Script

```bash
python epitope_analysis_toolkit.py pymol --pdb your_protein.pdb --epitope 1253 1272 --output ep_1253.pml
```

Then in PyMOL:
```
pymol your_protein.pdb
@ep_1253.pml
```

## Scoring Criteria

Each epitope is scored 0.0–1.0 based on four weighted factors:

| Factor | Weight | Description |
|--------|--------|-------------|
| pLDDT confidence | 40% | B-factor encodes AlphaFold confidence (50–100) |
| Secondary structure | 25% | Helix/sheet = rigid; coil = flexible |
| Surface exposure | 25% | Fewer neighbors = more accessible |
| Size | 10% | 10–25 AA is good; 20 AA is ideal |

**Interpretation:**
- `0.85–1.00` ★★★★★ — Primary target
- `0.75–0.85` ★★★★☆ — Secondary target
- `0.65–0.75` ★★★☆☆ — Backup
- `<0.65` ★★☆☆☆ — Avoid if possible

## Files

| File | Description |
|------|-------------|
| `epitope_analysis_toolkit.py` | Main script — inspect, score, pymol subcommands |
| `pymol_commands.md` | Full PyMOL command reference for epitope visualization |
| `workflow.md` | Step-by-step guide from PDB inspection to epitope selection |

## Workflow

```
Inspect PDB → Score candidates → Visualize in PyMOL → Select top epitopes → RFdiffusion
```

See `workflow.md` for the complete guide.

## Requirements

- Python 3.8+
- biopython
- PyMOL (for visualization only)

## Next Steps After Epitope Selection

- **RFdiffusion** — backbone binder design
- **ProteinMPNN** — sequence design
- **AlphaFold-Multimer** — binding validation

## License

MIT
