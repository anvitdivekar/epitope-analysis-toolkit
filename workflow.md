# Epitope Analysis Workflow Guide
## Design Binder Targets Using AlphaFold Structures

**Goal:** Identify high-quality epitope targets on a protein for computational binder design.

This guide is reusable for any protein structure and epitope selection task.

---

## Overview: 3-Step Process

```
Step 1: Inspect Your PDB File
         ↓
Step 2: Score Epitope Candidates
         ↓
Step 3: Visualize & Validate in PyMOL
```

**Time Required:** 10-15 minutes per protein

---

## Prerequisites

### Software
```bash
pip install biopython
# PyMOL (GUI for visualization)
```

### Input Files
- **PDB file** (AlphaFold or experimental structure)
  - Should contain B-factors with pLDDT confidence scores
  - Example: `AF-Q9ULI3-F1-model_v4.pdb`

- **Candidate epitopes** (text file, one per line)
  - Format: `start_residue end_residue`
  - Example: `epitopes.txt`

---

## STEP 1: Inspect Your PDB File

### What to Check
- Does the file exist?
- Is it valid PDB format?
- Which chain are we analyzing?
- What residue range does it cover?
- Are there gaps in the sequence?

### Run Inspection

```bash
python epitope_analysis_toolkit.py inspect --pdb your_protein.pdb --chain A
```

### Example Output
```json
{
  "pdb_file": "AF-Q9ULI3-F1-model_v4.pdb",
  "chain": "A",
  "total_residues": 1381,
  "residue_range": "1-1381",
  "num_gaps": 0,
  "continuous": true,
  "avg_plddt": 42.3,
  "high_confidence_residues": 23,
  "high_confidence_pct": 1.7
}
```

### What to Look For
✅ **Good Signs:**
- `continuous: true` (no gaps in sequence)
- `high_confidence_residues > 0` (some high-confidence regions)

⚠️ **Warning Signs:**
- `num_gaps > 0` (sequence has missing residues - may affect design)
- `avg_plddt < 40` (very low confidence overall - use highest-confidence regions only)

---

## STEP 2: Create Candidate Epitope List

### Where to Get Candidates?

**Option A: Use a previous screening** (e.g., from literature or prior work)

**Option B: Identify candidates based on criteria:**
- **High pLDDT:** >75 confidence
- **Rigid structure:** α-helix or β-sheet (not loop)
- **Surface exposed:** accessible to binders
- **Right size:** 15-25 amino acids (20 ideal)

**Option C: Use a prediction tool**
- EpitopeViz, BepiPred, IEDB epitope server

### Create epitopes.txt

```text
# Candidate epitopes (start end)
# Format: residue_start residue_end

1189 1203
1253 1272
1039 1050
1119 1132
1055 1064
1223 1232
```

**Tips:**
- One epitope per line
- Lines starting with `#` are ignored
- Order doesn't matter (we'll rank them)
- Include 5-10 candidates to compare

---

## STEP 3: Score Your Candidates

### What Gets Scored?
Each epitope is scored on four factors:

| Factor | Weight | What It Means |
|--------|--------|---------------|
| **Confidence (pLDDT)** | 40% | How reliable is the structure? (50-100) |
| **Secondary Structure** | 25% | Is it rigid (helix/sheet) or flexible (coil)? |
| **Surface Exposure** | 25% | Is it accessible to binders? |
| **Size** | 10% | Is it the right length? (10-25 AA good, 20 ideal) |

**Combined Score:** 0.0-1.0 (higher = better)

### Run Scoring

```bash
python epitope_analysis_toolkit.py score --pdb your_protein.pdb --candidates epitopes.txt
```

### Example Output

```
1. 1253-1272   | Score 0.88 ★★★★★ | pLDDT  85.3 | Helix 100.0%
2. 1189-1203   | Score 0.86 ★★★★★ | pLDDT  86.1 | Helix 100.0%
3. 1039-1050   | Score 0.81 ★★★★☆ | pLDDT  89.5 | Helix  83.3%
```

### Interpreting Results

| Score | Rating | Recommendation |
|-------|--------|----------------|
| 0.85–1.00 | ★★★★★ Excellent | Primary target |
| 0.75–0.85 | ★★★★☆ Very Good | Secondary target |
| 0.65–0.75 | ★★★☆☆ Acceptable | Backup option |
| <0.65     | ★★☆☆☆ Risky      | Avoid if possible |

---

## STEP 4: Visual Validation in PyMOL

### Open PyMOL
```bash
pymol your_protein.pdb
```

### Generate a Visualization Script
```bash
python epitope_analysis_toolkit.py pymol --pdb your_protein.pdb --epitope 1253 1272 --output ep_1253_1272.pml
```

### Load in PyMOL
```pymol
@ep_1253_1272.pml
```

### Visual Checklist

✅ **Epitope should:**
- [ ] Be sticking out from the protein (accessible)
- [ ] Have blue/cyan coloring (high pLDDT)
- [ ] Show rigid helical or sheet structure
- [ ] Not be at a terminus
- [ ] Be roughly the size you expect

❌ **Avoid if:**
- [ ] Red/yellow coloring (low pLDDT)
- [ ] Buried inside protein
- [ ] Mostly coil/loop structure
- [ ] Too small (<10 AA) or too large (>30 AA)

---

## STEP 5: Make Your Selection

### Decision Matrix

| Rank | Epitope | Score | Note | Use? |
|------|---------|-------|------|------|
| 1 | 1253-1272 | 0.88 | Perfect: helix, exposed, ideal size | ✅ PRIMARY |
| 2 | 1189-1203 | 0.86 | Perfect: helix, exposed, good size | ✅ PRIMARY |
| 3 | 1039-1050 | 0.81 | Good: helix, well-exposed, short | ✅ SECONDARY |
| 4 | 1119-1132 | 0.79 | Good: helix, good size | ⚠️ BACKUP |

**For binder design:**
- Use top 1-2 epitopes as primary targets
- Keep top 3-4 as backups if primary fails
- Ignore lower-scoring candidates

---

## STEP 6: Document Your Decisions

```markdown
# Epitope Selection Report

**Protein:** HEG1 (Homo sapiens, UniProt Q9ULI3)
**PDB File:** AF-Q9ULI3-F1-model_v4.pdb
**Analysis Date:** June 2026

## Selected Epitopes

### Primary Target
- **Epitope:** 1253-1272 | **Length:** 20 AA | **pLDDT:** 85.3 | **Score:** 0.88 ★★★★★
- **Rationale:** Highest overall score, ideal properties for binder design

### Secondary Target
- **Epitope:** 1189-1203 | **Length:** 15 AA | **pLDDT:** 86.1 | **Score:** 0.86 ★★★★★
- **Rationale:** Near-tie with primary, viable alternative

## Next Steps
Ready for RFdiffusion binder design using epitopes 1253-1272 and 1189-1203.
```

---

## Example: Complete Workflow

```bash
# Step 1: Inspect
python epitope_analysis_toolkit.py inspect --pdb AF-Q9ULI3-F1-model_v4.pdb

# Step 2: Score
python epitope_analysis_toolkit.py score --pdb AF-Q9ULI3-F1-model_v4.pdb --candidates epitopes.txt

# Step 3: Generate visualization script
python epitope_analysis_toolkit.py pymol --pdb AF-Q9ULI3-F1-model_v4.pdb --epitope 1253 1272 --output ep_1253_1272.pml

# Step 4: Open in PyMOL
pymol AF-Q9ULI3-F1-model_v4.pdb
# In PyMOL: @ep_1253_1272.pml
```

---

## Common Questions

**Q: What if no epitope scores above 0.80?**
Use highest-scoring candidate anyway, or try an experimental structure if one is available. Low overall pLDDT is a protein-level property, not a blocker.

**Q: Can I use partial helix epitopes?**
Yes, but they score lower. Mixed helix/sheet (>50% structured) is acceptable.

**Q: What about terminus epitopes?**
Avoid if possible — termini are often flexible. Validate extra carefully in PyMOL if no alternative.

**Q: How many epitopes should I design?**
Start with top 1-2 targets, keep 3-4 backups.

---

## Next Steps: RFdiffusion Binder Design

Once you've selected epitopes, use them for:
- **RFdiffusion** (backbone design)
- **ProteinMPNN** (sequence design)
- **AlphaFold-Multimer** (validation)

---

## Troubleshooting

### Score script crashes
```bash
pip install biopython
python -c "from Bio.PDB import PDBParser; p = PDBParser(); s = p.get_structure('test', 'file.pdb'); print('OK')"
```

### Epitope doesn't appear in PyMOL
```pymol
# Check residue numbering matches PDB (not UniProt)
select test, resi 1253
```

### pLDDT color scale off
```pymol
spectrum b, tv_red_yellow_green_cyan_marine, minimum=40, maximum=95
```

---

## References

- AlphaFold: https://alphafold.ebi.ac.uk/
- PyMOL Scripting: https://pymol.org/tutorials/
- PDB Format: https://www.wwpdb.org/documentation/file-format

---

**Last Updated:** June 2026 | Python 3.8+ | License: MIT
