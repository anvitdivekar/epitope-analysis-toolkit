# PyMOL Commands for Epitope Visualization

Complete reference for visualizing protein structures and epitope candidates in PyMOL. All commands work in both GUI and command-line modes.

---

## Quick Start

### Color by pLDDT Confidence (AlphaFold B-factor)

```pymol
# Blue/cyan = high confidence (good epitopes)
# Red/yellow = low confidence (avoid)
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90
```

### Highlight a Single Epitope

```pymol
select epitope, resi 1189-1203
color red, epitope
show cartoon, epitope
zoom epitope
```

---

## Comprehensive Epitope Visualization

### For Multiple Candidates

Use this script to visualize several epitope candidates at once. Create a file named `epitope_vis.pml`:

```pymol
# EPITOPE VISUALIZATION - MULTIPLE CANDIDATES
# Load PDB first: open my_protein.pdb in PyMOL
# Then run: @epitope_vis.pml

# Color entire structure by pLDDT
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90

# Show full protein as cartoon (gray)
show cartoon, all
color gray, all

# Highlight individual epitopes with different colors
select ep1, resi 1189-1203
color red, ep1
show cartoon, ep1

select ep2, resi 1253-1272
color orange, ep2
show cartoon, ep2

select ep3, resi 1039-1050
color yellow, ep3
show cartoon, ep3

select ep4, resi 1119-1132
color green, ep4
show cartoon, ep4

select ep5, resi 1055-1064
color cyan, ep5
show cartoon, ep5

# Zoom to first epitope
zoom ep1
```

---

## Individual Epitope Scripts

### Template: Epitope 1189-1203

```pymol
# EPITOPE 1189-1203 VISUALIZATION

# Color by pLDDT
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90

# Highlight epitope
select epitope_1189_1203, resi 1189-1203
color red, epitope_1189_1203
show cartoon, epitope_1189_1203
show sticks, epitope_1189_1203

# Color rest gray
color gray, not epitope_1189_1203

# Zoom
zoom epitope_1189_1203

# Show info
print "Epitope 1189-1203 highlighted in red"
```

### Template: Epitope 1253-1272

```pymol
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90
select epitope_1253_1272, resi 1253-1272
color orange, epitope_1253_1272
show cartoon, epitope_1253_1272
show sticks, epitope_1253_1272
color gray, not epitope_1253_1272
zoom epitope_1253_1272
```

### Template: Epitope 1039-1050

```pymol
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90
select epitope_1039_1050, resi 1039-1050
color yellow, epitope_1039_1050
show cartoon, epitope_1039_1050
show sticks, epitope_1039_1050
color gray, not epitope_1039_1050
zoom epitope_1039_1050
```

---

## Advanced Visualization

### Show Secondary Structure of Epitope Only

```pymol
# Highlight α-helix epitopes
select helix_epitope, resi 1189-1203
show cartoon, helix_epitope
dss helix_epitope  # Force DSSP prediction
color_h helix_epitope  # Color by secondary structure
```

### Surface Accessibility Analysis

```pymol
# Show solvent-accessible surface
select epitope, resi 1189-1203
show surface, epitope
set transparency, 0.5, epitope
color red, epitope
```

### Backbone + Side Chain View

```pymol
select epitope, resi 1189-1203

# Show backbone
show cartoon, epitope
color red, epitope

# Show side chains
show sticks, epitope and (not h.)

# Size sticks appropriately
set stick_radius, 0.15, epitope
```

---

## Color Schemes for Multiple Epitopes

### Distinct Colors (5 epitopes)

```pymol
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90

select ep1, resi 1189-1203
color red, ep1

select ep2, resi 1253-1272
color yellow, ep2

select ep3, resi 1039-1050
color green, ep3

select ep4, resi 1119-1132
color cyan, ep4

select ep5, resi 1055-1064
color blue, ep5

show cartoon, ep1 ep2 ep3 ep4 ep5
color gray, not (ep1 or ep2 or ep3 or ep4 or ep5)
```

### Gradient by Score (use pLDDT as proxy)

```pymol
# Automatically color by B-factor (which encodes pLDDT)
# Red (low pLDDT) = low score, Blue (high pLDDT) = high score
spectrum b, red_yellow_green_cyan_blue, minimum=70, maximum=90
```

---

## Running PyMOL Scripts from Command Line

### Option 1: Interactive Mode
```bash
pymol my_protein.pdb epitope_vis.pml
```

### Option 2: Batch Mode (no GUI)
```bash
pymol -c -r epitope_vis.pml
```

### Option 3: Run Script After Opening File
```bash
pymol
# In PyMOL:
@epitope_vis.pml
```

---

## Useful PyMOL Commands Reference

### Selection Syntax

```pymol
# Select by residue range
select epitope, resi 1189-1203

# Select by residue name
select cysteines, resn CYS

# Select by chain
select chain_a, chain A

# Combine selections
select target, (resi 1189-1203) and (chain A)

# Exclude regions
select other, not epitope
```

### Coloring

```pymol
# Color by property
color red, epitope
color_h epitope  # Color by secondary structure
spectrum b, tv_red_yellow_green_cyan_marine  # Color by B-factor (pLDDT)
```

### Showing/Hiding

```pymol
show cartoon, epitope   # Cartoon/ribbon representation
show sticks, epitope    # Stick representation
show surface, epitope   # Surface representation
show lines, epitope     # Line representation

hide everything, not epitope  # Hide everything except epitope
```

### Visualization

```pymol
zoom epitope              # Center and zoom to selection
orient epitope            # Orient view to selection
bg_color white            # White background
bg_color black            # Black background

set transparency, 0.5, epitope  # Semi-transparent
set stick_radius, 0.2, epitope  # Stick thickness
```

---

## Generate Visualizations Programmatically

### Python in PyMOL

```python
# Save image
from pymol import cmd

cmd.load("my_protein.pdb")
cmd.select("epitope", "resi 1189-1203")
cmd.color("red", "epitope")
cmd.spectrum("b", "tv_red_yellow_green_cyan_marine", minimum=50, maximum=90)
cmd.zoom("epitope")
cmd.png("epitope_visualization.png", width=1200, height=900, dpi=150)
```

---

## Example Workflow

### Step 1: Open Structure
```pymol
open my_protein.pdb
```

### Step 2: Color by Confidence
```pymol
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90
```

### Step 3: Highlight Epitope
```pymol
select epitope, resi 1189-1203
color red, epitope
show cartoon, epitope
```

### Step 4: View Quality
```pymol
zoom epitope
set transparency, 0.3  # See surrounding protein
```

### Step 5: Save Image
```pymol
png epitope_1189_1203.png, 1200, 900, dpi=150
```

---

## Troubleshooting

### pLDDT color scale not showing correctly
```pymol
# Make sure B-factors contain pLDDT scores (50-100 range)
# If values are in wrong range, adjust:
spectrum b, tv_red_yellow_green_cyan_marine, minimum=40, maximum=95
```

### Epitope not visible
```pymol
# Check residue numbering
select test, resi 1189
# If nothing selected, residues may be numbered differently
# Use: structure alignment or check with PyMOL's measurement tool
```

### Script not running
```pymol
# Ensure script path is correct
# Try full path: @/path/to/epitope_vis.pml
# Check syntax: no spaces in selection names
```

---

## Batch Processing Multiple Structures

```pymol
# Process all PDB files in a directory
for file in *.pdb:
    do_process_file(file)

def do_process_file(filename):
    cmd.load(filename)
    cmd.spectrum("b", "tv_red_yellow_green_cyan_marine", minimum=50, maximum=90)
    cmd.select("epitope", "resi 1189-1203")
    cmd.color("red", "epitope")
    cmd.png(f"{filename}_epitope.png", 1200, 900)
    cmd.delete("all")
```

---

## Related Resources

- PyMOL Scripting Guide: https://pymol.org/tutorials/scripting/
- Color Schemes: https://pymol.org/dokuwiki/doku.php?id=color_schemes
- Selection Algebra: https://pymol.org/tutorials/basic/selections/
