#!/usr/bin/env python3
"""
Epitope Analysis Toolkit
========================
Complete reusable toolkit for analyzing protein structures and identifying
high-quality epitope targets for binder design.

This script provides:
1. PDB structure inspection (chains, residue ranges, gaps, quality)
2. Epitope candidate scoring (pLDDT, secondary structure, exposure, size)
3. Visualization commands for PyMOL
4. Batch epitope analysis

Usage:
    # Inspect a PDB file
    python epitope_analysis_toolkit.py inspect --pdb input.pdb

    # Score epitope candidates
    python epitope_analysis_toolkit.py score --pdb input.pdb --candidates epitopes.txt

    # Generate PyMOL visualization
    python epitope_analysis_toolkit.py pymol --pdb input.pdb --epitope 1189 1203
"""

import argparse
import json
from pathlib import Path
from Bio.PDB import PDBParser, PPBuilder
from collections import defaultdict


class ProteinAnalyzer:
    """Comprehensive protein structure analyzer."""

    def __init__(self, pdb_file, chain_id='A'):
        self.pdb_file = pdb_file
        self.chain_id = chain_id

        parser = PDBParser(QUIET=True)
        self.structure = parser.get_structure('protein', pdb_file)
        self.model = self.structure[0]
        self.chain = self.model[chain_id]

    def inspect_structure(self):
        """Return basic structure information."""
        residues = list(self.chain)
        res_ids = [r.get_id()[1] for r in residues]

        gaps = []
        for i in range(len(res_ids) - 1):
            if res_ids[i+1] - res_ids[i] != 1:
                gaps.append((res_ids[i], res_ids[i+1]))

        return {
            'pdb_file': str(self.pdb_file),
            'chain': self.chain_id,
            'total_residues': len(residues),
            'residue_range': f'{res_ids[0]}-{res_ids[-1]}',
            'num_gaps': len(gaps),
            'gaps': gaps,
            'continuous': len(gaps) == 0,
        }

    def get_plddt_stats(self):
        """Extract pLDDT confidence scores from B-factor."""
        plddt = {}
        for residue in self.chain:
            res_id = residue.get_id()[1]
            b_factors = [atom.get_bfactor() for atom in residue]
            if b_factors:
                plddt[res_id] = sum(b_factors) / len(b_factors)

        values = list(plddt.values())
        return {
            'avg_plddt': round(sum(values) / len(values), 1),
            'min_plddt': round(min(values), 1),
            'max_plddt': round(max(values), 1),
            'high_confidence_residues': sum(1 for v in values if v > 75),
            'high_confidence_pct': round(100 * sum(1 for v in values if v > 75) / len(values), 1),
        }

    def get_secondary_structure(self):
        """Predict secondary structure using phi/psi angles."""
        ss_map = {}
        ppb = PPBuilder()

        for pp in ppb.build_peptides(self.chain):
            phi_psi = pp.get_phi_psi_list()
            for res, angles in zip(pp, phi_psi):
                res_id = res.get_id()[1]
                phi, psi = angles

                if phi is None or psi is None:
                    ss_map[res_id] = 'C'
                else:
                    phi_deg = abs(phi * 180 / 3.14159)
                    psi_deg = abs(psi * 180 / 3.14159)

                    if 50 < phi_deg < 100 and 30 < psi_deg < 70:
                        ss_map[res_id] = 'H'
                    elif 90 < phi_deg < 180 and 90 < psi_deg < 180:
                        ss_map[res_id] = 'E'
                    else:
                        ss_map[res_id] = 'C'

        return ss_map

    def count_neighbors(self, distance_cutoff=12.0):
        """Compute exposure by neighbor density."""
        residues = list(self.chain)
        coords = []
        res_ids = []

        for residue in residues:
            if residue.has_id('CA'):
                coords.append(residue['CA'].get_coord())
                res_ids.append(residue.get_id()[1])

        neighbor_counts = {}
        for i, res_id in enumerate(res_ids):
            count = 0
            for j in range(len(res_ids)):
                if i != j:
                    dist = sum((coords[i][k] - coords[j][k])**2 for k in range(3))**0.5
                    if dist < distance_cutoff:
                        count += 1
            neighbor_counts[res_id] = count

        return neighbor_counts

    def score_epitope(self, start, end):
        """Score a single epitope candidate."""
        plddt = {r.get_id()[1]: sum(a.get_bfactor()
                 for a in r) / len(list(r))
                 for r in self.chain if len(list(r)) > 0}
        ss = self.get_secondary_structure()
        neighbors = self.count_neighbors()

        epitope_res = list(range(start, end + 1))

        epitope_plddt = [plddt.get(res, 50) for res in epitope_res if res in plddt]
        plddt_avg = sum(epitope_plddt) / len(epitope_plddt) if epitope_plddt else 0
        plddt_min = min(epitope_plddt) if epitope_plddt else 0

        ss_comp = defaultdict(int)
        for res in epitope_res:
            ss_comp[ss.get(res, 'C')] += 1
        ss_pct = {k: v / len(epitope_res) for k, v in ss_comp.items()}

        epitope_neighbors = [neighbors.get(res, 0) for res in epitope_res if res in neighbors]
        avg_neighbors = sum(epitope_neighbors) / len(epitope_neighbors) if epitope_neighbors else 0

        length = len(epitope_res)
        size_score = 1.0 if length == 20 else (0.9 if 10 <= length <= 25 else 0.5 if length > 30 else 0.7)

        helix_pct = ss_pct.get('H', 0)
        ss_score = helix_pct if helix_pct > 0.5 else (0.5 + ss_pct.get('E', 0) * 0.5)

        conf_score = min(1.0, plddt_avg / 85.0)
        exposure_score = max(0.2, 1.0 - (avg_neighbors / 20.0))
        overall = conf_score * 0.4 + ss_score * 0.25 + exposure_score * 0.25 + size_score * 0.1

        return {
            'epitope': f'{start}-{end}',
            'length': length,
            'plddt_avg': round(plddt_avg, 1),
            'plddt_min': round(plddt_min, 1),
            'helix_pct': round(helix_pct * 100, 1),
            'exposure_score': round(exposure_score, 2),
            'overall_score': round(overall, 2),
        }


def generate_pymol_script(epitope_start, epitope_end, output_file='epitope.pml'):
    """Generate PyMOL script to visualize epitope."""
    script = f"""# PyMOL script to visualize epitope {epitope_start}-{epitope_end}

# Color by pLDDT confidence
spectrum b, tv_red_yellow_green_cyan_marine, minimum=50, maximum=90

# Highlight epitope
select epitope, resi {epitope_start}-{epitope_end}
color red, epitope
show cartoon, epitope

# Show the rest
show cartoon, all
color gray, not epitope

# Center on epitope
zoom epitope
"""

    with open(output_file, 'w') as f:
        f.write(script)

    return output_file


def main():
    parser = argparse.ArgumentParser(
        description='Epitope Analysis Toolkit - Complete reusable toolkit for identifying binder targets'
    )
    subparsers = parser.add_subparsers(dest='command', help='Commands')

    inspect_parser = subparsers.add_parser('inspect', help='Inspect PDB structure')
    inspect_parser.add_argument('--pdb', required=True, help='PDB file')
    inspect_parser.add_argument('--chain', default='A', help='Chain ID')

    score_parser = subparsers.add_parser('score', help='Score epitope candidates')
    score_parser.add_argument('--pdb', required=True, help='PDB file')
    score_parser.add_argument('--candidates', required=True, help='Candidates file (start end per line)')
    score_parser.add_argument('--chain', default='A', help='Chain ID')
    score_parser.add_argument('--json', action='store_true', help='JSON output')

    pymol_parser = subparsers.add_parser('pymol', help='Generate PyMOL script')
    pymol_parser.add_argument('--pdb', required=True, help='PDB file')
    pymol_parser.add_argument('--epitope', nargs=2, type=int, required=True, help='Epitope start end')
    pymol_parser.add_argument('--output', default='epitope.pml', help='Output script')

    args = parser.parse_args()

    if args.command == 'inspect':
        analyzer = ProteinAnalyzer(args.pdb, args.chain)
        info = analyzer.inspect_structure()
        stats = analyzer.get_plddt_stats()
        print(json.dumps({**info, **stats}, indent=2))

    elif args.command == 'score':
        analyzer = ProteinAnalyzer(args.pdb, args.chain)
        candidates = []
        with open(args.candidates) as f:
            for line in f:
                if line.strip() and not line.startswith('#'):
                    start, end = map(int, line.split())
                    candidates.append((start, end))

        scores = sorted([analyzer.score_epitope(s, e) for s, e in candidates],
                       key=lambda x: x['overall_score'], reverse=True)

        if args.json:
            print(json.dumps(scores, indent=2))
        else:
            for i, score in enumerate(scores, 1):
                stars = int(score['overall_score'] * 5)
                print(f"{i}. {score['epitope']:12s} | Score {score['overall_score']:.2f} {'★'*stars}{'☆'*(5-stars)} | "
                      f"pLDDT {score['plddt_avg']:5.1f} | Helix {score['helix_pct']:5.1f}%")

    elif args.command == 'pymol':
        script_file = generate_pymol_script(args.epitope[0], args.epitope[1], args.output)
        print(f"Generated: {script_file}")

    else:
        parser.print_help()


if __name__ == '__main__':
    main()
