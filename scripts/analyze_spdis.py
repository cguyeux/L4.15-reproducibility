#!/usr/bin/env python3
"""
L4.15 SPDI Marker Analysis — Phases 1-3
========================================
Phase 1: Build binary SPDI×Strain presence/absence matrix from BDD
Phase 2: Map subset-count clusters to Ward clades & ancestral nodes
Phase 3: Tiered classification of markers
"""

import os
import csv
import json
import sys
from pathlib import Path
from collections import Counter, defaultdict

# ── Paths ──────────────────────────────────────────────────────────────
BASE = Path(__file__).resolve().parent.parent  # repo root
# Note: BDD_DIR path must be adjusted to your local TBannotator installation
BDD_DIR = Path(os.environ.get("TBANNOTATOR_BDD", str(BASE.parent.parent.parent / "BDD" / "L4.15")))
RESULTS = BASE / "data"

# ── Phase 1: Build binary matrix ──────────────────────────────────────

def load_clade_assignments():
    """Load SRA → Clade mapping."""
    path = RESULTS / "clade_assignments.csv"
    mapping = {}
    with open(path, newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        for row in reader:
            sra = row['SRA'].strip()
            if sra:
                mapping[sra] = row['Clade'].strip()
    return mapping

def load_shared_variants():
    """Load the 501 SPDIs from shared_variants_exclusive.csv with gene + exclusivity."""
    path = RESULTS / "shared_variants_exclusive.csv"
    spdis = {}
    with open(path, newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        for row in reader:
            spdi = row['sequence'].strip()
            spdis[spdi] = {
                'gene': row.get('gene', '').strip(),
                'exclusivity': float(row.get('exclusivity', 0)),
            }
    return spdis

def load_bdd_spdis():
    """Load per-SRA SPDI lists from BDD."""
    sra_spdis = {}
    missing = []
    for sra_dir in sorted(BDD_DIR.iterdir()):
        if not sra_dir.is_dir():
            continue
        sra = sra_dir.name
        spdi_file = sra_dir / "NC_000962.3" / "spdi.txt"
        if spdi_file.exists():
            with open(spdi_file) as f:
                variants = set(line.strip() for line in f if line.strip())
            sra_spdis[sra] = variants
        else:
            missing.append(sra)
    return sra_spdis, missing

def build_presence_matrix(sra_spdis, target_spdis, clade_map):
    """
    Build a binary presence/absence matrix.
    Returns: {spdi: {sra: 0/1}}, ordered_sras, spdi_stats
    """
    # Only SRAs that are in both BDD and clade assignments
    ordered_sras = sorted(sra for sra in sra_spdis if sra in clade_map)
    
    matrix = {}
    spdi_stats = {}
    
    for spdi in target_spdis:
        row = {}
        present_sras = []
        for sra in ordered_sras:
            if spdi in sra_spdis[sra]:
                row[sra] = 1
                present_sras.append(sra)
            else:
                row[sra] = 0
        matrix[spdi] = row
        
        # Compute stats
        subset_count = len(present_sras)
        present_clades = Counter(clade_map[s] for s in present_sras)
        
        # Create a "signature": frozenset of SRAs carrying this SPDI
        signature = frozenset(present_sras)
        
        spdi_stats[spdi] = {
            'subset_count': subset_count,
            'total_sras': len(ordered_sras),
            'present_clades': dict(present_clades),
            'signature': signature,
            'gene': target_spdis[spdi]['gene'],
            'exclusivity': target_spdis[spdi]['exclusivity'],
        }
    
    return matrix, ordered_sras, spdi_stats


# ── Phase 2: Map clusters to clades ──────────────────────────────────

def analyze_signatures(spdi_stats, clade_map, ordered_sras):
    """
    Group SPDIs by identical strain signature.
    Map each signature to clades.
    """
    # Group by signature
    sig_groups = defaultdict(list)
    for spdi, stats in spdi_stats.items():
        sig_groups[stats['signature']].append(spdi)
    
    # Clade composition of each SRA
    clade_to_sras = defaultdict(set)
    for sra in ordered_sras:
        if sra in clade_map:
            clade_to_sras[clade_map[sra]].add(sra)
    
    # Analyze each signature
    sig_analysis = []
    for sig, spdis in sorted(sig_groups.items(), key=lambda x: -len(x[0])):
        n = len(sig)
        if n == 0:
            continue
        
        # Which clades are fully covered?
        clades_covered = {}
        for clade, members in sorted(clade_to_sras.items()):
            members_in_bdd = members & set(ordered_sras)
            if not members_in_bdd:
                continue
            overlap = sig & members_in_bdd
            coverage = len(overlap) / len(members_in_bdd)
            if coverage > 0:
                clades_covered[clade] = {
                    'overlap': len(overlap),
                    'total': len(members_in_bdd),
                    'coverage': round(coverage, 3),
                }
        
        # Determine type
        fully_covered_clades = [c for c, v in clades_covered.items() if v['coverage'] >= 0.95]
        partially_covered = [c for c, v in clades_covered.items() if 0 < v['coverage'] < 0.95]
        
        if n >= len(ordered_sras) - 3:
            sig_type = "lineage_core"
        elif len(fully_covered_clades) == 1 and not partially_covered:
            sig_type = f"clade_exclusive_{fully_covered_clades[0]}"
        elif len(fully_covered_clades) > 1 and not partially_covered:
            sig_type = f"ancestral_{''.join(sorted(fully_covered_clades))}"
        elif len(fully_covered_clades) >= 1:
            sig_type = f"near_exclusive_{''.join(sorted(fully_covered_clades))}"
        else:
            sig_type = "sub_clade_or_convergent"
        
        sig_analysis.append({
            'subset_count': n,
            'n_spdis': len(spdis),
            'spdis': spdis,
            'clades_covered': clades_covered,
            'fully_covered': fully_covered_clades,
            'partially_covered': partially_covered,
            'sig_type': sig_type,
            'example_spdi': spdis[0],
        })
    
    return sig_analysis, clade_to_sras


# ── Phase 3: Tiered classification ───────────────────────────────────

def classify_markers(spdi_stats, sig_analysis):
    """
    Assign each SPDI to a tier.
    """
    # Build signature→analysis lookup
    sig_to_analysis = {}
    for sa in sig_analysis:
        for spdi in sa['spdis']:
            sig_to_analysis[spdi] = sa
    
    classifications = {}
    for spdi, stats in spdi_stats.items():
        excl = stats['exclusivity']
        sc = stats['subset_count']
        total = stats['total_sras']
        sa = sig_to_analysis.get(spdi, {})
        sig_type = sa.get('sig_type', 'unknown')
        
        if excl == 1.0 and sc == total:
            tier = 1
            tier_name = "Core-exclusive"
        elif excl >= 0.95:
            tier = 2
            tier_name = "Near-core"
        elif excl >= 0.90 and sc >= total - 5:
            tier = 3
            tier_name = "High-confidence core"
        elif 'clade_exclusive' in sig_type:
            tier = 4
            tier_name = "Clade-defining"
        elif 'ancestral' in sig_type:
            tier = 5
            tier_name = "Ancestral node"
        elif 'sub_clade' in sig_type or sc < total * 0.5:
            tier = 6
            tier_name = "Sub-clade"
        else:
            tier = 7
            tier_name = "Convergent/Noisy"
        
        classifications[spdi] = {
            'tier': tier,
            'tier_name': tier_name,
            'sig_type': sig_type,
            **stats,
        }
    
    return classifications


# ── Output ────────────────────────────────────────────────────────────

def write_matrix_csv(matrix, ordered_sras, clade_map, spdi_stats, output_path):
    """Write the full binary matrix as CSV."""
    # Sort SPDIs by exclusivity (descending), then position
    spdis_sorted = sorted(matrix.keys(), 
                          key=lambda s: (-spdi_stats[s]['exclusivity'], s))
    
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f)
        header = ['SPDI', 'Gene', 'Exclusivity', 'Subset_count'] + \
                 [f"{sra}|{clade_map.get(sra, '?')}" for sra in ordered_sras]
        writer.writerow(header)
        for spdi in spdis_sorted:
            row = [spdi, 
                   spdi_stats[spdi]['gene'],
                   f"{spdi_stats[spdi]['exclusivity']:.4f}",
                   spdi_stats[spdi]['subset_count']]
            row += [matrix[spdi].get(sra, 0) for sra in ordered_sras]
            writer.writerow(row)
    print(f"  → Matrix written to {output_path} ({len(spdis_sorted)} SPDIs × {len(ordered_sras)} SRAs)")

def write_signature_report(sig_analysis, output_path):
    """Write signature analysis report."""
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Subset_count', 'N_SPDIs', 'Sig_type', 
                         'Fully_covered_clades', 'Partial_clades',
                         'Clade_details', 'Example_SPDI'])
        for sa in sig_analysis:
            clade_detail = "; ".join(
                f"{c}: {v['overlap']}/{v['total']} ({v['coverage']:.0%})"
                for c, v in sorted(sa['clades_covered'].items())
            )
            writer.writerow([
                sa['subset_count'],
                sa['n_spdis'],
                sa['sig_type'],
                ','.join(sa['fully_covered']),
                ','.join(sa['partially_covered']),
                clade_detail,
                sa['example_spdi'],
            ])
    print(f"  → Signature report written to {output_path}")

def write_classified_markers(classifications, output_path):
    """Write Supplementary Table S3."""
    with open(output_path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['SPDI', 'Gene', 'Exclusivity', 'Subset_count',
                         'Tier', 'Tier_name', 'Sig_type',
                         'Clades_carrying'])
        for spdi in sorted(classifications.keys(), 
                          key=lambda s: (classifications[s]['tier'], s)):
            c = classifications[spdi]
            clades_str = "; ".join(
                f"{k}:{v}" for k, v in sorted(c['present_clades'].items())
            )
            writer.writerow([
                spdi, c['gene'], f"{c['exclusivity']:.4f}",
                c['subset_count'], c['tier'], c['tier_name'],
                c['sig_type'], clades_str
            ])
    print(f"  → Classified markers written to {output_path}")


# ── Main ──────────────────────────────────────────────────────────────

def main():
    print("=" * 70)
    print("L4.15 SPDI Marker Analysis — Phases 1-3")
    print("=" * 70)
    
    # Load data
    print("\n[1/6] Loading clade assignments...")
    clade_map = load_clade_assignments()
    print(f"  → {len(clade_map)} strains with clade assignments")
    clade_counts = Counter(clade_map.values())
    for c in sorted(clade_counts):
        print(f"     Clade {c}: {clade_counts[c]} strains")
    
    print("\n[2/6] Loading shared variant catalog...")
    target_spdis = load_shared_variants()
    print(f"  → {len(target_spdis)} target SPDIs loaded")
    
    print("\n[3/6] Loading per-SRA SPDIs from BDD...")
    sra_spdis, missing = load_bdd_spdis()
    print(f"  → {len(sra_spdis)} SRAs loaded from BDD")
    if missing:
        print(f"  ⚠ Missing spdi.txt for: {missing}")
    
    # Check which strains from clade_assignments are missing from BDD
    missing_from_bdd = set(clade_map.keys()) - set(sra_spdis.keys())
    if missing_from_bdd:
        print(f"  ⚠ {len(missing_from_bdd)} SRAs in clade_assignments but not in BDD: {sorted(missing_from_bdd)}")
    
    # Phase 1: Build matrix
    print("\n[4/6] Building presence/absence matrix...")
    matrix, ordered_sras, spdi_stats = build_presence_matrix(
        sra_spdis, target_spdis, clade_map)
    print(f"  → Matrix: {len(target_spdis)} SPDIs × {len(ordered_sras)} SRAs")
    
    # Phase 2: Signature analysis
    print("\n[5/6] Analyzing strain signatures...")
    sig_analysis, clade_to_sras = analyze_signatures(
        spdi_stats, clade_map, ordered_sras)
    print(f"  → {len(sig_analysis)} unique signatures found")
    
    print("\n  Key signatures (subset count → type):")
    for sa in sig_analysis[:25]:
        print(f"    n={sa['subset_count']:3d}  ({sa['n_spdis']:3d} SPDIs)  {sa['sig_type']}")
    
    # Phase 3: Classification
    print("\n[6/6] Classifying markers into tiers...")
    classifications = classify_markers(spdi_stats, sig_analysis)
    tier_counts = Counter(c['tier'] for c in classifications.values())
    for t in sorted(tier_counts):
        name = [c for c in classifications.values() if c['tier'] == t][0]['tier_name']
        print(f"    Tier {t} ({name}): {tier_counts[t]} SPDIs")
    
    # Output
    print("\n" + "=" * 70)
    print("Writing output files...")
    
    write_matrix_csv(matrix, ordered_sras, clade_map, spdi_stats,
                     RESULTS / "spdi_matrix.csv")
    
    write_signature_report(sig_analysis, 
                           RESULTS / "signature_analysis.csv")
    
    write_classified_markers(classifications,
                             RESULTS / "supplementary_table_S3.csv")
    
    # Summary stats for the article
    print("\n" + "=" * 70)
    print("SUMMARY FOR MANUSCRIPT")
    print("=" * 70)
    
    # Clade sizes in BDD
    print("\nClade sizes (BDD-available strains):")
    for clade, sras in sorted(clade_to_sras.items()):
        avail = sras & set(ordered_sras)
        print(f"  Clade {clade}: {len(avail)} strains in analysis")
    
    # The subset=43 block
    for sa in sig_analysis:
        if sa['subset_count'] in [43, 44, 42]:
            print(f"\n>>> Block subset={sa['subset_count']} ({sa['n_spdis']} SPDIs):")
            print(f"    Type: {sa['sig_type']}")
            print(f"    Fully covered clades: {sa['fully_covered']}")
            print(f"    Clade details: ")
            for c, v in sorted(sa['clades_covered'].items()):
                print(f"      {c}: {v['overlap']}/{v['total']} ({v['coverage']:.0%})")
    
    print("\nDone!")

if __name__ == '__main__':
    main()
