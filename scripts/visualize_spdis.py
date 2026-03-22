#!/usr/bin/env python3
"""
L4.15 SPDI Marker Analysis — Phase 6: Visualizations
=====================================================
1. Tiered heatmap of binary SPDI matrix
2. Clade markers barplot
3. Phylogenetic structure summary diagram
"""

import csv
import sys
from pathlib import Path
from collections import Counter, defaultdict

try:
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.colors import ListedColormap
    import matplotlib.gridspec as gridspec
except ImportError:
    print("ERROR: matplotlib and numpy are required.")
    print("  pip install matplotlib numpy")
    sys.exit(1)

RESULTS = Path(__file__).resolve().parent.parent / "data"

# ── Color schemes ─────────────────────────────────────────────────────

CLADE_COLORS = {
    'A': '#e41a1c',  # red
    'B': '#377eb8',  # blue
    'C': '#4daf4a',  # green
    'D': '#984ea3',  # purple
    'E': '#ff7f00',  # orange
    'F': '#a65628',  # brown
    'G': '#f781bf',  # pink
    'H': '#999999',  # grey
}

TIER_COLORS = {
    1: '#1b9e77',
    2: '#d95f02',
    3: '#7570b3',
    4: '#e7298a',
    5: '#66a61e',
    6: '#e6ab02',
    7: '#a6761d',
}

TIER_NAMES = {
    1: 'Core-exclusive',
    2: 'Near-core',
    3: 'High-conf. core',
    4: 'Clade-defining',
    5: 'Ancestral node',
    6: 'Sub-clade',
    7: 'Convergent',
}


# ── Data loading ──────────────────────────────────────────────────────

def load_data():
    """Load matrix, classifications, and clade assignments."""
    # Clade assignments
    clade_map = {}
    with open(RESULTS / "clade_assignments.csv", newline='', encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            sra = row['SRA'].strip()
            if sra:
                clade_map[sra] = row['Clade'].strip()
    
    # Classified markers (S3)
    markers = {}
    with open(RESULTS / "supplementary_table_S3.csv", newline='', encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            markers[row['SPDI']] = {
                'gene': row['Gene'],
                'exclusivity': float(row['Exclusivity']),
                'subset_count': int(row['Subset_count']),
                'tier': int(row['Tier']),
                'tier_name': row['Tier_name'],
                'sig_type': row['Sig_type'],
                'clades': row['Clades_carrying'],
            }
    
    # Full matrix
    matrix_data = {}
    sra_order = []
    with open(RESULTS / "spdi_matrix.csv", newline='', encoding='utf-8-sig') as f:
        reader = csv.reader(f)
        header = next(reader)
        # Header: SPDI, Gene, Exclusivity, Subset_count, SRA1|Clade, SRA2|Clade, ...
        sra_cols = header[4:]
        sra_order = [col.split('|')[0] for col in sra_cols]
        
        for row_data in reader:
            spdi = row_data[0]
            values = [int(v) for v in row_data[4:]]
            matrix_data[spdi] = values
    
    return clade_map, markers, matrix_data, sra_order


# ── Figure 1: Tiered Heatmap ─────────────────────────────────────────

def make_heatmap(clade_map, markers, matrix_data, sra_order):
    """Create a publication-quality heatmap of the SPDI matrix."""
    
    # Sort SRAs by clade then name
    sra_sorted = sorted(
        [s for s in sra_order if s in clade_map],
        key=lambda s: (clade_map[s], s)
    )
    sra_indices = {s: i for i, s in enumerate(sra_order)}
    
    # Select representative markers for each tier
    # For readability, pick top markers per tier (by subset count desc)
    selected = []
    tiers_to_show = [1, 2, 4, 5, 6]
    
    for tier in tiers_to_show:
        tier_spdis = [
            (spdi, m) for spdi, m in markers.items() 
            if m['tier'] == tier and spdi in matrix_data
        ]
        # Sort by subset count descending
        tier_spdis.sort(key=lambda x: (-x[1]['subset_count'], x[0]))
        
        # Limit per tier for readability
        max_per_tier = {1: 10, 2: 15, 4: 40, 5: 30, 6: 30}
        limit = max_per_tier.get(tier, 20)
        
        # For clade-defining (tier 4), group by sig_type and pick representatives
        if tier == 4:
            by_sig = defaultdict(list)
            for spdi, m in tier_spdis:
                by_sig[m['sig_type']].append((spdi, m))
            tier_selected = []
            for sig in sorted(by_sig.keys()):
                tier_selected.extend(by_sig[sig][:min(10, len(by_sig[sig]))])
            selected.extend(tier_selected[:limit])
        else:
            selected.extend(tier_spdis[:limit])
    
    if not selected:
        print("No markers selected for heatmap!")
        return
    
    # Build the matrix
    n_spdis = len(selected)
    n_sras = len(sra_sorted)
    mat = np.zeros((n_spdis, n_sras), dtype=int)
    
    spdi_labels = []
    tier_for_spdi = []
    
    for i, (spdi, m) in enumerate(selected):
        gene = m['gene'] if m['gene'] else spdi.split(':')[1]
        label = f"{gene} ({m['subset_count']})"
        spdi_labels.append(label)
        tier_for_spdi.append(m['tier'])
        
        if spdi in matrix_data:
            vals = matrix_data[spdi]
            for j, sra in enumerate(sra_sorted):
                idx = sra_indices.get(sra)
                if idx is not None and idx < len(vals):
                    mat[i, j] = vals[idx]
    
    # Create figure
    fig_height = max(12, n_spdis * 0.15 + 3)
    fig = plt.figure(figsize=(16, fig_height))
    
    gs = gridspec.GridSpec(2, 2, 
                          height_ratios=[1, n_spdis],
                          width_ratios=[n_sras, 2],
                          hspace=0.02, wspace=0.03)
    
    # Clade color bar (top)
    ax_clade = fig.add_subplot(gs[0, 0])
    clade_arr = np.array([[list(CLADE_COLORS.keys()).index(clade_map[s]) 
                           for s in sra_sorted]])
    clade_cmap = ListedColormap(list(CLADE_COLORS.values()))
    ax_clade.imshow(clade_arr, aspect='auto', cmap=clade_cmap, 
                    vmin=0, vmax=len(CLADE_COLORS)-1)
    ax_clade.set_xticks([])
    ax_clade.set_yticks([0])
    ax_clade.set_yticklabels(['Clade'], fontsize=8)
    
    # Add clade labels
    clades_seen = {}
    for j, sra in enumerate(sra_sorted):
        c = clade_map[sra]
        if c not in clades_seen:
            clades_seen[c] = j
    for c, start_j in clades_seen.items():
        # Find end
        end_j = start_j
        for jj in range(start_j, n_sras):
            if clade_map[sra_sorted[jj]] == c:
                end_j = jj
        mid = (start_j + end_j) / 2
        ax_clade.text(mid, 0, c, ha='center', va='center', fontsize=7, 
                     fontweight='bold', color='white')
    
    # Main heatmap
    ax_heat = fig.add_subplot(gs[1, 0])
    cmap = ListedColormap(['#f7f7f7', '#2166ac'])
    ax_heat.imshow(mat, aspect='auto', cmap=cmap, vmin=0, vmax=1,
                   interpolation='nearest')
    ax_heat.set_xticks([])
    ax_heat.set_yticks(range(n_spdis))
    ax_heat.set_yticklabels(spdi_labels, fontsize=5)
    ax_heat.set_xlabel(f'{n_sras} L4.15 strains (ordered by clade)', fontsize=10)
    
    # Tier color strip (right)
    ax_tier = fig.add_subplot(gs[1, 1])
    tier_arr = np.array([[t] for t in tier_for_spdi])
    tier_cmap = ListedColormap([TIER_COLORS[t] for t in sorted(TIER_COLORS.keys())])
    ax_tier.imshow(tier_arr, aspect='auto', cmap=tier_cmap, 
                   vmin=1, vmax=7, interpolation='nearest')
    ax_tier.set_xticks([0])
    ax_tier.set_xticklabels(['Tier'], fontsize=8, rotation=90)
    ax_tier.set_yticks([])
    
    # Add tier boundaries
    prev_tier = tier_for_spdi[0]
    for i, t in enumerate(tier_for_spdi):
        if t != prev_tier:
            ax_heat.axhline(y=i - 0.5, color='black', linewidth=0.8, linestyle='-')
            ax_tier.axhline(y=i - 0.5, color='black', linewidth=0.8, linestyle='-')
            prev_tier = t
    
    # Legends
    # Clade legend
    clade_patches = [mpatches.Patch(color=c, label=k) 
                     for k, c in CLADE_COLORS.items()]
    # Tier legend
    tier_patches = [mpatches.Patch(color=TIER_COLORS[t], label=f'T{t}: {TIER_NAMES[t]}')
                    for t in sorted(TIER_COLORS.keys()) if t in set(tier_for_spdi)]
    
    all_patches = clade_patches + [mpatches.Patch(color='white', label='')] + tier_patches
    fig.legend(handles=all_patches, loc='upper right', fontsize=7, 
               ncol=1, bbox_to_anchor=(0.99, 0.98))
    
    fig.suptitle('L4.15 SPDI Marker Presence/Absence Matrix\nby Tier and Clade',
                fontsize=14, fontweight='bold', y=0.995)
    
    outpath = RESULTS / "fig_spdi_heatmap_tiered.pdf"
    fig.savefig(outpath, bbox_inches='tight', dpi=300)
    plt.close()
    print(f"  → Heatmap saved to {outpath}")
    
    # Also save PNG for preview
    outpath_png = RESULTS / "fig_spdi_heatmap_tiered.png"
    fig2 = plt.figure(figsize=(16, fig_height))
    gs2 = gridspec.GridSpec(2, 2, height_ratios=[1, n_spdis],
                           width_ratios=[n_sras, 2], hspace=0.02, wspace=0.03)
    ax_c2 = fig2.add_subplot(gs2[0, 0])
    ax_c2.imshow(clade_arr, aspect='auto', cmap=clade_cmap, vmin=0, vmax=len(CLADE_COLORS)-1)
    ax_c2.set_xticks([]); ax_c2.set_yticks([0]); ax_c2.set_yticklabels(['Clade'], fontsize=8)
    for c, sj in clades_seen.items():
        ej = sj
        for jj in range(sj, n_sras):
            if clade_map[sra_sorted[jj]] == c: ej = jj
        ax_c2.text((sj+ej)/2, 0, c, ha='center', va='center', fontsize=7, fontweight='bold', color='white')
    ax_h2 = fig2.add_subplot(gs2[1, 0])
    ax_h2.imshow(mat, aspect='auto', cmap=cmap, vmin=0, vmax=1, interpolation='nearest')
    ax_h2.set_xticks([]); ax_h2.set_yticks(range(n_spdis)); ax_h2.set_yticklabels(spdi_labels, fontsize=5)
    ax_h2.set_xlabel(f'{n_sras} L4.15 strains (ordered by clade)', fontsize=10)
    ax_t2 = fig2.add_subplot(gs2[1, 1])
    ax_t2.imshow(tier_arr, aspect='auto', cmap=tier_cmap, vmin=1, vmax=7, interpolation='nearest')
    ax_t2.set_xticks([0]); ax_t2.set_xticklabels(['Tier'], fontsize=8, rotation=90); ax_t2.set_yticks([])
    prev_t = tier_for_spdi[0]
    for i, t in enumerate(tier_for_spdi):
        if t != prev_t:
            ax_h2.axhline(y=i-0.5, color='black', linewidth=0.8)
            ax_t2.axhline(y=i-0.5, color='black', linewidth=0.8)
            prev_t = t
    fig2.legend(handles=all_patches, loc='upper right', fontsize=7, ncol=1, bbox_to_anchor=(0.99, 0.98))
    fig2.suptitle('L4.15 SPDI Marker Presence/Absence Matrix\nby Tier and Clade', fontsize=14, fontweight='bold', y=0.995)
    fig2.savefig(outpath_png, bbox_inches='tight', dpi=150)
    plt.close()
    print(f"  → Heatmap PNG saved to {outpath_png}")


# ── Figure 2: Clade Markers Barplot ──────────────────────────────────

def make_barplot(markers):
    """Create a barplot showing marker counts per clade by tier."""
    
    # Count markers per sig_type pattern
    clade_tier_counts = defaultdict(lambda: defaultdict(int))
    
    for spdi, m in markers.items():
        sig = m['sig_type']
        tier = m['tier']
        
        if tier == 4:  # Clade-defining
            # Extract clade from sig_type like "clade_exclusive_A"
            if 'clade_exclusive_' in sig:
                clade = sig.replace('clade_exclusive_', '')
                clade_tier_counts[clade]['Clade-exclusive'] += 1
        elif tier == 5:  # Ancestral
            if 'ancestral_' in sig:
                node = sig.replace('ancestral_', '')
                clade_tier_counts[node]['Ancestral'] += 1
    
    # Also count near-exclusive per main clade
    for spdi, m in markers.items():
        sig = m['sig_type']
        if 'near_exclusive_' in sig and m['tier'] in [4, 5, 6, 7]:
            node = sig.replace('near_exclusive_', '')
            if len(node) <= 2:  # Single or double clade
                clade_tier_counts[node]['Near-exclusive'] += 1
    
    # Plot
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))
    
    # Left: Clade-exclusive counts
    clades = sorted([c for c in clade_tier_counts if len(c) == 1])
    exclusive_counts = [clade_tier_counts[c].get('Clade-exclusive', 0) for c in clades]
    near_exc_counts = [clade_tier_counts[c].get('Near-exclusive', 0) for c in clades]
    
    x = np.arange(len(clades))
    width = 0.35
    
    bars1 = ax1.bar(x - width/2, exclusive_counts, width, 
                    color=[CLADE_COLORS.get(c, '#666') for c in clades],
                    edgecolor='black', linewidth=0.5, label='Exclusive (100%)')
    bars2 = ax1.bar(x + width/2, near_exc_counts, width, 
                    color=[CLADE_COLORS.get(c, '#666') for c in clades],
                    edgecolor='black', linewidth=0.5, alpha=0.5, label='Near-exclusive')
    
    ax1.set_xlabel('Clade', fontsize=12)
    ax1.set_ylabel('Number of SPDI markers', fontsize=12)
    ax1.set_title('Clade-specific markers', fontsize=13, fontweight='bold')
    ax1.set_xticks(x)
    ax1.set_xticklabels(clades, fontsize=11, fontweight='bold')
    ax1.legend(fontsize=9)
    
    # Add count labels
    for bar in bars1:
        h = bar.get_height()
        if h > 0:
            ax1.text(bar.get_x() + bar.get_width()/2, h + 0.5, 
                    str(int(h)), ha='center', va='bottom', fontsize=8)
    for bar in bars2:
        h = bar.get_height()
        if h > 0:
            ax1.text(bar.get_x() + bar.get_width()/2, h + 0.5,
                    str(int(h)), ha='center', va='bottom', fontsize=8)
    
    # Right: Ancestral node counts
    nodes = sorted([c for c in clade_tier_counts if len(c) > 1])
    node_counts = [sum(clade_tier_counts[n].values()) for n in nodes]
    
    # Sort by count
    sorted_idx = np.argsort(node_counts)[::-1]
    nodes = [nodes[i] for i in sorted_idx]
    node_counts = [node_counts[i] for i in sorted_idx]
    
    colors = []
    for node in nodes:
        if 'ancestral' in str(node) or len(node) > 3:
            colors.append('#2ca02c')
        else:
            colors.append('#1f77b4')
    
    y = np.arange(len(nodes))
    ax2.barh(y, node_counts, color='#66a61e', edgecolor='black', linewidth=0.5)
    ax2.set_yticks(y)
    ax2.set_yticklabels(nodes, fontsize=10, fontweight='bold')
    ax2.set_xlabel('Number of SPDI markers', fontsize=12)
    ax2.set_title('Multi-clade / Ancestral markers', fontsize=13, fontweight='bold')
    ax2.invert_yaxis()
    
    for i, v in enumerate(node_counts):
        ax2.text(v + 0.5, i, str(v), va='center', fontsize=9)
    
    fig.suptitle('L4.15 Marker Distribution Across Phylogenetic Structure',
                fontsize=14, fontweight='bold')
    plt.tight_layout()
    
    outpath = RESULTS / "fig_clade_markers_barplot.pdf"
    fig.savefig(outpath, bbox_inches='tight', dpi=300)
    outpath_png = RESULTS / "fig_clade_markers_barplot.png"
    fig.savefig(outpath_png, bbox_inches='tight', dpi=150)
    plt.close()
    print(f"  → Barplot saved to {outpath}")
    print(f"  → Barplot PNG saved to {outpath_png}")


# ── Figure 3: Tier distribution summary ──────────────────────────────

def make_tier_summary(markers):
    """Pie/donut chart of tier distribution."""
    tier_counts = Counter(m['tier'] for m in markers.values())
    
    fig, ax = plt.subplots(figsize=(8, 8))
    
    tiers = sorted(tier_counts.keys())
    counts = [tier_counts[t] for t in tiers]
    labels = [f"T{t}: {TIER_NAMES[t]}\n(n={tier_counts[t]})" for t in tiers]
    colors = [TIER_COLORS[t] for t in tiers]
    
    wedges, texts, autotexts = ax.pie(
        counts, labels=labels, colors=colors, autopct='%1.0f%%',
        pctdistance=0.8, labeldistance=1.15,
        startangle=90, counterclock=False,
        wedgeprops=dict(width=0.5, edgecolor='white', linewidth=2),
        textprops=dict(fontsize=9),
    )
    for t in autotexts:
        t.set_fontsize(8)
        t.set_fontweight('bold')
    
    ax.set_title('Distribution of 500 L4.15 SPDI markers by tier',
                fontsize=13, fontweight='bold', pad=20)
    
    outpath = RESULTS / "fig_tier_distribution.pdf"
    fig.savefig(outpath, bbox_inches='tight', dpi=300)
    outpath_png = RESULTS / "fig_tier_distribution.png"
    fig.savefig(outpath_png, bbox_inches='tight', dpi=150)
    plt.close()
    print(f"  → Tier distribution saved to {outpath}")


# ── Main ──────────────────────────────────────────────────────────────

def main():
    print("=" * 70)
    print("L4.15 SPDI Marker Visualizations")
    print("=" * 70)
    
    print("\nLoading data...")
    clade_map, markers, matrix_data, sra_order = load_data()
    print(f"  {len(markers)} markers, {len(sra_order)} SRAs")
    
    print("\n[1/3] Generating tiered heatmap...")
    make_heatmap(clade_map, markers, matrix_data, sra_order)
    
    print("\n[2/3] Generating clade markers barplot...")
    make_barplot(markers)
    
    print("\n[3/3] Generating tier distribution chart...")
    make_tier_summary(markers)
    
    print("\nDone!")

if __name__ == '__main__':
    main()
