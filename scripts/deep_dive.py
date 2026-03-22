#!/usr/bin/env python3
"""Deep-dive analysis: geography, E sub-clades, dN/dS."""
import csv
from collections import defaultdict, Counter
from pathlib import Path

RESULTS = Path(__file__).resolve().parent.parent / "data"

clade_map = {}
with open(RESULTS / 'clade_assignments.csv', newline='', encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        clade_map[row['SRA'].strip()] = row['Clade'].strip()

strain_meta = {}
with open(RESULTS / 'strains_v2.csv', newline='', encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        sra = row.get('Id', '').strip()
        if sra: strain_meta[sra] = row

# Matrix setup
with open(RESULTS / 'spdi_matrix.csv', newline='') as f:
    reader = csv.reader(f)
    header = next(reader)
    sra_cols = header[4:]
    sras = [c.split('|')[0] for c in sra_cols]

# DIVE 7: Geography
print('='*70)
print('GEOGRAPHY BY CLADE')
print('='*70)
geo = defaultdict(lambda: defaultdict(int))
for sra, clade in clade_map.items():
    country = strain_meta.get(sra, {}).get('Country', '') or 'Unknown'
    geo[clade][country] += 1
for clade in sorted(geo.keys()):
    entries = sorted(geo[clade].items(), key=lambda x: -x[1])
    detail = ", ".join(f"{c}({n})" for c, n in entries)
    print(f"  {clade}: {detail}")

# DIVE 8: E sub-structure
print('\n' + '='*70)
print('CLADE E SUB-STRUCTURE')
print('='*70)
e_idx = [i for i, s in enumerate(sras) if clade_map.get(s) == 'E']
non_e_idx = [i for i, s in enumerate(sras) if clade_map.get(s) != 'E']
e_sub = defaultdict(int)

with open(RESULTS / 'spdi_matrix.csv', newline='') as f:
    reader = csv.reader(f)
    next(reader)  # skip header
    for row in reader:
        vals = [int(v) for v in row[4:]]
        e_count = sum(vals[i] for i in e_idx)
        non_e_count = sum(vals[i] for i in non_e_idx)
        if non_e_count <= 1 and 2 <= e_count < len(e_idx):
            e_sub[e_count] += 1

for k in sorted(e_sub.keys(), reverse=True):
    flag = " ← sub-clade" if e_sub[k] >= 3 else ""
    print(f"  {k}/{len(e_idx)} E strains: {e_sub[k]} SPDIs{flag}")

# DIVE 9: dN/dS by tier
print('\n' + '='*70)
print('dN/dS-LIKE RATIO BY TIER')
print('='*70)
markers = []
with open(RESULTS / 'supplementary_table_S3_annotated.csv', newline='') as f:
    for row in csv.DictReader(f):
        markers.append(row)

tier_effect = defaultdict(lambda: defaultdict(int))
for m in markers:
    tier_effect[m['Tier']][m['Effect']] += 1

for tier in sorted(tier_effect.keys()):
    ns = tier_effect[tier].get('missense_variant', 0)
    s = tier_effect[tier].get('synonymous_variant', 0)
    total = ns + s
    if total > 0:
        ratio = ns / total if total > 0 else 0
        print(f"  Tier {tier}: {ns} NS / {s} S  →  NS/(NS+S) = {ratio:.2f}  (total coding: {total})")

# DIVE 10: Interesting genes in clade-exclusive HIGH/MODERATE impact
print('\n' + '='*70)
print('NOTABLE GENES BY CLADE (non-synonymous)')
print('='*70)
clade_genes = defaultdict(list)
for m in markers:
    if m['Effect'] in ('missense_variant', 'stop_gained', 'frameshift_variant'):
        sig = m['Sig_type']
        if 'clade_exclusive' in sig:
            clade = sig.replace('clade_exclusive_', '')
            gene = m['Gene_name'] or m['Locus_tag']
            product = m['Product'][:50]
            clade_genes[clade].append(f"{gene} ({m['Effect'][:8]}, {product})")

for clade in sorted(clade_genes.keys()):
    print(f"\n  Clade {clade} exclusive non-syn ({len(clade_genes[clade])}):")
    for g in clade_genes[clade][:15]:
        print(f"    • {g}")
    if len(clade_genes[clade]) > 15:
        print(f"    ... and {len(clade_genes[clade])-15} more")

print('\nDone!')
