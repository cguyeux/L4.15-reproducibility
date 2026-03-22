#!/usr/bin/env python3
"""
Spoligotype pattern analysis for L4.15 strains.
Adapted from L4.11 spoligotype_analysis.py.
1. Extract and classify Spol43 profiles
2. Match to SIT numbers via SIT.csv
3. Compare spoligotype clusters with Ward clades
4. Spacer deletion analysis
5. Generate publication-quality visualization
"""

import csv, re, pickle
import numpy as np
from collections import Counter, defaultdict
from pathlib import Path

CSV = "/home/christophe/Documents/codes/MTBC/TBannotator/articles/L4.15/résultats/strains_v2.csv"
SIT_CSV = "/tmp/SIT.csv"
CLADE_CSV = "/home/christophe/Documents/codes/MTBC/TBannotator/articles/L4.15/résultats/clade_assignments.csv"
OUT_PNG = "/home/christophe/Documents/codes/MTBC/TBannotator/articles/L4.15/résultats/spoligotype_analysis.png"
OUT_TXT = "/home/christophe/Documents/codes/MTBC/TBannotator/articles/L4.15/résultats/spoligotype_analysis.txt"

# Load clade assignments
clade_map = {}
with open(CLADE_CSV) as f:
    for row in csv.DictReader(f):
        clade_map[row['SRA']] = row['Clade']

def spol_to_binary(spol_str):
    """Convert ■□ string to binary string (1/0)."""
    return spol_str.replace("■", "1").replace("□", "0")

def binary_to_octal(binary_43):
    """Convert 43-bit spoligotype binary to octal (15 digits)."""
    padded = binary_43 + "00"
    octals = []
    for i in range(0, 45, 3):
        octals.append(str(int(padded[i:i+3], 2)))
    return "".join(octals)

# ── 1. Load strains and extract spoligotypes ─────────────────────────────────
print("Loading strains...")
strains = []
with open(CSV) as f:
    for row in csv.DictReader(f):
        acc = row["Id"]
        spol43 = row.get("Spol43", "").strip()
        country = row.get("Country", "").strip() or "Unknown"
        clade = clade_map.get(acc, "?")
        if spol43 and len(spol43) == 43:
            binary = spol_to_binary(spol43)
            octal = binary_to_octal(binary)
            strains.append({
                "id": acc, "clade": clade, "country": country,
                "spol43": spol43, "binary43": binary, "octal": octal,
            })

print(f"  {len(strains)} strains with valid Spol43 data")

# ── 2. Build SIT lookup from SIT.csv ─────────────────────────────────────────
print("Loading SIT database...")
sit_octal = {}  # octal → (SIT, clade_sitvit)

# Convention: n=1 (present/filled), o=0 (absent/open)
with open(SIT_CSV) as f:
    reader = csv.DictReader(f)
    for row in reader:
        sit = row.get("SIT", "").strip()
        clade_sit = row.get("Clade", "").strip()
        octal_val = row.get("Spoligotype Octal", "").strip()
        
        if sit and octal_val:
            if octal_val not in sit_octal:
                sit_octal[octal_val] = (sit, clade_sit)

print(f"  {len(sit_octal)} unique octal patterns in SIT database")

# ── 3. Match strains to SIT ──────────────────────────────────────────────────
print("\nMatching L4.15 strains to SIT numbers...")

matched = 0
unmatched = 0

for s in strains:
    our_octal = s["octal"]
    if our_octal in sit_octal:
        sit_num, clade_sit = sit_octal[our_octal]
        s["SIT"] = sit_num
        s["clade_sitvit"] = clade_sit
        matched += 1
    else:
        s["SIT"] = "Orphan"
        s["clade_sitvit"] = "Unknown"
        unmatched += 1

print(f"  Matched to known SIT: {matched}")
print(f"  Orphan patterns: {unmatched}")

# ── 4. Spoligotype profile summary ──────────────────────────────────────────
output_lines = []
def p(line=""):
    print(line)
    output_lines.append(line)

p(f"\n{'='*90}")
p(f"SPOLIGOTYPE PROFILES — L4.15 ({len(strains)} strains)")
p(f"{'='*90}")

# Distribution by SIT and clade
clades_list = sorted(set(s["clade"] for s in strains))
sit_counts = defaultdict(lambda: {"total": 0, "clade_sitvit": ""})
for clade in clades_list:
    for s in strains:
        sit = s["SIT"]
        if sit not in sit_counts:
            sit_counts[sit] = {"total": 0, "clade_sitvit": s["clade_sitvit"]}
        if "clade_" + clade not in sit_counts[sit]:
            sit_counts[sit]["clade_" + clade] = 0

for s in strains:
    sit = s["SIT"]
    sit_counts[sit]["total"] += 1
    sit_counts[sit]["clade_sitvit"] = s["clade_sitvit"]
    key = "clade_" + s["clade"]
    if key not in sit_counts[sit]:
        sit_counts[sit][key] = 0
    sit_counts[sit][key] += 1

p(f"\n{'SIT':<12} {'SITVIT Clade':<15} {'Total':>6} {'Octal':<18} {'Sample pattern'}")
p("-" * 100)

for sit, cnts in sorted(sit_counts.items(), key=lambda x: -x[1]["total"]):
    if cnts["total"] >= 2:
        example = next(s["spol43"] for s in strains if s["SIT"] == sit)
        octal_ex = next(s["octal"] for s in strains if s["SIT"] == sit)
        p(f"{sit:<12} {cnts['clade_sitvit']:<15} {cnts['total']:>6}  {octal_ex:<18} {example}")

# Single-strain SITs
singles = {sit: cnts for sit, cnts in sit_counts.items() if cnts["total"] == 1}
p(f"\nSingle-strain patterns: {len(singles)}")

# Orphan analysis
orphan_pattern_counts = Counter(s["spol43"] for s in strains if s["SIT"] == "Orphan")
p(f"\nOrphan patterns (unique): {len(orphan_pattern_counts)}")
p(f"Orphan strains: {sum(orphan_pattern_counts.values())}")

# SITVIT clade distribution
p(f"\n{'='*90}")
p(f"SITVIT CLADE DISTRIBUTION")
p(f"{'='*90}")
clade_dist = Counter(s["clade_sitvit"] for s in strains if s["SIT"] != "Orphan")
for clade_sit, cnt in clade_dist.most_common():
    p(f"  {clade_sit:<20}: {cnt}")

# ── 5. Concordance spoligotype × Ward clade ──────────────────────────────────
p(f"\n{'='*90}")
p(f"CONCORDANCE: SIT × Ward Clade")
p(f"{'='*90}")

for clade in clades_list:
    clade_strains = [s for s in strains if s["clade"] == clade]
    sit_dist = Counter(s["SIT"] for s in clade_strains)
    n = len(clade_strains)
    p(f"\n  Clade {clade} (n={n}):")
    for sit, cnt in sit_dist.most_common(5):
        sitvit = next((s["clade_sitvit"] for s in clade_strains if s["SIT"] == sit), "?")
        p(f"    SIT {sit:<10} ({sitvit:<12}): {cnt:>3} ({cnt/n*100:5.1f}%)")

# ── 6. Spacer deletion analysis ─────────────────────────────────────────────
p(f"\n{'='*90}")
p(f"SPACER PRESENCE/ABSENCE — by Ward clade")
p(f"{'='*90}")

# Overall first
all_presence = np.zeros(43)
for s in strains:
    b = s["binary43"]
    for i in range(min(43, len(b))):
        if b[i] == "1":
            all_presence[i] += 1
all_pct = all_presence / len(strains) * 100

p(f"\n  Overall (n={len(strains)}):")
absent_all = [i+1 for i in range(43) if all_pct[i] == 0]
present_all = [i+1 for i in range(43) if all_pct[i] == 100]
variable_all = [(i+1, all_pct[i]) for i in range(43) if 0 < all_pct[i] < 100]
p(f"    Always present ({len(present_all)} spacers): {present_all}")
p(f"    Always absent ({len(absent_all)} spacers): {absent_all}")
p(f"    Variable ({len(variable_all)} spacers):")
for sp, pct in variable_all:
    p(f"      Spacer {sp:>2}: {pct:5.1f}%")

# ── 7. Publication figure ────────────────────────────────────────────────────
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

fig = plt.figure(figsize=(16, 10), dpi=200)
gs = gridspec.GridSpec(2, 2, height_ratios=[1, 1.5], hspace=0.4, wspace=0.3)

# Panel A: SIT distribution pie chart
ax = fig.add_subplot(gs[0, 0])
sit_dist_all = Counter(s["SIT"] for s in strains)
top_sits = sit_dist_all.most_common(8)
top_total = sum(c for _, c in top_sits)
other = len(strains) - top_total

labels = [f"SIT{s}" if s != "Orphan" else "Orphan" for s, _ in top_sits]
sizes = [c for _, c in top_sits]
if other > 0:
    labels.append("Other")
    sizes.append(other)

colors_pie = plt.cm.Set3(np.linspace(0, 1, len(labels)))
wedges, texts, autotexts = ax.pie(sizes, labels=None, autopct=lambda p: f'{p:.0f}%' if p > 3 else '',
                                   colors=colors_pie, startangle=90,
                                   textprops=dict(fontsize=8))
ax.legend(wedges, [f"{l} ({s})" for l, s in zip(labels, sizes)],
          fontsize=7, loc="center left", bbox_to_anchor=(-0.35, 0.5))
ax.set_title(f"SIT Distribution (n={len(strains)})", fontsize=11, fontweight="bold")

# Panel B: SITVIT clade distribution
ax2 = fig.add_subplot(gs[0, 1])
clade_counts = Counter(s["clade_sitvit"] for s in strains)
clades_chart = clade_counts.most_common(8)
labels2 = [c for c, _ in clades_chart]
sizes2 = [n for _, n in clades_chart]
colors2 = plt.cm.Paired(np.linspace(0, 1, len(labels2)))
bars = ax2.barh(labels2[::-1], sizes2[::-1], color=colors2[::-1], edgecolor='white')
ax2.set_xlabel("Number of strains", fontsize=10)
ax2.set_title("SITVIT2 Clade Assignment", fontsize=11, fontweight="bold")
for bar, v in zip(bars, sizes2[::-1]):
    ax2.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height()/2, str(v),
             va='center', fontsize=8, fontweight='bold')

# Panel C: Spacer presence heatmap by clade
ax3 = fig.add_subplot(gs[1, :])

# Build matrix: rows = clades, cols = 43 spacers
clade_labels = sorted(set(s["clade"] for s in strains))
matrix = np.zeros((len(clade_labels), 43))
for row_idx, clade in enumerate(clade_labels):
    clade_strains = [s for s in strains if s["clade"] == clade]
    n = len(clade_strains)
    if n == 0:
        continue
    for s in clade_strains:
        b = s["binary43"]
        for i in range(min(43, len(b))):
            if b[i] == "1":
                matrix[row_idx, i] += 1
    matrix[row_idx] /= n
    matrix[row_idx] *= 100

im = ax3.imshow(matrix, cmap="RdYlGn", vmin=0, vmax=100, aspect="auto")
ax3.set_yticks(range(len(clade_labels)))
ax3.set_yticklabels([f"Clade {c} (n={sum(1 for s in strains if s['clade']==c)})" for c in clade_labels],
                     fontsize=9, fontweight="bold")
ax3.set_xticks(range(43))
ax3.set_xticklabels(range(1, 44), fontsize=6, rotation=90)
ax3.set_xlabel("Spacer position", fontsize=10)
ax3.set_title("Spacer presence frequency (%) by Ward clade", fontsize=11, fontweight="bold")
plt.colorbar(im, ax=ax3, shrink=0.6, label="Presence (%)")

# Annotate cells with < 100% but > 0%
for i in range(len(clade_labels)):
    for j in range(43):
        val = matrix[i, j]
        if 0 < val < 100:
            ax3.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=4, fontweight="bold",
                    color="black" if val > 50 else "white")

plt.suptitle("Spoligotype analysis of L4.15", fontsize=14, fontweight="bold")
plt.savefig(OUT_PNG, bbox_inches="tight", facecolor="white")
print(f"\nFigure: {OUT_PNG}")

# Save text results
with open(OUT_TXT, "w") as f:
    for line in output_lines:
        f.write(line + "\n")

print(f"Results: {OUT_TXT}")
print("\nDone!")
