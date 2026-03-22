#!/usr/bin/env python3
"""
L4.15 SPDI Marker Analysis — Phase 4: Functional Annotation
=============================================================
Annotates all 500 SPDIs using:
1. H37Rv GFF3 for gene location, product, and locus_tag
2. H37Rv GenBank for codon-level analysis (missense/synonymous/frameshift)
3. Mycobrowser functional categories
"""

import csv
import re
import sys
from pathlib import Path
from collections import defaultdict
from urllib.parse import unquote

RESULTS = Path(__file__).resolve().parent.parent / "data"
RESOURCES = Path(os.environ.get("H37RV_RESOURCES", str(RESULTS.parent.parent.parent / "resources")))
GFF3_FILE = RESOURCES / "NC_000962.3.gff3"
GB_FILE = RESOURCES / "NC_000962.3.gb"

# ── Mycobrowser-derived functional categories ─────────────────────────
# Mapping of gene name prefixes and families to categories
FUNCTIONAL_CATEGORIES = {
    # PE/PPE family
    'PE_PGRS': 'PE/PPE',
    'PE_': 'PE/PPE', 
    'PPE': 'PE/PPE',
    # Lipid metabolism
    'fadD': 'Lipid metabolism', 'fadE': 'Lipid metabolism', 'fadA': 'Lipid metabolism',
    'fadB': 'Lipid metabolism', 'fas': 'Lipid metabolism', 'pks': 'Lipid metabolism',
    'accD': 'Lipid metabolism', 'accA': 'Lipid metabolism', 'accE': 'Lipid metabolism',
    'desA': 'Lipid metabolism', 'mmaA': 'Lipid metabolism', 'kasA': 'Lipid metabolism',
    'kasB': 'Lipid metabolism', 'mycP': 'Lipid metabolism', 'myc': 'Lipid metabolism',
    # Drug resistance genes
    'rpoB': 'Information pathways', 'rpoC': 'Information pathways',
    'rpsL': 'Information pathways', 'rrs': 'Information pathways',
    'gyrA': 'Information pathways', 'gyrB': 'Information pathways',
    'rps': 'Information pathways', 'rpl': 'Information pathways',
    # Cell wall
    'mmpL': 'Cell wall & cell processes', 'mmpS': 'Cell wall & cell processes',
    'ecc': 'Cell wall & cell processes', 'esx': 'Cell wall & cell processes',
    'espA': 'Cell wall & cell processes', 'espB': 'Cell wall & cell processes',
    'espC': 'Cell wall & cell processes', 'espD': 'Cell wall & cell processes',
    'murA': 'Cell wall & cell processes', 'murB': 'Cell wall & cell processes',
    'murC': 'Cell wall & cell processes', 'murD': 'Cell wall & cell processes',
    'murE': 'Cell wall & cell processes', 'murF': 'Cell wall & cell processes',
    'murG': 'Cell wall & cell processes', 'lprG': 'Cell wall & cell processes',
    'pbp': 'Cell wall & cell processes', 'sug': 'Cell wall & cell processes',
    'sec': 'Cell wall & cell processes', 'tat': 'Cell wall & cell processes',
    # Intermediary metabolism & respiration
    'glnA': 'Intermediary metabolism & respiration',
    'aroE': 'Intermediary metabolism & respiration',
    'sthA': 'Intermediary metabolism & respiration',
    'ilvB': 'Intermediary metabolism & respiration',
    'atsB': 'Intermediary metabolism & respiration',
    'adhB': 'Intermediary metabolism & respiration',
    'cyd': 'Intermediary metabolism & respiration',
    'nuo': 'Intermediary metabolism & respiration',
    # Regulatory
    'prr': 'Regulatory proteins', 'sig': 'Regulatory proteins',
    'sir': 'Regulatory proteins', 'pkn': 'Regulatory proteins',
    'dev': 'Regulatory proteins', 'dos': 'Regulatory proteins',
    'whiB': 'Regulatory proteins', 'csp': 'Regulatory proteins',
}


def guess_functional_category(gene_name, product):
    """Guess functional category from gene name and product description."""
    if not gene_name and not product:
        return 'Unknown'
    
    name = gene_name or ''
    prod = (product or '').lower()
    
    # Check gene name against known patterns
    for prefix, cat in FUNCTIONAL_CATEGORIES.items():
        if name.startswith(prefix):
            return cat
    
    # Check product description
    if any(w in prod for w in ['hypothetical', 'uncharacterized', 'unknown function']):
        return 'Conserved hypotheticals'
    if any(w in prod for w in ['membrane', 'transporter', 'permease', 'efflux', 'secretion', 'cell division', 'cell wall']):
        return 'Cell wall & cell processes'
    if any(w in prod for w in ['kinase', 'regulator', 'transcription', 'repressor', 'activator', 'sigma']):
        return 'Regulatory proteins'
    if any(w in prod for w in ['ribosom', 'polymerase', 'helicase', 'topoisomerase', 'ligase']):
        return 'Information pathways'
    if any(w in prod for w in ['lipid', 'fatty', 'acyl', 'myco']):
        return 'Lipid metabolism'
    if any(w in prod for w in ['dehydrogenase', 'synthase', 'reductase', 'oxidase', 'transferase', 'hydrolase', 'isomerase', 'mutase']):
        return 'Intermediary metabolism & respiration'
    if any(w in prod for w in ['pe-pgrs', 'pe family', 'ppe family']):
        return 'PE/PPE'
    if any(w in prod for w in ['insertion', 'transposase', 'phage']):
        return 'Insertion sequences & phages'
    
    return 'Unknown'


# ── GFF3 Parsing ─────────────────────────────────────────────────────

def parse_gff3_attributes(attr_str):
    """Parse GFF3 attributes field."""
    attrs = {}
    for item in attr_str.split(';'):
        if '=' in item:
            key, val = item.split('=', 1)
            attrs[key] = unquote(val)
    return attrs

def load_gene_index(gff3_path):
    """
    Build a position-indexed gene database from GFF3.
    Returns: list of (start, end, strand, gene_name, locus_tag, product, note, feature_type)
    sorted by start position.
    """
    genes = []
    
    with open(gff3_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            
            seqid, source, ftype, start, end, score, strand, phase, attrs_str = parts
            
            if ftype not in ('gene', 'CDS', 'tRNA', 'rRNA', 'ncRNA'):
                continue
            
            attrs = parse_gff3_attributes(attrs_str)
            start = int(start)
            end = int(end)
            
            gene_name = attrs.get('gene', attrs.get('Name', ''))
            locus_tag = attrs.get('locus_tag', '')
            product = attrs.get('product', '')
            note = attrs.get('Note', '')
            
            genes.append({
                'start': start,
                'end': end,
                'strand': strand,
                'gene': gene_name,
                'locus_tag': locus_tag,
                'product': product,
                'note': note,
                'type': ftype,
            })
    
    # Remove duplicate gene entries (keep CDS if both gene and CDS exist)
    # Group by locus_tag, prefer CDS
    by_locus = defaultdict(list)
    others = []
    for g in genes:
        lt = g['locus_tag']
        if lt:
            by_locus[lt].append(g)
        else:
            others.append(g)
    
    deduped = []
    for lt, entries in by_locus.items():
        cds = [e for e in entries if e['type'] == 'CDS']
        if cds:
            # Merge: take CDS but fill missing fields from gene entry
            best = cds[0].copy()
            gene_entries = [e for e in entries if e['type'] == 'gene']
            if gene_entries and not best['gene']:
                best['gene'] = gene_entries[0]['gene']
            deduped.append(best)
        else:
            deduped.append(entries[0])
    deduped.extend(others)
    
    deduped.sort(key=lambda x: x['start'])
    return deduped


def find_gene_at_position(genes, pos):
    """
    Find the gene(s) at a given 1-based position.
    Uses binary search for efficiency.
    Returns: (gene_info, is_intergenic, upstream_gene, downstream_gene)
    """
    import bisect
    
    # Binary search
    starts = [g['start'] for g in genes]
    idx = bisect.bisect_right(starts, pos) - 1
    
    # Check surrounding genes
    hits = []
    for i in range(max(0, idx-1), min(len(genes), idx+3)):
        g = genes[i]
        if g['start'] <= pos <= g['end']:
            hits.append(g)
    
    if hits:
        # Prefer CDS over gene
        cds_hits = [h for h in hits if h['type'] == 'CDS']
        best = cds_hits[0] if cds_hits else hits[0]
        return best, False, None, None
    
    # Intergenic - find flanking genes
    upstream = genes[idx] if idx >= 0 else None
    downstream = genes[idx + 1] if idx + 1 < len(genes) else None
    
    return None, True, upstream, downstream


# ── GenBank sequence for codon analysis ──────────────────────────────

def load_genome_sequence(gb_path):
    """Load the genome sequence from GenBank file."""
    seq_lines = []
    in_seq = False
    with open(gb_path) as f:
        for line in f:
            if line.startswith('ORIGIN'):
                in_seq = True
                continue
            if line.startswith('//'):
                break
            if in_seq:
                # GenBank sequence format: numbers + bases
                seq_lines.append(re.sub(r'[\s\d]', '', line.strip()))
    
    return ''.join(seq_lines).upper()


def get_codon_change(seq, gene_info, pos_1based, ref, alt):
    """
    Determine if a SNP causes a synonymous or nonsynonymous change.
    Returns: (effect, aa_change)
    """
    if not gene_info or gene_info['type'] not in ('CDS',):
        return 'unknown', ''
    
    # Only for simple SNPs
    if len(ref) != 1 or len(alt) != 1:
        if len(ref) > len(alt):
            return 'deletion', ''
        elif len(ref) < len(alt):
            if (len(alt) - len(ref)) % 3 == 0:
                return 'inframe_insertion', ''
            return 'frameshift_variant', ''
        return 'complex', ''
    
    pos_0 = pos_1based - 1  # 0-based
    strand = gene_info['strand']
    gene_start_0 = gene_info['start'] - 1  # 0-based
    gene_end = gene_info['end']  # 1-based inclusive → exclusive in 0-based
    
    # Standard genetic code
    codon_table = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
    }
    
    def complement(base):
        return {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}.get(base.upper(), 'N')
    
    def revcomp(s):
        return ''.join(complement(b) for b in reversed(s))
    
    try:
        if strand == '+':
            cds_pos = pos_0 - gene_start_0  # position within CDS (0-based)
            codon_idx = cds_pos // 3
            codon_offset = cds_pos % 3
            codon_start = gene_start_0 + codon_idx * 3
            
            ref_codon = seq[codon_start:codon_start + 3]
            alt_codon = list(ref_codon)
            alt_codon[codon_offset] = alt.upper()
            alt_codon = ''.join(alt_codon)
            
        else:  # Minus strand
            cds_pos = gene_end - pos_1based  # position from 3' end of gene (0-based in CDS)
            codon_idx = cds_pos // 3
            codon_offset = cds_pos % 3
            # Extract the codon on forward strand, then revcomp
            codon_end_0 = gene_end - 1 - codon_idx * 3  # last base of codon (0-based, forward)
            codon_start_0 = codon_end_0 - 2
            
            fwd_codon = seq[codon_start_0:codon_start_0 + 3]
            ref_codon = revcomp(fwd_codon)
            
            fwd_alt = list(fwd_codon)
            fwd_alt[2 - codon_offset] = complement(alt.upper())
            alt_codon = revcomp(''.join(fwd_alt))
        
        if len(ref_codon) != 3 or len(alt_codon) != 3:
            return 'unknown', ''
        
        ref_aa = codon_table.get(ref_codon, '?')
        alt_aa = codon_table.get(alt_codon, '?')
        
        aa_pos = (cds_pos // 3) + 1
        aa_change = f"{ref_aa}{aa_pos}{alt_aa}"
        
        if ref_aa == alt_aa:
            return 'synonymous_variant', aa_change
        elif alt_aa == '*':
            return 'stop_gained', aa_change
        elif ref_aa == '*':
            return 'stop_lost', aa_change
        else:
            return 'missense_variant', aa_change
            
    except (IndexError, KeyError):
        return 'unknown', ''


# ── Impact classification ────────────────────────────────────────────

def classify_impact(effect):
    impact_map = {
        'missense_variant': 'MODERATE',
        'synonymous_variant': 'LOW',
        'stop_gained': 'HIGH',
        'stop_lost': 'HIGH',
        'frameshift_variant': 'HIGH',
        'inframe_insertion': 'MODERATE',
        'inframe_deletion': 'MODERATE',
        'deletion': 'MODERATE',
        'intergenic_region': 'MODIFIER',
        'complex': 'MODERATE',
        'unknown': 'MODIFIER',
    }
    return impact_map.get(effect, 'MODIFIER')


# ── Main annotation pipeline ─────────────────────────────────────────

def annotate_all_spdis():
    """Annotate all 500 SPDIs and write enriched S3."""
    
    print("Loading GFF3 gene index...")
    genes = load_gene_index(GFF3_FILE)
    print(f"  → {len(genes)} gene features loaded")
    
    print("Loading genome sequence from GenBank...")
    seq = load_genome_sequence(GB_FILE)
    print(f"  → {len(seq)} bp loaded")
    
    # Load existing S3
    print("Loading supplementary_table_S3.csv...")
    markers = []
    with open(RESULTS / "supplementary_table_S3.csv", newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        for row in reader:
            markers.append(row)
    print(f"  → {len(markers)} markers to annotate")
    
    # Load existing S2 annotations for cross-reference
    existing_annot = {}
    with open(RESULTS / "supplementary_table_S2.csv", newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        for row in reader:
            existing_annot[row['SPDI']] = row
    print(f"  → {len(existing_annot)} existing S2 annotations for cross-reference")
    
    # Annotate
    print("Annotating SPDIs...")
    annotated = []
    effect_counts = defaultdict(int)
    impact_counts = defaultdict(int)
    category_counts = defaultdict(int)
    
    for m in markers:
        spdi = m['SPDI']
        
        # Parse SPDI: NC_000962.3:position:ref:alt
        parts = spdi.split(':')
        if len(parts) != 4:
            print(f"  ⚠ Cannot parse SPDI: {spdi}")
            continue
        
        pos_0based = int(parts[1])
        ref = parts[2]
        alt = parts[3]
        pos_1based = pos_0based + 1  # SPDI uses 0-based, GFF3 uses 1-based
        
        # Check existing S2 annotation first
        if spdi in existing_annot:
            s2 = existing_annot[spdi]
            annotated.append({
                **m,
                'Position': s2['Position'],
                'Ref': s2['Ref'],
                'Alt': s2['Alt'],
                'Gene_name': s2['Gene'],
                'Locus_tag': s2['Locus_Tag'],
                'Effect': s2['Effect'],
                'Impact': s2['Impact'],
                'AA_Change': s2['AA_Change'],
                'Product': s2['Description'],
                'Functional_Category': s2['Functional_Category'],
            })
            effect_counts[s2['Effect']] += 1
            impact_counts[s2['Impact']] += 1
            category_counts[s2['Functional_Category']] += 1
            continue
        
        # Find gene at position
        gene_info, is_intergenic, upstream, downstream = find_gene_at_position(genes, pos_1based)
        
        if is_intergenic:
            gene_name = 'intergenic'
            locus_tag = ''
            product = 'Intergenic region'
            up_name = upstream['gene'] or upstream['locus_tag'] if upstream else '?'
            down_name = downstream['gene'] or downstream['locus_tag'] if downstream else '?'
            product = f"Intergenic ({up_name} / {down_name})"
            effect = 'intergenic_region'
            aa_change = ''
            func_cat = 'Intergenic'
        else:
            gene_name = gene_info['gene'] or gene_info['locus_tag']
            locus_tag = gene_info['locus_tag']
            product = gene_info['product']
            
            # Determine effect
            effect, aa_change = get_codon_change(seq, gene_info, pos_1based, ref, alt)
            func_cat = guess_functional_category(gene_name, product)
        
        impact = classify_impact(effect)
        
        annotated.append({
            **m,
            'Position': str(pos_1based),
            'Ref': ref,
            'Alt': alt,
            'Gene_name': gene_name,
            'Locus_tag': locus_tag,
            'Effect': effect,
            'Impact': impact,
            'AA_Change': aa_change,
            'Product': product,
            'Functional_Category': func_cat,
        })
        
        effect_counts[effect] += 1
        impact_counts[impact] += 1
        category_counts[func_cat] += 1
    
    # Write enriched S3
    output_path = RESULTS / "supplementary_table_S3_annotated.csv"
    fieldnames = ['SPDI', 'Position', 'Ref', 'Alt', 'Gene_name', 'Locus_tag',
                  'Effect', 'Impact', 'AA_Change', 'Product', 'Functional_Category',
                  'Exclusivity', 'Subset_count', 'Tier', 'Tier_name', 'Sig_type',
                  'Clades_carrying']
    
    with open(output_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction='ignore')
        writer.writeheader()
        for a in annotated:
            writer.writerow(a)
    
    print(f"\n  → Annotated S3 written to {output_path}")
    
    # Summary statistics
    print("\n" + "=" * 60)
    print("ANNOTATION SUMMARY")
    print("=" * 60)
    
    print("\nEffect distribution:")
    for effect, count in sorted(effect_counts.items(), key=lambda x: -x[1]):
        print(f"  {effect:30s} {count:4d}")
    
    print("\nImpact distribution:")
    for impact, count in sorted(impact_counts.items(), key=lambda x: -x[1]):
        print(f"  {impact:15s} {count:4d}")
    
    print("\nFunctional category distribution:")
    for cat, count in sorted(category_counts.items(), key=lambda x: -x[1]):
        print(f"  {cat:45s} {count:4d}")
    
    return annotated


if __name__ == '__main__':
    annotated = annotate_all_spdis()
    print("\nDone!")
