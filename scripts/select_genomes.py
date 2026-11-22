import os
#!/usr/bin/env python3
"""Select pilot (~50) and full (~2,400) phylogenetically diverse GTDB genome panels
for systematic scanning of exotic coding/translation behaviors."""

import csv
import gzip
from collections import defaultdict

BAC_META = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/gtdb/bac120_metadata.tsv.gz")
ARC_META = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/gtdb/ar53_metadata.tsv.gz")
PILOT_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/pilot_panel.tsv")
FULL_OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/full_panel.tsv")

LVL_SCORE = {'Complete Genome': 3, 'Chromosome': 2, 'Scaffold': 1, 'Contig': 0}

def parse_gtdb(path, domain):
    rows_by_acc = {}
    orders = defaultdict(list)
    fams = defaultdict(list)
    with gzip.open(path, 'rt') as f:
        r = csv.DictReader(f, delimiter='\t')
        for row in r:
            gc_acc = row['ncbi_genbank_assembly_accession']
            if not gc_acc or gc_acc == 'none':
                continue
            try:
                comp = float(row['checkm2_completeness']) if row['checkm2_completeness'] != 'none' else float(row['checkm_completeness'])
                cont = float(row['checkm2_contamination']) if row['checkm2_contamination'] != 'none' else float(row['checkm_contamination'])
                n50 = int(row['n50_contigs'])
                size = int(row['genome_size'])
                cd = float(row['coding_density'])
                pc = int(row['protein_count'])
                cb = int(row['coding_bases'])
                mean_aa = (cb / 3.0) / pc if pc > 0 else 0.0
                gc = float(row['gc_percentage'])
                trna_aa = int(row['trna_aa_count']) if row['trna_aa_count'] != 'none' else -1
            except Exception:
                continue
            tax = row['gtdb_taxonomy'].split(';')
            if len(tax) < 7:
                continue
            rec = {
                'domain': domain,
                'gtdb_acc': row['accession'],
                'ncbi_acc': gc_acc,
                'asm_name': row['ncbi_assembly_name'],
                'asm_level': row['ncbi_assembly_level'],
                'genome_cat': row['ncbi_genome_category'],
                'comp': comp,
                'cont': cont,
                'n50': n50,
                'size': size,
                'gc': gc,
                'coding_density': cd,
                'mean_aa': mean_aa,
                'trna_aa': trna_aa,
                'ncbi_table': row['ncbi_translation_table'],
                'phylum': tax[1],
                'class': tax[2],
                'order': tax[3],
                'family': tax[4],
                'genus': tax[5],
                'species': tax[6],
                'taxonomy': row['gtdb_taxonomy'],
                'is_rep': row['gtdb_representative'] == 't',
            }
            # Keep specific control genomes even if not rep
            if gc_acc == 'GCA_963931445.1':
                rows_by_acc[gc_acc] = rec
            if not rec['is_rep']:
                continue
            rows_by_acc[gc_acc] = rec
            if comp >= 85 and cont <= 5 and n50 >= 15000 and size <= 15_000_000:
                orders[tax[3]].append(rec)
                fams[tax[4]].append(rec)
    return rows_by_acc, orders, fams

def rank_key(rec):
    # Prefer Complete/Chromosome, high completeness, high N50, low contamination, moderate size
    return (
        LVL_SCORE.get(rec['asm_level'], 0),
        1 if rec['comp'] >= 95 else (0 if rec['comp'] >= 90 else -1),
        min(rec['n50'], 2_000_000),
        rec['comp'],
        -rec['cont'],
    )

def write_panel(path, records):
    cols = [
        'tier', 'domain', 'ncbi_acc', 'gtdb_acc', 'asm_name', 'asm_level', 'genome_cat',
        'comp', 'cont', 'n50', 'size', 'gc', 'coding_density', 'mean_aa', 'trna_aa',
        'ncbi_table', 'phylum', 'class', 'order', 'family', 'genus', 'species', 'taxonomy'
    ]
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        for r in records:
            w.writerow(r)

def main():
    bac_all, bac_ord, bac_fam = parse_gtdb(BAC_META, 'Bacteria')
    arc_all, arc_ord, arc_fam = parse_gtdb(ARC_META, 'Archaea')

    full = []
    seen = set()

    def add(rec, tier):
        if rec['ncbi_acc'] in seen:
            return False
        seen.add(rec['ncbi_acc'])
        r2 = dict(rec)
        r2['tier'] = tier
        full.append(r2)
        return True

    # 1. Positive Controls
    if 'GCA_963931445.1' in bac_all:
        add(bac_all['GCA_963931445.1'], 'control_TANB77_CGG_frameshift')
    # Find controls: Mycoplasmataceae, Gracilibacteria/Absconditabacterales, Myxococcales, Buchnera, Methanosarcinaceae, Nriv7
    control_queries = [
        ('control_Mycoplasma_UGA_Trp', bac_all, lambda r: r['genus'] == 'g__Mycoplasma' and r['asm_level'] == 'Complete Genome'),
        ('control_Gracilibacteria_UGA_Gly', bac_all, lambda r: r['class'] == 'c__Gracilibacteria' and r['comp'] >= 90 and r['n50'] >= 50000),
        ('control_Absconditabacteria_UGA_Gly', bac_all, lambda r: r['order'] == 'o__Absconditabacterales' and r['comp'] >= 90 and r['n50'] >= 50000),
        ('control_Buchnera_polyA_slip', bac_all, lambda r: r['genus'] == 'g__Buchnera' and r['asm_level'] == 'Complete Genome'),
        ('control_Myxococcota', bac_all, lambda r: r['phylum'] == 'p__Myxococcota' and r['family'] == 'f__Myxococcaceae' and r['asm_level'] == 'Complete Genome'),
        ('control_Nriv7_weird_Myco', bac_all, lambda r: r['family'] == 'f__Nriv7' and r['comp'] >= 85),
        ('control_Methanosarcina_Pyl', arc_all, lambda r: r['genus'] == 'g__Methanosarcina' and r['asm_level'] == 'Complete Genome'),
        ('control_Nanoarchaeum_split', arc_all, lambda r: r['phylum'] == 'p__Nanoarchaeota' and r['comp'] >= 85 and r['n50'] >= 50000),
        ('control_Asgard_Loki', arc_all, lambda r: r['phylum'] == 'p__Asgardarchaeota' and r['comp'] >= 90 and r['n50'] >= 50000),
        ('control_Thermoproteota_BHB', arc_all, lambda r: r['genus'] == 'g__Sulfolobus' and r['asm_level'] == 'Complete Genome'),
    ]
    for label, pool, pred in control_queries:
        cands = [r for r in pool.values() if pred(r)]
        if cands:
            best = max(cands, key=rank_key)
            add(best, label)

    # 2. All HQ Archaeal families (494)
    for fam in sorted(arc_fam):
        best = max(arc_fam[fam], key=rank_key)
        add(best, 'archaea_family_rep')

    # 3. All HQ Bacterial orders (1821)
    for ord_t in sorted(bac_ord):
        best = max(bac_ord[ord_t], key=rank_key)
        add(best, 'bacteria_order_rep')

    # 4. Extra anomalous-coding bacterial families (median mean_aa < 255 or coding_density < 82 or trna_aa < 15)
    weird_extras = []
    for fam, lst in bac_fam.items():
        if any(r['family'] == fam for r in full):
            continue
        med_aa = sorted(x['mean_aa'] for x in lst)[len(lst)//2]
        med_cd = sorted(x['coding_density'] for x in lst)[len(lst)//2]
        med_trna = sorted(x['trna_aa'] for x in lst)[len(lst)//2]
        if med_aa < 245 or med_cd < 80 or (med_trna >= 0 and med_trna < 14 and len(lst) >= 2):
            best = max(lst, key=rank_key)
            weird_extras.append((med_aa, med_cd, best))
    weird_extras.sort(key=lambda x: (x[0], x[1]))
    for _, _, best in weird_extras[:200]:
        add(best, 'bacteria_anomalous_fam')

    write_panel(FULL_OUT, full)

    # Pilot panel: all controls + 20 diverse archaeal phyla + 25 diverse bacterial phyla (preferring uncultured/weird/complete)
    pilot = [r for r in full if r['tier'].startswith('control_')]
    pilot_seen = {r['ncbi_acc'] for r in pilot}

    arc_phyla = set()
    for r in full:
        if r['domain'] == 'Archaea' and r['ncbi_acc'] not in pilot_seen and r['phylum'] not in arc_phyla:
            arc_phyla.add(r['phylum'])
            pilot.append(r)
            pilot_seen.add(r['ncbi_acc'])
            if len(arc_phyla) >= 15:
                break

    bac_phyla = set()
    # Include some Patescibacteria, Myxococcota, Bacillota, Pseudomonadota, Bacteroidota, Actinomycetota, Cyanobacteriota, Spirochaetota, etc.
    for r in full:
        if r['domain'] == 'Bacteria' and r['ncbi_acc'] not in pilot_seen and r['phylum'] not in bac_phyla and r['size'] < 6_000_000:
            bac_phyla.add(r['phylum'])
            pilot.append(r)
            pilot_seen.add(r['ncbi_acc'])
            if len(bac_phyla) >= 25:
                break

    write_panel(PILOT_OUT, pilot)
    print(f"Pilot panel: {len(pilot)} genomes -> {PILOT_OUT}")
    print(f"Full panel:  {len(full)} genomes -> {FULL_OUT}")
    from collections import Counter
    print("Full panel tiers:", Counter(r['tier'] for r in full))

if __name__ == '__main__':
    main()
