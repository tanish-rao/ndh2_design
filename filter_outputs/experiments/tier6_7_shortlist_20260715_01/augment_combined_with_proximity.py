#!/usr/bin/env python3
import csv
import json
import re
from pathlib import Path

BASE = Path(__file__).resolve().parent
COMBINED_CSV = BASE / 'tier6_7_combined_summary.csv'
OUT_CSV = BASE / 'tier6_7_combined_with_proximity.csv'
PARENT_JSON = BASE.parents[2] / 'parent_info' / 'parent_results.json'
BIND_DIR = BASE.parents[2] / 'parent_info' / 'binding_sites'
REC_DIR = BASE.parents[1] / 'pipeline_results' / 'analyze_passed_outputs' / 'tier7_msa'

# Load parent pLDDT (CA)
plddt_parent_mean = None
plddt_parent_median = None
try:
    with open(PARENT_JSON) as f:
        pj = json.load(f)
    ca = (pj.get('plddt') or {}).get('ca_residues') or {}
    plddt_parent_mean = ca.get('mean')
    plddt_parent_median = ca.get('median')
except Exception:
    pass

# Load residue contact tables per ligand; also track top-10 positions
lig_contacts = {}
lig_top10 = {}
for lig in ('nadh','dhna','fad'):
    path = BIND_DIR / f'{lig}_site_residues.csv'
    pos2dat = {}
    top_positions = []
    if path.exists():
        with open(path, newline='') as f:
            r = csv.DictReader(f)
            for i, row in enumerate(r):
                try:
                    pos = int((row.get('resseq') or '').strip())
                except Exception:
                    continue
                pos2dat[pos] = {
                    'min_distance_A': row.get('min_distance_A'),
                    'contact_atom_pairs': row.get('contact_atom_pairs'),
                }
                if i < 10:
                    top_positions.append(pos)
    lig_contacts[lig.upper()] = pos2dat
    lig_top10[lig.upper()] = set(top_positions)

# Helper to extract mutation position from sequence_id like 'parent_46MK'
mut_pos_re = re.compile(r'^parent_(\d+)[A-Z]{2}$')

def get_mut_pos(seq_id: str):
    if not seq_id:
        return None
    m = mut_pos_re.match(seq_id)
    if m:
        try:
            return int(m.group(1))
        except Exception:
            return None
    return None

# Helper to extract mutation triplet like 'parent_46MK' -> (46,'M','K')
mut_triplet_re = re.compile(r'^parent_(\d+)([A-Z])([A-Z])$')
def parse_mut_triplet(seq_id: str):
    if not seq_id:
        return None
    m = mut_triplet_re.match(seq_id)
    if not m:
        return None
    try:
        return int(m.group(1)), m.group(2), m.group(3)
    except Exception:
        return None

# Load per-position recommendations detail (best AAs and score)
rec_detail = {}
rec_detail_path = REC_DIR / 'recommendations_top_positions_detailed.csv'
if rec_detail_path.exists():
    with open(rec_detail_path, newline='') as f:
        r = csv.DictReader(f)
        for row in r:
            try:
                pos = int(row.get('parent_pos') or '0')
            except Exception:
                continue
            rec_detail[pos] = {
                'best_gap_aa': (row.get('best_gap_aa') or '').strip(),
                'best_comb_aa': (row.get('best_comb_aa') or '').strip(),
                'best_fad_aa': (row.get('best_fad_aa') or '').strip(),
                'rec_score_position': row.get('score'),
                'rec_suggested_subs': row.get('suggested_subs') or '',
            }

# Read combined CSV and augment
rows = []
with open(COMBINED_CSV, newline='') as f:
    r = csv.DictReader(f)
    fieldnames = list(r.fieldnames or [])

    # Add new fields
    add_fields = [
        'parent_plddt_mean_esm150','parent_plddt_median_esm150',
        'near_NADH_top10','near_DHNA_top10','near_FAD_top10','near_any_top10',
        'mut_pos','mut_parent_aa','mut_aa',
        'NADH_min_distance_A','NADH_contact_atom_pairs',
        'DHNA_min_distance_A','DHNA_contact_atom_pairs',
        'FAD_min_distance_A','FAD_contact_atom_pairs',
        'is_best_gap_aa','is_best_comb_aa','is_best_fad_aa',
        'rec_score_position','rec_suggested_subs',
    ]
    for af in add_fields:
        if af not in fieldnames:
            fieldnames.append(af)

    for row in r:
        # Parent pLDDT reference
        row['parent_plddt_mean_esm150'] = plddt_parent_mean if plddt_parent_mean is not None else ''
        row['parent_plddt_median_esm150'] = plddt_parent_median if plddt_parent_median is not None else ''

        # Proximity flags for variants (based on mutation position)
        sid = row.get('sequence_id','')
        is_parent = str(row.get('is_parent','')).lower() in ('true','1','yes')
        if is_parent:
            row['near_NADH_top10'] = ''
            row['near_DHNA_top10'] = ''
            row['near_FAD_top10'] = ''
            row['near_any_top10'] = ''
            row['mut_pos'] = ''
            row['mut_parent_aa'] = ''
            row['mut_aa'] = ''
            for L in ('NADH','DHNA','FAD'):
                row[f'{L}_min_distance_A'] = ''
                row[f'{L}_contact_atom_pairs'] = ''
            row['is_best_gap_aa'] = ''
            row['is_best_comb_aa'] = ''
            row['is_best_fad_aa'] = ''
            row['rec_score_position'] = ''
            row['rec_suggested_subs'] = ''
        else:
            trip = parse_mut_triplet(sid)
            if trip is None:
                row['near_NADH_top10'] = ''
                row['near_DHNA_top10'] = ''
                row['near_FAD_top10'] = ''
                row['near_any_top10'] = ''
                row['mut_pos'] = ''
                row['mut_parent_aa'] = ''
                row['mut_aa'] = ''
                for L in ('NADH','DHNA','FAD'):
                    row[f'{L}_min_distance_A'] = ''
                    row[f'{L}_contact_atom_pairs'] = ''
                row['is_best_gap_aa'] = ''
                row['is_best_comb_aa'] = ''
                row['is_best_fad_aa'] = ''
                row['rec_score_position'] = ''
                row['rec_suggested_subs'] = ''
            else:
                pos, paa, naa = trip
                nadh = pos in lig_top10.get('NADH', set())
                dhna = pos in lig_top10.get('DHNA', set())
                fad  = pos in lig_top10.get('FAD',  set())
                row['near_NADH_top10'] = nadh
                row['near_DHNA_top10'] = dhna
                row['near_FAD_top10']  = fad
                row['near_any_top10']  = (nadh or dhna or fad)
                row['mut_pos'] = pos
                row['mut_parent_aa'] = paa
                row['mut_aa'] = naa
                # per-ligand contact metrics if available
                for L in ('NADH','DHNA','FAD'):
                    dat = lig_contacts.get(L, {}).get(pos)
                    row[f'{L}_min_distance_A'] = dat.get('min_distance_A') if dat else ''
                    row[f'{L}_contact_atom_pairs'] = dat.get('contact_atom_pairs') if dat else ''
                # best-AA flags and position-level recommendation fields
                det = rec_detail.get(pos, {})
                row['is_best_gap_aa'] = (naa == det.get('best_gap_aa')) if det else ''
                row['is_best_comb_aa'] = (naa == det.get('best_comb_aa')) if det else ''
                row['is_best_fad_aa'] = (naa == det.get('best_fad_aa')) if det else ''
                row['rec_score_position'] = det.get('rec_score_position') if det else ''
                row['rec_suggested_subs'] = det.get('rec_suggested_subs') if det else ''
        rows.append(row)

with open(OUT_CSV, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    for row in rows:
        w.writerow(row)

print('WROTE', OUT_CSV)
