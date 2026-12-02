#!/usr/bin/env bash
# -------------------------------
# Prepares the SIDLE reconstruction for PICRUSt2.
# Written by Karla Ruiz and released under the MIT license. 
# Human Technopole. National Facility for Data Handling and Analysis - IU2 OMICS
# -------------------------------
# 

RECON_TABLE="$1"
REF_FASTA="$2"

# Table: biom TSV, line 1 is a comment, line 2 the header. Rename features to F1..Fn and keep the mapping: new_id, SIDLE feature ID, representative reference ID.
awk -F'\t' -v OFS='\t' -v map="feature_map.tsv" '
    NR == 1 { next }
    NR == 2 { print; print "new_id", "sidle_id", "representative" > map; next }
    { n++; rep = $1; sub(/\|.*/, "", rep)
      print "F" n, $1, rep > map
      $1 = "F" n; print }' "$RECON_TABLE" > table.tsv

# Sequences: the representative of each feature from the reference, header = new_id
awk -v map="feature_map.tsv" '
    BEGIN { while ((getline line < map) > 0) {
                split(line, f, "\t"); if (f[1] != "new_id") id[f[3]] = f[1] } }
    /^>/  { name = substr($1, 2); keep = (name in id); if (keep) print ">" id[name]; next }
    keep  { print }' "$REF_FASTA" > features.fna

# Every feature must have its sequence, otherwise PICRUSt2 drops it silently
n_feat=$(( $(wc -l < feature_map.tsv) - 1 ))
n_seq=$(grep -c '^>' features.fna || true)
[[ "$n_seq" -eq "$n_feat" ]] || { echo "sequences found for $n_seq of $n_feat features" >&2; exit 1; }
