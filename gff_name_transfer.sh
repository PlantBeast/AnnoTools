#!/usr/bin/env bash
set -euo pipefail

#Ensure the following prerequistes are available:
# gffread for GFF3 to GTF conversion.
# gffcompare for old/new model correspondence.
# AGAT for adding attributes back into the GFF3.

OLD_GFF3="old.gff3"
NEW_GFF3="new.gff3"
PREFIX="cmp"

# 1) Convert GFF3 -> GTF for gffcompare
gffread "$OLD_GFF3" -T -o old.gtf
gffread "$NEW_GFF3" -T -o new.gtf

# 2) Compare new annotation against old reference
gffcompare -r old.gtf -o "$PREFIX" new.gtf

# outputs include:
#   cmp.tracking
#   cmp.annotated.gtf
#   cmp.stats etc.

# 3) Build naming table
python3 assign_gene_names.py \
  --old-gff3 "$OLD_GFF3" \
  --new-gff3 "$NEW_GFF3" \
  --tracking "${PREFIX}.tracking" \
  --out-tsv new_gene_names.tsv \
  --out-map name_mapping.tsv \
  --out-review manual_review.tsv \
  --name-attr Name \
  --class-codes "=" "c" "k" "j"

# 4) Add Name/naming metadata back into new GFF3
agat_sq_add_attributes_from_tsv.pl \
  --gff "$NEW_GFF3" \
  --tsv new_gene_names.tsv \
  -o new.named.gff3
