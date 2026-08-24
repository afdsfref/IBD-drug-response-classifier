#!/usr/bin/env bash
cd "$(dirname "$0")/.." || exit 1
sed -i 's/barcodes <- gsub(".*:", "", barcodes)/# full barcode kept/' scripts/pouch_immune_v2.R
sed -i 's/md <- md\[match(colnames(mtx), md$Barcodes), \]/md$cell_id <- paste0(md$orig.ident, ":", md$Barcodes); md <- md\[match(colnames(mtx), md$cell_id), \]/' scripts/pouch_immune_v2.R
sed -i 's/rownames(md) <- md$Barcodes/rownames(md) <- md$cell_id/' scripts/pouch_immune_v2.R
echo "fixed"
