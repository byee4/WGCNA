#!/usr/bin/env bash
# make_tx2gene.sh - Generate tx2gene mapping from Ensembl GTF
# One-shot script to produce assets/tx2gene/GRCh38_v110.tsv.gz
#
# Usage: bash make_tx2gene.sh [GTF_URL_OR_PATH]
#
# Default: downloads GRCh38.110 GTF from Ensembl FTP.
# Requires: python3, gzip, awk, curl

set -euo pipefail

ENSEMBL_VERSION=${ENSEMBL_VERSION:-110}
ORGANISM=${ORGANISM:-Homo_sapiens}
BUILD=${BUILD:-GRCh38}
OUTPUT_DIR=${OUTPUT_DIR:-$(dirname "$0")}
OUTPUT_FILE="${OUTPUT_DIR}/${BUILD}_v${ENSEMBL_VERSION}.tsv.gz"
CHECKSUMS_FILE="${OUTPUT_DIR}/CHECKSUMS"

GTF_URL="https://ftp.ensembl.org/pub/release-${ENSEMBL_VERSION}/gtf/${ORGANISM,,}/${ORGANISM}.${BUILD}.${ENSEMBL_VERSION}.gtf.gz"

echo "==> Downloading GTF (Ensembl v${ENSEMBL_VERSION})"
TMP_GTF=$(mktemp /tmp/ensembl_XXXXX.gtf.gz)
curl -fL "${GTF_URL}" -o "${TMP_GTF}"

echo "==> Extracting tx_id, gene_id, gene_name from GTF"
TMP_TSV=$(mktemp /tmp/tx2gene_XXXXX.tsv)

python3 - <<'PYEOF' "${TMP_GTF}" "${TMP_TSV}"
import sys, gzip, re

gtf_file = sys.argv[1]
out_file = sys.argv[2]
written = 0

def parse_attr(attr_str, key):
    m = re.search(rf'{key} "([^"]+)"', attr_str)
    return m.group(1) if m else None

with gzip.open(gtf_file, 'rt') as f_in, open(out_file, 'w') as f_out:
    f_out.write("tx_id\tgene_id\tgene_symbol\n")
    for line in f_in:
        if line.startswith('#'):
            continue
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 9 or fields[2] != 'transcript':
            continue
        attrs = fields[8]
        tx_id = parse_attr(attrs, 'transcript_id')
        gene_id = parse_attr(attrs, 'gene_id')
        gene_name = parse_attr(attrs, 'gene_name')
        if tx_id and gene_id and gene_name:
            f_out.write(f"{tx_id}\t{gene_id}\t{gene_name}\n")
            written += 1

print(f"Wrote {written} transcript -> gene mappings", file=sys.stderr)
PYEOF

echo "==> Compressing output"
gzip -c "${TMP_TSV}" > "${OUTPUT_FILE}"
rm -f "${TMP_GTF}" "${TMP_TSV}"

# Check row count (AC-4: >= 60,000 rows)
ROW_COUNT=$(zcat "${OUTPUT_FILE}" | tail -n +2 | wc -l)
echo "Transcript-gene rows: ${ROW_COUNT}"
if [[ "${ROW_COUNT}" -lt 60000 ]]; then
    echo "WARNING: Expected >= 60,000 rows, got ${ROW_COUNT}"
fi

# Record SHA256 checksum (AC-4)
SHA256=$(shasum -a 256 "${OUTPUT_FILE}" | awk '{print $1}')
echo "${SHA256}  ${BUILD}_v${ENSEMBL_VERSION}.tsv.gz" > "${CHECKSUMS_FILE}"
echo "SHA256: ${SHA256}"
echo "Written to: ${OUTPUT_FILE}"
echo "Checksum saved to: ${CHECKSUMS_FILE}"
