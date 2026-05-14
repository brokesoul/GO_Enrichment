import re

# NRF1 motif: GCGC followed by 2 bases, then GCGC
motif_regex = re.compile(r"GCGC[ACGT]{2}GCGC", re.IGNORECASE)

fa_file = "promoter_sequences.fa"
result_file = "nrf1_genes.txt"

matched_genes = set()
gene_name = None
hit_count = 0

with open(fa_file) as fin:
    for row in fin:
        row = row.strip()

        if row.startswith(">"):
            # Header example:
            # >chr1@11869-11870|DDX11L2::chr1:11369-11870(+)
            try:
                gene_name = row.split("|")[1].split("::")[0]
            except IndexError:
                gene_name = None
            continue

        # Search motif in sequence lines
        if gene_name and motif_regex.search(row):
            matched_genes.add(gene_name)
            hit_count += 1

# Write unique gene names in sorted order
with open(result_file, "w") as fout:
    for name in sorted(matched_genes):
        fout.write(f"{name}\n")

print(f"Found {len(matched_genes)} unique genes with NRF1 motif")
print(f"Total hits: {hit_count}")