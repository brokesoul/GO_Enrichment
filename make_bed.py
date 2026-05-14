import gzip

src_file = "human_gene_annotation.tsv.gz"
bed_file = "tss.bed"

written_count = 0
skipped_count = 0

with gzip.open(src_file, "rt") as fin, open(bed_file, "w") as fout:
    # Read and ignore header row
    col_names = fin.readline().strip().split("\t")

    for row in fin:
        fields = row.strip().split("\t")

        # Ensure expected columns exist
        if len(fields) < 8:
            skipped_count += 1
            continue

        # Extract required information
        chr_name = "chr" + fields[4]
        strand_dir = fields[5]
        gene_name = fields[6]
        tss_pos = fields[7]

        # Ignore incomplete rows
        if not gene_name.strip() or not chr_name.strip():
            skipped_count += 1
            continue

        try:
            tss_start = int(tss_pos)
        except ValueError:
            skipped_count += 1
            continue

        # BED format uses start/end coordinates
        tss_stop = tss_start + 1

        record_name = f"{chr_name}@{tss_start}-{tss_stop}|{gene_name}"

        fout.write(
            f"{chr_name}\t{tss_start}\t{tss_stop}\t{record_name}\t.\t{strand_dir}\n"
        )

        written_count += 1

print(f"Done! Written: {written_count} entries, Skipped: {skipped_count}")
print(f"BED file saved to: {bed_file}")