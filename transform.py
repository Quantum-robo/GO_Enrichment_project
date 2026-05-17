import sys
sys.stdin.readline()

# The exact column locations based on your file
col_chr = 4      # chromosome_name
col_strand = 5   # strand
col_gene = 6     # external_gene_name
col_tss = 7      # transcription_start_site

for line in sys.stdin:
    cols = line.strip('\n').split('\t')
    
    # Skip broken rows
    if len(cols) <= max(col_chr, col_tss, col_strand, col_gene):
        continue

    chrom = cols[col_chr].strip()
    if not chrom.startswith('chr'):
        chrom = f"chr{chrom}"

    tss = cols[col_tss].strip()

    try:
        tss_plus_1 = str(int(tss) + 1)
    except ValueError:
        continue # Skip if TSS isn't a valid number

    strand_val = str(cols[col_strand]).strip()
    strand = '+' if strand_val == '1' else '-'

    gene = cols[col_gene].strip()

    name_col = f"{chrom}@{tss}-{tss_plus_1}|{gene}"

    sys.stdout.write(f"{chrom}\t{tss}\t{tss_plus_1}\t{name_col}\t.\t{strand}\n")