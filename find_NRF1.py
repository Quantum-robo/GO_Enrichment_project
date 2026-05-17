import re

motif_regex = re.compile(r"GCGC[ACGT]{2}GCGC", re.IGNORECASE)

motif_genes = set()
current_gene = None
total_hits = 0

with open("promoterSeq.fa", "r") as fasta:
    for line in fasta:
        line = line.strip()
        
        if line.startswith(">"):
            try:
                # Splits at '|', then splits at '::' to isolate just the gene name
                h_p = line.split("|")
                current_gene = h_p[1].split("::")[0]
            except IndexError:
                current_gene = None
        else:
            if current_gene and motif_regex.search(line):
                motif_genes.add(current_gene)
                total_hits += 1

with open("NRF1_target_genes.txt", "w") as out:
    for gene in sorted(motif_genes):
        out.write(f"{gene}\n")

print(f"Found {len(motif_genes)} genes having NRF1 motif")
print(f"Total hits: {total_hits}")