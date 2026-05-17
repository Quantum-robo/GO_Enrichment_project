import sys

allowed_chromosomes = {
    '1', '2', '3', '4', '5', '6', '7', '8', '9', '10',
    '11', '12', '13', '14', '15', '16', '17', '18', '19',
    '20', '21', '22', 'X', 'Y',
    'chr1', 'chr2', 'chr3', 'chr4', 'chr5', 'chr6', 'chr7', 'chr8', 'chr9', 'chr10',
    'chr11', 'chr12', 'chr13', 'chr14', 'chr15', 'chr16', 'chr17', 'chr18', 'chr19',
    'chr20', 'chr21', 'chr22', 'chrX', 'chrY'
}

is_header = True

for line in sys.stdin:
    if is_header:
        sys.stdout.write(line)
        is_header = False
        continue

    columns = line.strip('\n').split('\t')
    
    # Check the 5th column (index 4) for the chromosome name
    if len(columns) > 4 and columns[4] in allowed_chromosomes:
        sys.stdout.write(line)