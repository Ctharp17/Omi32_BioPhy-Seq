### count variants after optionally deduplicating UMIs to account for PCR bias
## Controlled by config flag deduplicate_umis (true = drop duplicate UMI+barcode pairs;
## false = count every genotype-assigned read). Then count antibody variants per bin.

import pandas as pd
import numpy as np

reads_df = pd.read_csv(snakemake.input.tsv, sep='\t', dtype=dict(geno='str'))

dedup = snakemake.config.get('deduplicate_umis', True)

if dedup:
    counted_reads = reads_df.drop_duplicates(subset=['UMI', 'barcode'], keep='first')
else:
    counted_reads = reads_df

counts_per_geno = (
    counted_reads
    .assign(count=1)
    .groupby('geno', as_index=True)['count']
    .sum()
    .sort_values(ascending=False)
    .to_frame()
)

# Write to file
counts_per_geno.to_csv(snakemake.output.tsv, sep='\t')

num_reads = len(reads_df)
num_counted = len(counted_reads)
num_dropped = num_reads - num_counted

# Write stats
(pd.DataFrame({
    'sample' : [snakemake.wildcards.sample],
    'num_reads' : [num_reads],
    'num_unique_UMIs' : [num_counted],
    'num_reads_dropped' : [num_dropped],
    'frac_reads_dropped' : [num_dropped / num_reads] if num_reads != 0 else np.nan,
    'num_genos_seen' : [len(counts_per_geno)]
})
 .set_index('sample')
 .to_csv(snakemake.output.stats, sep='\t')
)
