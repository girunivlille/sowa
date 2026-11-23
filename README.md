# SOWA

Alignment-free and de novo reordering DNA sequences (FASTA/FASTQ) for a better compression by all-purpose compressors (gzip, zstd..)

## Installation
```
git clone https://github.com/girunivlille/sowa
cd sowa
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

## Usage
```
RUSTFLAGS="-C target-cpu=native" cargo run --release -- --reads-in input_file.fasta --reads-out output_file.fasta
```

### Mandatory parameters
#### Input

SOWA takes as input either a FASTA or FASTQ file (`--reads-in`). Optionally they can be compressed with gzip (however we do not recommend this as random access is costly in gzipped files).

#### Output

SOWA produces as output a file of the same type as the input (ie. FASTA output when input was FASTA, FASTQ.gz when input was FASTQ.gz, etc.), whose name is defined with `-reads-out`.

### Optional parameters

#### Advanced algorithm parameters

- `--k` defines the k-mer size to use for the anchors selected for sorting. This size should not be too small for the anchors to be (ideally) unique in the genome.
- `--mean-nb-kmers-per-read`: if all k-mers were uniformly sampled along the genome, only 2 k-mers per read would be enough. As this is not the case, we need to oversample, however this oversampling shouuld be independent of the data and this value should be considered as a constant.

#### Additional outputs

SOWA can optionally output additional TSV files showing statistics on the data:

- `--nb-kmers-stats` produces a TSV file with several fields:
  - `total_kmers_counted`: the total number of sampled k-mers counted in the second phase (k-mers used as anchors when above the abundance threshold)
  - `min_abundance`: the threshold used to distinguish erroneous k-mers from sampled solid k-mers
  - `nb_inf_min_abundance`: the number of k-mers considered as erroneous with the `min_abundance` threshold
  - `nb_sup_min_abundance`: the number of k-mers considered as solid
  - `nb_selected_kmers`: the number of k-mers chosen as anchors among the solid sampled k-mers used for sorting the reads (obviously this number cannot be larger than the previous one)
  - `mean_abundance`: the average abundance among the sampled solid k-mers
  - `median_abundance`: the median abundance among the sampled solid k-mers
- `--buckets-stats` produces a TSV file about the buckets:
  - `bucket_id`: the k-mer used as an identifier of the bucket
  - `nb_reads`: the number of reads belonging to this bucket (meaning this k-mer appears in those reads but more reads may also have this k-mer)
  - `comp_num`: the component number the bucket belongs to, buckets belonging to a same component could be chained together (potentially indirectly)
- `--filtered-kmers-in-reads-stats`: a one column file giving the number of sampled solid k-mers for each read, in the same order as the original read file.

