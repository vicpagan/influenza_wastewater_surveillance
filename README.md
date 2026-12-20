# influenza_wastewater_surveillance

Estimates the relative proportions of influenza strains in a wastewater sequencing sample.

Reads are aligned to the non-imputed sequences of all strains, projected onto a multiple sequence alignment (MSA) of known influenza genomes, and compared against every strain in the MSA. An expectation–maximization (EM) mixture model then estimates what proportion of the sample each strain makes up.

## Quick start

This runs the program on the small synthetic example in `example/` and takes a few seconds. You need a C compiler with OpenMP (such as GCC), zlib, and Bowtie2 on your `PATH` (for example `conda install -c bioconda bowtie2`).

```bash
git clone https://github.com/vicpagan/influenza_wastewater_surveillance.git
cd influenza_wastewater_surveillance

# 1. build
make -C eliminate_strains

# 2. run on the example
mkdir -p example/run/indexes example/run/output example/run/working
./eliminate_strains/eliminate_strains \
  -i example/msa.fasta \
  -p example/positions.txt \
  -g example/sequences.fasta \
  -b example/run/indexes \
  -P -1 example/reads_R1.fastq -2 example/reads_R2.fastq \
  -o example/run/output -w example/run/working

# 3. look at the result
head -4 example/run/output/proportions.csv
```

The example sample is 1,200 read pairs drawn from three of the panel's 24 strains: half from `A03`, 30% from `A06` and 20% from `C02` (`example/truth.tsv`). The program should give those shares back, with every other strain at practically zero:

```csv
names.arg,p
"A03",0.50000000000088851
"A06",0.29999999999911142
"C02",0.19999999999999996
```

The last digits can differ between machines and with `-t`. `A03` and `A06` are two strains of the same lineage, about 4% apart, so this also shows the program telling close strains apart.

The example's sequences are made up, not influenza, but the files have the layout of a real panel:

| File | What it holds |
|---|---|
| `msa.fasta` | The imputed alignment: 24 strains in three lineages, 2,000 columns, no gaps |
| `sequences.fasta` | Each strain's own (non-imputed) sequence |
| `positions.txt` | For each strain, the MSA column of each base of its own sequence |
| `reads_R1.fastq`, `reads_R2.fastq` | The sample: 2 × 150-base read pairs with 0.5% sequencing errors |
| `truth.tsv` | The shares the reads were drawn in |

As in a real panel, most strains lack a base of their own in some columns: other strains have an insertion there, or the start, the end or a stretch of the genome was not sequenced. The MSA fills those columns with the base of the most similar strain that has one (2.3% of all MSA bases; 108 columns for `A03`, 90 for `A06`, 20 for `C02`).

To run on real data, replace the four inputs with your own (see [Inputs](#inputs)).

## How it works

`eliminate_strains` runs these steps in order:

1. **Read the MSA.** Loads every strain's aligned sequence and name.
2. **Align reads with Bowtie2.** Builds one Bowtie2 index of every strain's non-imputed sequence (`-g`) in `<bowtie2-indexes-dir>/non_imputed_sequences_index` if one doesn't exist yet, then aligns the reads with `bowtie2`, writing `<working-dir>/aligned_reads.sam`. Only the best alignment of each read is reported.
3. **Read the SAM file and drop unaligned reads.** A read (or read pair) is dropped only if it failed to align. For paired reads, a pair counts as aligned if either mate is mapped; when only one mate maps, that mate's bases are still used.
4. **Locate the reference strains.** The reference strains are the strains that the reads aligned to. For each one, loads its base-to-column map from the positions file (`-p`).
5. **Build the mismatch matrix.** For each read, its alignment is projected onto MSA columns through its reference strain, and its mismatches against every strain in the MSA are counted.
6. **Group indistinguishable strains.** Strains whose mismatch counts are identical across every read cannot be told apart by this sample, so they are merged into a single `Group N`.
7. **Estimate proportions with EM.** Each read's likelihood under strain *j* is

   L<sub>ij</sub> = ε<sup>m<sub>ij</sub></sup> · (1 − ε)<sup>b<sub>i</sub> − m<sub>ij</sub></sup>

   where m<sub>ij</sub> is the read's mismatch count against strain *j*, b<sub>i</sub> is its number of aligned bases, and ε is the error rate (`-e`). EM, accelerated with SQUAREM and parallelized with OpenMP, finds the strain proportions that maximize the total likelihood. It runs once, starting from each strain's share of the summed likelihoods.
8. **Optional likelihood-ratio test** (`-l`). For the top `-z` strains, refits the model without each strain and reports a log-likelihood ratio measuring how much that strain is needed.

## Requirements

- **C compiler with OpenMP**, such as GCC.
- **zlib** (`-lz`). All input files may be gzip-compressed.
- **Bowtie2**. `bowtie2` and `bowtie2-build` must be on your `PATH`.

## Building

```bash
cd eliminate_strains
make
make debug
make clean
```

## Inputs

| Input | Flag | Format |
|---|---|---|
| MSA | `-i` | FASTA. Every sequence must be on **a single line**, all sequences must be the same length, and each line must be under 30,000 characters. |
| Positions file | `-p` | For each strain, a header line `>STRAIN` followed by one line of comma-separated integers: the MSA column index of each base of that strain's non-imputed sequence, in order. The number of entries must equal the non-imputed sequence length. |
| Non-imputed sequences | `-g` | One FASTA file with the non-imputed sequence of every strain. Each header must be the strain name, as in the positions file. It is only read to build the Bowtie2 index. |
| Bowtie2 index | `-b` | A directory for `non_imputed_sequences_index.1.bt2` and the other index files. A missing index is built automatically from the `-g` file, but the directory must already exist. An existing index is used as it is, so delete it after changing the `-g` file. |
| Reads | `-1`/`-2` or `-0` | FASTQ by default, or FASTA with `-a`. Use `-P` with `-1` and `-2` for paired-end reads, or `-0` for single-end reads. |

## Usage

```bash
./eliminate_strains \
  -i msa.fasta \
  -p strain_positions.txt \
  -g non_imputed_sequences.fasta \
  -b bowtie2_indexes \
  -P \
  -1 forward_reads.fastq \
  -2 reverse_reads.fastq \
  -w working \
  -o output \
  -m 250000 \
  -t 32
```

### Options

| Short | Long | Argument | Default | Description |
|---|---|---|---|---|
| `-i` | `--MSA-filepath` | file | required | MSA of influenza strains (FASTA) |
| `-p` | `--non-imputed-positions-filepath` | file | required | Base-to-MSA-column map for each strain |
| `-g` | `--non-imputed-sequences-filepath` | file | required | FASTA of the non-imputed sequence of every strain |
| `-b` | `--bowtie2-indexes-dir` | dir | required | Directory of the Bowtie2 index, built if missing |
| `-P` | `--paired` | | off | Reads are paired-end |
| `-1` | `--forward-end-filepath` | file | | Forward reads (paired-end) |
| `-2` | `--reverse-end-filepath` | file | | Reverse reads (paired-end) |
| `-0` | `--single-end-filepath` | file | | Reads (single-end) |
| `-a` | `--fasta` | | FASTQ | Reads are FASTA |
| `-o` | `--output-dir` | dir | `.` | Where output files are written |
| `-w` | `--working-dir` | dir | `.` | Where the SAM file is written |
| `-m` | `--max-num-reads` | int | 100000 | Stop with an error if more aligned reads than this remain (see below) |
| `-e` | `--EM-error` | decimal | 0.005 | Error rate ε used in the EM likelihood, between 0.001 and 1 |
| `-t` | `--cores` | int | 1 | Number of threads |
| `-l` | `--llr` | | off | Run the per-strain likelihood-ratio test |
| `-z` | `--num-top-strains-llr` | int | 10 | Number of top strains to compute the LLR for |
| `-n` | `--no-read-sam` | | off | Currently has no effect |
| `-d` | `--print-mismatch-matrix` | | off | Also write the mismatch matrix to the output directory |
| `-v` | `--verbose` | | off | Show Bowtie2's own output instead of running it with `--quiet` |
| `-h` | `--help` | | | Print usage |

## Outputs

All output files go to the `-o` directory and are overwritten on every run.

**`proportions.csv`** lists every strain or group with its estimated proportion, sorted from highest to lowest:

```csv
names.arg,p
"STRAIN_1",0.412
"Group 0",0.301
"STRAIN_2",0.287
```

**`unidentifiable_strains.txt`** lists the members of each `Group N`, meaning the strains whose mismatches are exactly the same across all reads:

```
Group 0:
STRAIN_3
STRAIN_4
```

**`per_strain_llr.csv`** is written only with `-l`. It has the columns `names.arg,p,llr` for the top `-z` strains.

The working directory also keeps the `aligned_reads.sam` file from the most recent run.

## Memory footprint

Peak usage is roughly **12 bytes × reads × strains**. Grouping unidentifiable strains shrinks the matrices, so real usage is often lower. Use `-m` to keep runs within your machine's memory.

## Known limitations

- **`-m` is a hard limit.** If more aligned reads remain than `-m` allows, the program stops with `Error: Too many aligned reads!`.
- **Single-line FASTA only.** The MSA must have each sequence on one line. Wrapped sequences are read incorrectly.
- **`-n/--no-read-sam`** is accepted but does nothing yet.

## Repository layout

| File | Purpose |
|---|---|
| `eliminate_strains.c` | Entry point; runs the pipeline steps in order |
| `options.c` | Command-line parsing |
| `msa.c` | Reads the MSA |
| `bowtie_alignment.c` | Builds the Bowtie2 index and runs the alignment |
| `sam.c` | Reads the SAM file and drops reads that did not align |
| `align_references.c` | Finds the reference strains (the strains the reads aligned to) and loads their column maps |
| `build_mismatch_matrix.c` | Counts each read's mismatches against every strain |
| `calculate_proportions.c` | Groups strains, builds likelihoods, runs EM, writes outputs |
| `external/covid_em.c` | EM update, log-likelihood and SQUAREM routines |
| `external/hashmap.c` | Hash map by David Leeds (MIT license), used to group strains |
| `file_utils.c` | File path helpers |
| `clean_reads.c` | Compiled but not currently called |

## License

GNU General Public License v3.0. See `LICENSE`.