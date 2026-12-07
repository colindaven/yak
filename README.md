# yak

`yak` is a fast, multithreaded C command-line tool for counting, comparing, and inspecting k-mers in FASTA/FASTQ data. It builds compact k-mer hash tables for sequence-quality evaluation, assembly assessment, trio binning, sex-chromosome analysis, error detection, and k-mer set operations.

The upstream project is [lh3/yak](https://github.com/lh3/yak); this fork is MIT-licensed and tracks the same core implementation.

## What it does

Typical workflows include:

- Count k-mers in reads or assemblies and save the resulting table as a `.yak` file.
- Build separate tables for paternal, maternal, or other sample-specific k-mers.
- Estimate read or assembly quality values (QV) from k-mer support.
- Compare assembly k-mers with read k-mers or compare two k-mer sets.
- Print k-mers, subtract/intersect tables, and recount known k-mers in new sequences.
- Bin contigs or reads by paternal/maternal k-mer support.
- Find likely sequencing errors and sex-chromosome-specific haplotype k-mers.

## Requirements

- A C compiler (`gcc` or compatible)
- `make`
- `zlib`
- POSIX/Linux or a Unix-like environment
- Perl, only for `misc/groupxy.pl`
- Node.js-compatible `k8`/JavaScript runtime, only for `misc/test-qv.js` (experimental auxiliary script)

The Makefile links with `-lz` and optionally enables AddressSanitizer with `make asan`.

## Build

From the repository root:

```sh
make
./yak version
```

A successful build creates the `yak` executable. Clean the build with:

```sh
make clean
```

To build with AddressSanitizer:

```sh
make asan
```

## Commands

Run `yak` with no arguments to print the command list.

### `yak count`

Build a k-mer count table from FASTA/FASTQ (plain or gzip-compressed) data.

```text
Usage: yak count [options] <in.fa> [in.fa]

-k INT     k-mer size [31]
-p INT     prefix length [10]
-b INT     Bloom filter size: 2**INT bits; 0 disables it [37]
-H INT     number of Bloom filter hash functions [4]
-t INT     worker threads [32]
-o FILE    dump the count hash table to FILE
-K INT     input chunk size [100m]
```

Example:

```sh
yak count -b37 -t32 -k31 -o asm.yak asm.fa.gz
```

Important behavior:

- `-p` must be at least 10 (`YAK_COUNTER_BITS`).
- `-k` must be less than 64.
- Counts are inexact for `k >= 32`; the normal range is `k <= 31`.
- `-b37` is the documented starting point for human sequencing reads.
- With a second input file and Bloom filtering, the first file is treated as candidate k-mers and the second as supporting reads.

### `yak recount`

Recount k-mers from an existing `.yak` table in a FASTA/FASTQ file and write an updated table.

```text
Usage: yak recount [-o <out.yak>] <kmer.yak> <seq.fa>
```

Example:

```sh
yak recount -o recount.yak known.kmers.yak reads.fa.gz
```

The output defaults to stdout for `-o -` if explicitly selected.

### `yak cntasm`

Count k-mers across multiple assemblies or samples and merge the counts into one table.

```text
Usage: yak cntasm [options] <in1.fa> [in2.fa [...]]

-k INT     k-mer size [31]
-c INT     minimum count [1]
-x INT     maximum count [1]
-p INT     prefix length [10]
-r         resize before merging
-t INT     worker threads [32]
-e INT     exclude k-mers absent from this many samples [0]
-s INT     shrink every INT samples [10]
-K INT     input chunk size [1.9g]
-i FILE    input k-mer dump
-o FILE    output k-mer dump
```

Example:

```sh
yak cntasm -o across-samples.yak sample1.fa.gz sample2.fa.gz sample3.fa.gz
```

If the input and output paths are identical, the input table is overwritten after it is loaded.

### `yak subtract`

Remove k-mers in the second `.yak` table from the first table.

```text
Usage: yak subtract [options] <in1.yak> <in2.yak>

-t INT     worker threads [8]
-o FILE    output file [-]
```

Example:

```sh
yak subtract -o difference.yak assembly.yak reads.yak
```

### `yak isec`

Intersect successive k-mer tables.

```text
Usage: yak isec [options] <in1.yak> <in2.yak> [in3.yak ...]

-t INT     worker threads [8]
-o FILE    output dump file [-]
```

Example:

```sh
yak isec -o shared.yak one.yak two.yak three.yak
```

The result retains k-mers present in every input table.

### `yak print`

Extract k-mers from a `.yak` table. `print` supports k-mer sizes up to 31.

```text
Usage: yak print [-c] <in.yak>

-c         print k-mer counts as kmer<TAB>count
```

Examples:

```sh
yak print table.yak > kmers.txt
yak print -c table.yak > kmers-and-counts.txt
```

### `yak qv`

Evaluate k-mer quality values for sequences against a k-mer count table.

```text
Usage: yak qv [options] <kmer.hash> <seq.fa>

-l NUM      minimum sequence length [0]
-f FLOAT    minimum k-mer fraction [0.5]
-e FLOAT    false-positive rate [0.00004]
-p          print QV for each sequence
-E          print positions of wrong k-mers
-t INT      worker threads [4]
-K NUM      batch size [1g]
```

Example:

```sh
yak qv -p -t8 reads.yak assembly.fa > qv.txt
```

#### QV output

The first lines describe the column definitions. Subsequent records use tab-separated fields:

| Record | Meaning |
|---|---|
| `CC` | Comment/header describing the records that follow |
| `CT` | K-mer count bin: count threshold, k-mers in hash table, k-mers observed in input, and adjusted count |
| `FR` | Lower and upper estimated false-positive-rate bounds |
| `ER` | Total input k-mers and adjusted error k-mers |
| `CV` | Estimated k-mer coverage |
| `QV` | Raw and adjusted/calibrated quality values |
| `SQ` | Per-sequence output (with `-p`): name, sequence length, total k-mers, supported k-mers, QV |
| `EK` | Per-position missing k-mer (with `-E`): read name and 0-based k-mer start position |

Example shape:

```text
CT	10	1000	750	745.200
FR	3e-05	4e-05
ER	100000	230.500
CV	30.000
QV	35.123	36.002
SQ	contig_1	5000	4969	4910	42.31
EK	read_42	105
```

The output is written to stdout. Progress and warnings are written to stderr.

### `yak inspect`

Inspect one k-mer table or compare it with a second table.

```text
Usage: yak inspect [options] <in1.yak> [in2.yak]

-m INT    maximum count shown in sensitivity tables [20]
```

Examples:

```sh
yak inspect reads.yak > histogram.txt
yak inspect assembly.yak reads.yak > completeness.txt
```

Without a comparison table, the output contains `HS` records:

| Field | Meaning |
|---|---|
| count | K-mer occurrence count bin |
| hash histogram | Count in the first table |
| table histogram | Count in the first table's bins |
| cumulative | Cumulative k-mer count |

With a comparison table:

- `SN` records show sensitivity: k-mer count, histogram totals, and cumulative sensitivity columns.
- `QV` records provide raw and calibrated QV estimates for each count bin.

### `yak recount` versus `yak inspect`

`recount` creates a new count table from a sequence file by recounting k-mers already known in one table. `inspect` summarizes tables or evaluates one table against another without creating a sequence-facing report file.

### `yak triobin`

Classify sequences (usually contigs or reads) as paternal, maternal, or ambiguous based on parental k-mer tables.

```text
Usage: yak triobin [options] <pat.yak> <mat.yak> <seq.fa>

-c INT     minimum occurrence [2]
-d INT     mid occurrence [5]
-t INT     worker threads [8]
-p         print differing k-mer positions
-r FLOAT   paternal/maternal ratio threshold [0.33]
```

Example:

```sh
yak triobin pat.yak mat.yak child-assembly.fa > triobin.txt
```

Output is tab-separated. One record is emitted per input sequence:

```text
seqName  class  strongPatBases  strongMatBases  patSpecific  matSpecific
         weakPat  weakMat  totalKmers  commonKmers
```

The `class` field is:

- `p`: paternal
- `m`: maternal
- `a`: ambiguous/mixed
- `0`: neither side has enough evidence

With `-p`, additional `D` records show sequence name, position, paternal count class, and maternal count class.

### `yak trioeval`

Evaluate phasing accuracy for an assembly using paternal and maternal k-mer tables.

```text
Usage: yak trioeval [options] <pat.yak> <mat.yak> <seq.fa>

-c INT     minimum occurrence [2]
-d INT     mid occurrence [5]
-n INT     minimum streak [2]
-t INT     worker threads [8]
-e         print error positions
-F         suppress fragment records
```

Example:

```sh
yak trioeval -e pat.yak mat.yak child-haplotype.fa > trioeval.txt
```

The report contains these stdout record types:

| Record | Meaning |
|---|---|
| `C` | Comment/header lines or section terminator |
| `S` | Per-sequence paternal/maternal k-mer and transition counts |
| `F` | Paternal or maternal k-mer fragment coordinates (unless `-F`) |
| `E` | Out-of-order parental k-mer transition (with `-e`) |
| `W` | Switch-error rate |
| `H` | Hamming-error rate |
| `N` | Combined paternal/maternal k-mer totals and error rate |

#### Trio evaluation fields

An `S` record is:

```text
S  seqName  #patKmer  #matKmer  #pat-pat  #pat-mat  #mat-pat  #mat-mat  seqLen
```

Final aggregate records are:

```text
W  #switchErr  denominator  switchErrRate
H  #hammingErr denominator  hammingErrRate
N  #totPatKmer  #totMatKmer  errRate
```

### `yak chkerr`

Locate runs of k-mers that have low support in a count table.

```text
Usage: yak chkerr [options] <count.yak> <seq.fa>

-t INT    worker threads [8]
-c INT    minimum k-mer count [3]
-s INT    minimum k-mer streak [5]
```

Example:

```sh
yak chkerr -c3 -s5 reads.yak assembly.fa > suspicious-regions.tsv
```

Each output line is:

```text
sequence_name  start  end  streak_length
```

Coordinates are 0-based sequence offsets.

### `yak sexchr`

Count k-mers in haplotype assemblies that belong to chromosome Y-specific, chromosome X-specific, or pseudoautosomal (PAR) k-mer sets.

```text
Usage: yak sexchr [options] <chrY.yak> <chrX.yak> <PAR.yak> <hap1.fa> <hap2.fa>

-t INT     worker threads [8]
-K NUM     chunk size [1g]
```

Example:

```sh
yak sexchr chrY.yak chrX.yak par.yak hap1.fa hap2.fa > sexchr.txt
```

The output header is written as comment lines beginning with `C`, followed by `S` records:

```text
S  seqName  haplotype  0  #kmer  #sexchr  #sex1-specific  #sex2-specific
```

A companion script, `misc/groupxy.pl`, post-processes this output to group contigs and assign sex-chromosome partitions:

```sh
./groupxy.pl sexchr.txt > grouped-sexchr.txt
```

When invoked from the repository root, run `perl misc/groupxy.pl sexchr.txt` instead if the script is not executable.

### `yak version`

Print the compiled version string:

```sh
yak version
```

## `.yak` file format

A `.yak` file is a binary k-mer hash-table dump. It is not a plain text k-mer list and is primarily intended for use by subsequent `yak` commands.

The format stores:

- a `YAK\x02` magic header
- k-mer size, prefix length, and counter configuration
- partitioned hash-table entries

The exact layout is an implementation detail in `yak.h`, `yak-priv.h`, and `htab.c`. Use `yak print` to convert a table to text:

```sh
yak print -c table.yak
```

All count values are capped by `YAK_MAX_COUNT` (1023 in the current implementation) and are represented with 10 counter bits.

## Input and output conventions

- FASTA/FASTQ can be gzip-compressed.
- Sequence files may be supplied as `-` for standard input in supported reading paths.
- Analysis progress, timing, and runtime warnings are normally written to stderr.
- Report data is written to stdout unless a command has an explicit `-o` option.
- `.yak` files may be written to `-` for stdout in commands that support it.
- K-mer output and report coordinates are for the canonical k-mer/sequence orientations used by the implementation.
- Memory and disk use can be substantial. The `-K` and `-K`-style chunk settings control batch size; `-t` controls threading.

## Repository layout

```text
main.c             Command dispatcher and top-level command parsing
count.c            FASTA/FASTQ k-mer counting pipeline
qv.c               Quality-value and per-read QV implementation
inspect.c          Hash-table and completeness/QV summaries
htab.c             Core compact hash table and Bloom filter operations
triobin.c          Paternal/maternal sequence binning
trioeval.c         Trio phasing accuracy evaluation
chkerr.c           Low-support k-mer streak detection
sexchr.c           Sex-chromosome k-mer classification
triobin.c          Trio-binning implementation
trioeval.c         Trio-phase evaluation implementation
bseq.c/bseq.h      FASTA/FASTQ reader
kseq.h/kthread.h   Portable sequence parsing and threading helpers
khashl.h/kvec.h    Header-only hash/vector data structures
ketopt.h           Command-line option parser
yak.h/yak-priv.h   Public/private constants, types, and hash functions
misc/              Auxiliary scripts; test-qv.js and groupxy.pl
Makefile           Native build configuration
LICENSE.txt        MIT license
```

## Architecture

The executable dispatches subcommands in `main.c`. Counting flows from `yak_count()` in `count.c` through a three-stage pipeline:

1. Read gzip/plain FASTA/FASTQ blocks.
2. Extract canonical k-mers and partition them by prefix.
3. Insert k-mers concurrently into compact hash tables.

For QV and sequence-analysis commands, `yak` uses a two-stage pipeline: read sequence batches, then process them concurrently with `kt_for`. The shared k-mer table is loaded once and queried for every sequence k-mer.

Hash-table code in `htab.c` supports dumping/restoring `.yak` files, tightening memory, clearing/recounting, shrinking counts, merging tables, subtracting tables, and intersecting tables.

## Examples

### Count and print k-mers

```sh
yak count -k31 -b37 -t32 -o reads.yak reads.fa.gz
yak print -c reads.yak | head
```

### Compare assembly completeness to reads

```sh
yak count -k31 -b37 -t32 -o reads.yak reads.fa.gz
yak inspect assembly.yak reads.yak > assembly-inspect.txt
```

### Estimate assembly QV

```sh
yak qv -t32 -p reads.yak assembly.fa.gz > assembly-qv.txt
```

### Trio-binning workflow

```sh
yak count -k31 -b37 -t32 -o paternal.yak paternal-reads.fa.gz
yak count -k31 -b37 -t32 -o maternal.yak maternal-reads.fa.gz
yak triobin paternal.yak maternal.yak child.asm.fa.gz > child-binning.txt
yak trioeval paternal.yak maternal.yak child.asm.fa.gz > child-trioeval.txt
```

### Count k-mers across multiple assemblies

```sh
yak cntasm -k31 -t32 -o shared-samples.yak sample1.fa.gz sample2.fa.gz sample3.fa.gz
```

## Experimental and auxiliary code

`misc/test-qv.js` is an auxiliary JavaScript implementation of QV fitting. It is not required to build or run `yak`. `misc/groupxy.pl` is a Perl postprocessor for `yak sexchr` output and contains configurable thresholds:

```text
-s FLOAT  sex-chromosome-specific fraction threshold [0.7]
-c FLOAT  candidate fraction threshold [0.3]
-r FLOAT  partition assignment ratio [0.9]
```

## License

MIT License. See [LICENSE.txt](LICENSE.txt).
