# NGS_processing_pipeline
## PDX RNA-seq preprocessing

`rnaseq_pdx_process.sh` processes one paired-end sample from a patient-derived xenograft (PDX).

## Steps

1. FastQC on raw reads
2. Adapter and quality trimming (Trimmomatic)
3. FastQC on trimmed reads
4. Alignment to human and to mouse genomes (STAR)
5. Removal of mouse reads (XenofilteR)
6. RNA-seq metrics (Picard)
7. Gene counting (HTSeq-count)
8. Alignment statistics (samtools stats and flagstat)

## Requirements

- On `PATH`: `fastqc`, `java`, `STAR`, `Rscript`, `htseq-count`, `samtools`
- R package `XenofilteR`
- Picard, with `PICARDHOME` set to the folder containing `picard.jar`
- Trimmomatic 0.39. To use a different jar, set `TRIMMOMATIC_JAR`.

## Reference files

The input folder (`-i`) must contain:

- `TruSeq3-PE-2.fa`
- `refFlat.txt`
- `gencode.v38.primary_assembly.annotation.gtf`

You also need one STAR index for human and one for mouse. The human annotation and refFlat file must match the human index (same genome build and chromosome names).

## Usage

```bash
chmod +x rnaseq_preprocess.sh

./rnaseq_pdx_process.sh -1 S1_R1.fastq.gz -2 S1_R2.fastq.gz -s S1 \
  -o results -i refs -H star_human -M star_mouse -t 16 -m 2
```

| Option | Meaning | Default |
|---|---|---|
| `-1`, `-2` | Gzipped FASTQ files, read 1 and read 2 | required |
| `-s` | Sample name | required |
| `-o` | Output folder | required |
| `-i` | Reference input folder | required |
| `-H`, `-M` | Human and mouse STAR index folders | required |
| `-t` | Number of threads | 8 |
| `-m` | STAR mapping: 1 = one-pass, 2 = two-pass | 2 |
| `-h` | Show help | |

## Output

```
results/
├── S1/
│   ├── output_fastqc/
│   ├── output_trimmomatic/
│   ├── output_fastqc_after_trimming/
│   ├── output_alignment_human/
│   ├── output_alignment_mouse/
│   └── output_xenofilter/
├── final_bam/                  S1_aligned.sortedByCoord.xenofiltered.bam
├── metrics/                    S1_metrics.txt
├── output_htseq/               S1_read_count.txt
├── statistics_with_stat/       S1_stat.txt
└── statistics_with_flagstat/   S1_flagstat.txt
```

## Notes

- The script stops at the first failed step. Running it again starts from the beginning; use a fresh output folder or remove the sample's old folder first.
- Counting and metrics assume a reverse-stranded library.
- Both genomes are always aligned, so the script is intended for PDX samples only.
