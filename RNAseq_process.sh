#!/usr/bin/env bash
# RNA-seq preprocessing (PDX or non-PDX) for one paired-end sample:
# FastQC -> Trimmomatic -> FastQC -> STAR (human; PDX also mouse + XenofilteR)
# -> Picard metrics -> HTSeq-count -> samtools stats/flagstat
set -euo pipefail

TRIMMOMATIC_JAR="${TRIMMOMATIC_JAR:-/risapps/rhel7/trimmomatic/0.39/trimmomatic-0.39.jar}"
threads=8
mode=2

usage() {
    cat <<USAGE
Usage: $0 -1 R1.fastq.gz -2 R2.fastq.gz -s SAMPLE -o OUTDIR -i INPUTDIR
          -H HUMAN_STAR_INDEX (-M MOUSE_STAR_INDEX | -n) [-t THREADS] [-m 1|2]

  INPUTDIR must contain TruSeq3-PE-2.fa, refFlat.txt and
  gencode.v38.primary_assembly.annotation.gtf
  -M  mouse STAR index (PDX samples)
  -n  non-PDX sample: align to human only, no mouse filtering
  -t  threads (default: 8)
  -m  STAR mapping mode: 1 = one-pass, 2 = two-pass (default: 2)
USAGE
    exit 1
}

die() { echo "Error: $*" >&2; exit 1; }
log() { echo "[$(date '+%F %T')] $*"; }

read1="" read2="" sample="" outdir="" input_dir="" genome_human="" genome_mouse=""
pdx=true
while getopts "1:2:s:o:i:H:M:t:m:nh" opt; do
    case "$opt" in
        1) read1=$OPTARG ;;
        2) read2=$OPTARG ;;
        s) sample=$OPTARG ;;
        o) outdir=$OPTARG ;;
        i) input_dir=$OPTARG ;;
        H) genome_human=$OPTARG ;;
        M) genome_mouse=$OPTARG ;;
        t) threads=$OPTARG ;;
        m) mode=$OPTARG ;;
        n) pdx=false ;;
        *) usage ;;
    esac
done

for value in "$read1" "$read2" "$sample" "$outdir" "$input_dir" "$genome_human"; do
    [[ -n $value ]] || usage
done
[[ $mode == 1 || $mode == 2 ]] || die "mode must be 1 or 2"

indexes=("$genome_human")
tools=(fastqc java STAR htseq-count samtools)
if $pdx; then
    [[ -n $genome_mouse ]] || die "PDX samples need -M; use -n for non-PDX samples"
    indexes+=("$genome_mouse")
    tools+=(Rscript)
else
    [[ -z $genome_mouse ]] || die "use either -M or -n, not both"
fi

adapters="$input_dir/TruSeq3-PE-2.fa"
ref_flat="$input_dir/refFlat.txt"
gtf="$input_dir/gencode.v38.primary_assembly.annotation.gtf"

# Check everything up front, before hours of computing
for f in "$read1" "$read2" "$adapters" "$ref_flat" "$gtf" "$TRIMMOMATIC_JAR"; do
    [[ -f $f ]] || die "file not found: $f"
done
for d in "${indexes[@]}"; do
    [[ -d $d ]] || die "STAR index not found: $d"
done
for tool in "${tools[@]}"; do
    command -v "$tool" >/dev/null || die "$tool is not on PATH"
done
[[ -n ${PICARDHOME:-} ]] || die "PICARDHOME is not set"

sample_dir="$outdir/$sample"
trim_dir="$sample_dir/output_trimmomatic"
xeno_dir="$sample_dir/output_xenofilter"
if $pdx; then
    final_bam="$outdir/final_bam/${sample}_aligned.sortedByCoord.xenofiltered.bam"
else
    final_bam="$outdir/final_bam/${sample}_aligned.sortedByCoord.bam"
fi

paired_1="$trim_dir/paired_${sample}_1.fastq.gz"
paired_2="$trim_dir/paired_${sample}_2.fastq.gz"
unpaired_1="$trim_dir/unpaired_${sample}_1.fastq.gz"
unpaired_2="$trim_dir/unpaired_${sample}_2.fastq.gz"

run_fastqc() {
    local out=$1
    shift
    mkdir -p "$out"
    fastqc -o "$out" "$@"
    rm -f "$out"/*.zip    # keep only the HTML reports
}

star_map() {
    local genome=$1 index=$2
    local out="$sample_dir/output_alignment_${genome}"
    local two_pass=()
    [[ $mode == 2 ]] && two_pass=(--twopassMode Basic)
    mkdir -p "$out"

    log "STAR alignment: $genome"
    STAR --runThreadN "$threads" \
        --genomeDir "$index" \
        --readFilesIn "$paired_1" "$paired_2" \
        --readFilesCommand zcat \
        --outFileNamePrefix "$out/${genome}_" \
        --outSAMattributes NM \
        --outSAMtype BAM SortedByCoordinate \
        ${two_pass[@]+"${two_pass[@]}"}
}

log "FastQC on raw reads"
run_fastqc "$sample_dir/output_fastqc" "$read1" "$read2"

log "Trimming"
mkdir -p "$trim_dir"
java -jar "$TRIMMOMATIC_JAR" PE -threads "$threads" \
    "$read1" "$read2" \
    "$paired_1" "$unpaired_1" \
    "$paired_2" "$unpaired_2" \
    "ILLUMINACLIP:${adapters}:2:30:10" LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

log "FastQC on trimmed reads"
run_fastqc "$sample_dir/output_fastqc_after_trimming" "$paired_1" "$paired_2"

star_map human "$genome_human"
mkdir -p "$outdir/final_bam"

if $pdx; then
    star_map mouse "$genome_mouse"

    log "Filtering mouse reads with XenofilteR"
    mkdir -p "$xeno_dir"
    cat > "$xeno_dir/Xenofilter.R" <<RSCRIPT
library(XenofilteR)
bp.param <- SnowParam(workers=${threads}, type="SOCK")
sample.list <- data.frame(
    graft.bam="${sample_dir}/output_alignment_human/human_Aligned.sortedByCoord.out.bam",
    host.bam="${sample_dir}/output_alignment_mouse/mouse_Aligned.sortedByCoord.out.bam")
XenofilteR(sample.list, destination.folder="${xeno_dir}", bp.param=bp.param)
RSCRIPT
    Rscript "$xeno_dir/Xenofilter.R"
    mv "$xeno_dir/Filtered_bams/human_Aligned.sortedByCoord.out_Filtered.bam" "$final_bam"
else
    log "Non-PDX sample: skipping mouse alignment and filtering"
    mv "$sample_dir/output_alignment_human/human_Aligned.sortedByCoord.out.bam" "$final_bam"
fi

log "Picard RNA-seq metrics"
mkdir -p "$outdir/metrics"
java -jar "$PICARDHOME/picard.jar" CollectRnaSeqMetrics \
    I="$final_bam" \
    O="$outdir/metrics/${sample}_metrics.txt" \
    REF_FLAT="$ref_flat" \
    STRAND=SECOND_READ_TRANSCRIPTION_STRAND

log "Counting reads with HTSeq"
mkdir -p "$outdir/output_htseq"
htseq-count -f bam -r pos -t exon --additional-attr gene_name -s reverse \
    "$final_bam" "$gtf" > "$outdir/output_htseq/${sample}_read_count.txt"

log "samtools statistics"
mkdir -p "$outdir/statistics_with_stat" "$outdir/statistics_with_flagstat"
samtools stats "$final_bam" > "$outdir/statistics_with_stat/${sample}_stat.txt"
samtools flagstat "$final_bam" > "$outdir/statistics_with_flagstat/${sample}_flagstat.txt"

log "Done: $sample"
