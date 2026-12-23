#!/bin/bash
#SBATCH --export=ALL
#SBATCH --job-name=QC
#SBATCH --output=logs/slurm_%A.out
#SBATCH --error=logs/slurm_%A.err
#SBATCH --time=48:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1

#######################################
# Configuration
#######################################
set -euo pipefail
QC_PRESET="${QC_PRESET:-auto}"
case "$QC_PRESET" in auto|strict|lenient) ;; *) echo "Choose auto, strict or lenient" >&2; exit 2;; esac
MAX_JOBS=20
WORKDIR="$(pwd)"
CHECKPOINT_FILE="${WORKDIR}/completed_qc_${QC_PRESET}.txt"
METADATA_FILE="${WORKDIR}/sample_types.txt"
INPUT_DIR="${INPUT_DIR:-fastq_data}"
OUTPUT_DIR="${OUTPUT_DIR:-qc}"
if [[ "$QC_PRESET" != auto ]]; then OUTPUT_DIR="${OUTPUT_DIR}_${QC_PRESET}"; fi
DEBUG_LOG="${WORKDIR}/logs/debug.log"
TOKEN_FILE="${WORKDIR}/.job_tokens"
CHECKPOINT_LOCK_FILE="${WORKDIR}/checkpoint.lock"
TOKEN_LOCK_FILE="${WORKDIR}/.job_tokens.lock"
PERIODIC_RESET_LOG="${WORKDIR}/logs/periodic_reset.log"
JOB_NAME_PREFIX="qc_"

# Create directories
mkdir -p "${OUTPUT_DIR}" "${WORKDIR}/logs" "${WORKDIR}/jobs"

# Initialize semaphore system
echo "$MAX_JOBS" > "$TOKEN_FILE"
touch "$CHECKPOINT_FILE"

#######################################
# Load Sample Type Metadata
#######################################
declare -A SAMPLE_TYPES
while IFS=$'\t' read -r sample type; do
    SAMPLE_TYPES["$sample"]="$type"
done < "$METADATA_FILE"

#######################################
# Memory Allocation Function (Added Back)
#######################################
get_memory_allocation() {
    local file="$1"
    local file_size=$(du -m "$file" | cut -f1)  # Size in MB

    if ((file_size < 100)); then
        echo "2G"
    elif ((file_size < 500)); then
        echo "4G"
    elif ((file_size < 1000)); then
        echo "8G"
    else
        echo "16G"
    fi
}

#######################################
# Periodic Token Reset
#######################################
periodic_reset() {
  {
    flock -x 9 || return 1
    current_tokens=$(cat "$TOKEN_FILE" 2>/dev/null || echo "$MAX_JOBS")
    
    RUNNING_JOBS=$(squeue --noheader --format '%j' | grep -c "^${JOB_NAME_PREFIX}" || true)
    tokens_out=$((MAX_JOBS - current_tokens))

    if (( tokens_out != RUNNING_JOBS )); then
      echo "[$(date)] Resetting tokens: had $current_tokens, running $RUNNING_JOBS" >> "$PERIODIC_RESET_LOG"
      new_tokens=$((MAX_JOBS - RUNNING_JOBS))
      echo "$new_tokens" > "$TOKEN_FILE"
    fi
  } 9<>"$TOKEN_LOCK_FILE"
}

while read -r SAMPLE; do
    [[ "$SAMPLE" =~ ^[[:alnum:]_.-]+$ ]] || exit 2
    # Skip completed/invalid samples
    grep -Fxq "$SAMPLE" "$CHECKPOINT_FILE" && continue
    [[ -z "${SAMPLE_TYPES[$SAMPLE]}" ]] && continue

    #####################################
    # Determine Input File and Memory
    #####################################
    R1="${INPUT_DIR}/${SAMPLE}_1.fastq.gz"
    R2="${INPUT_DIR}/${SAMPLE}_2.fastq.gz"
    SE="${INPUT_DIR}/${SAMPLE}.fastq.gz"

    if [[ -f "$R1" && -f "$R2" ]]; then
        INPUT_FILE="$R1"  # Use R1 for size estimation
    elif [[ -f "$SE" ]]; then
        INPUT_FILE="$SE"
    else
        echo "Missing files for $SAMPLE" >> "$DEBUG_LOG"
        continue
    fi

    # Get memory allocation based on input file size
    MEM_REQUIRED=$(get_memory_allocation "$INPUT_FILE")

    #####################################
    # Token Acquisition
    #####################################
    while :; do
        rc=0
        (
            flock -x 9 || exit 99
            current_tokens=$(< "$TOKEN_FILE")
            if (( current_tokens > 0 )); then
                echo $((current_tokens - 1)) > "$TOKEN_FILE"
                exit 0
            fi
            exit 1
        ) 9<>"$TOKEN_LOCK_FILE" || rc=$?

        case $rc in
            0) break;;
            1) sleep 5; periodic_reset;;
            99) sleep 10;;
        esac
    done

    #####################################
    # Create Job Script with Dynamic Memory
    #####################################
    JOB_SCRIPT="${WORKDIR}/jobs/job_${QC_PRESET}_${SAMPLE}.sh"
    SAMPLE_TYPE="${SAMPLE_TYPES[$SAMPLE]}"
    preset="$QC_PRESET"
    if [[ "$preset" == auto ]]; then
        if [[ "$SAMPLE_TYPE" == 16S ]]; then preset=strict; else preset=lenient; fi
    fi
    opts="--trim_poly_g --trim_poly_x --cut_tail --cut_window_size 4"
    if [[ "$SAMPLE_TYPE" != 16S ]]; then opts+=" --cut_front"; fi
    if [[ "$preset" == strict ]]; then
        opts+=" --cut_mean_quality 20 --qualified_quality_phred 20 --length_required 100 --n_base_limit 0"
    else
        opts+=" --cut_mean_quality 15 --qualified_quality_phred 15 --length_required 50 --n_base_limit 5"
    fi
    
    cat <<EOT > "$JOB_SCRIPT"
#!/bin/bash
#SBATCH --export=ALL
#SBATCH --job-name=${JOB_NAME_PREFIX}${SAMPLE}
#SBATCH --output=logs/${SAMPLE}.out
#SBATCH --error=logs/${SAMPLE}.err
#SBATCH --time=02:00:00
#SBATCH --mem=${MEM_REQUIRED}
#SBATCH --cpus-per-task=8
#SBATCH --ntasks=1

set -euo pipefail

# Token release
release_token() {
    (
        flock -x 9 || exit 1
        tokens=\$(< "$TOKEN_FILE")
        echo \$((tokens + 1)) > "$TOKEN_FILE"
    ) 9<>"$TOKEN_LOCK_FILE"
}
trap 'release_token' EXIT TERM INT

# Main processing
if [[ -f "$R1" && -f "$R2" ]]; then
    fastp \\
        -i "$R1" -I "$R2" \\
        -o "${OUTPUT_DIR}/${SAMPLE}_trimmed_1.fastq.gz" \\
        -O "${OUTPUT_DIR}/${SAMPLE}_trimmed_2.fastq.gz" \\
        $opts \\
        --thread 8 \\
        --detect_adapter_for_pe \\
        --json "${OUTPUT_DIR}/${SAMPLE}_report.json" \\
        --html "${OUTPUT_DIR}/${SAMPLE}_report.html"
elif [[ -f "$SE" ]]; then
    fastp \\
        -i "$SE" \\
        -o "${OUTPUT_DIR}/${SAMPLE}_trimmed.fastq.gz" \\
        $opts \\
        --thread 8 \\
        --json "${OUTPUT_DIR}/${SAMPLE}_report.json" \\
        --html "${OUTPUT_DIR}/${SAMPLE}_report.html"
fi

# Record completion
flock -x "$CHECKPOINT_LOCK_FILE" -c "echo '$SAMPLE' >> '$CHECKPOINT_FILE'"
EOT

    : "${SBATCH_ACCOUNT:?Set SBATCH_ACCOUNT before launching jobs}"
    sbatch "$JOB_SCRIPT"
    echo "Submitted $SAMPLE (${SAMPLE_TYPE}) with ${MEM_REQUIRED}"

done < <(printf "%s\n" "${!SAMPLE_TYPES[@]}")

# Wait for workers
while [[ $(flock -x "$TOKEN_LOCK_FILE" -c "cat $TOKEN_FILE") -lt $MAX_JOBS ]]; do
    sleep 5
    periodic_reset
done

echo "✅ All QC jobs completed successfully!"
