#!/bin/bash
set -euo pipefail

# ====== 경로/설정 ======
RAW_DIR="${RAW_DIR:-/home/hrlee/mnt/efs/rawdata/test}"             # 입력 FASTQ 경로
OUT_DIR="${OUT_DIR:-/home/hrlee/mnt/efs/shj/WGS_processed/output/test}" # 출력 루트
JOB_DIR="${JOB_DIR:-${OUT_DIR}/job_dir}"                              # 잡 스크립트 저장 경로
THREADS_DEFAULT="${THREADS_DEFAULT:-30}"                              # SLURM 기본 스레드 수(없을 때)

# ====== 툴 경로 (새 서버에서는 setup_env.sh 출력값으로 덮어쓰기) ======
CONDA_SH="${CONDA_SH:-/home/hrlee/mnt/efs/anaconda3/etc/profile.d/conda.sh}"
QC_SCRIPT="${QC_SCRIPT:-/home/hrlee/mnt/efs/shj/shotgun_bbduk_fastqc.py}"
BBDUK="${BBDUK:-/home/hrlee/bbmap/bbduk.sh}"
SPADES_PATH="${SPADES_PATH:-/home/hrlee/mnt/efs/tools/SPAdes-3.15.5-Linux/bin/spades.py}"
REUSE_SCRIPT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/reuse_assembly.py"

[[ -f "$CONDA_SH" ]]  || { echo "❌ conda.sh 없음: $CONDA_SH" >&2; exit 1; }
[[ -f "$QC_SCRIPT" ]] || { echo "❌ QC 스크립트 없음: $QC_SCRIPT" >&2; exit 1; }
[[ -x "$BBDUK" ]]     || { echo "❌ bbduk.sh 없음: $BBDUK" >&2; exit 1; }
[[ -x "$SPADES_PATH" ]] || { echo "❌ spades.py 없음: $SPADES_PATH" >&2; exit 1; }

mkdir -p "$JOB_DIR" "$OUT_DIR/0.output_log" "$OUT_DIR/0.error_log"
shopt -q -s nullglob

count=0
for R1 in "${RAW_DIR}"/*_1.fastq.gz; do
  SAMPLE="$(basename "$R1" "_1.fastq.gz")"
  R2="${RAW_DIR}/${SAMPLE}_2.fastq.gz"
  if [[ ! -f "$R2" ]]; then
    echo "⚠️  건너뜀: $SAMPLE (없음: ${SAMPLE}_2.fastq.gz)"
    continue
  fi

  JOB_FILE="${JOB_DIR}/job_${SAMPLE}.sh"
  cat > "$JOB_FILE" <<EOF
#!/bin/bash
#SBATCH --job-name=job_${SAMPLE}_unicycler
#SBATCH --output=${OUT_DIR}/0.output_log/%x_%j.out
#SBATCH --error=${OUT_DIR}/0.error_log/%x_%j.err
#SBATCH --open-mode=append
#SBATCH --nodes=1
#SBATCH --time=15:00:00
#SBATCH --partition=compute
#SBATCH --cpus-per-task=${THREADS_DEFAULT}
#SBATCH --mem=240G

set -euo pipefail
export PYTHONUNBUFFERED=1
source "${CONDA_SH}"

# ===== 런 파라미터 =====
SAMPLE="${SAMPLE}"
RAW_DIR="${RAW_DIR}"
OUT_DIR="${OUT_DIR}"
THREADS="\${SLURM_CPUS_PER_TASK:-${THREADS_DEFAULT}}"

# ===== 공통 유틸 =====
HMS(){ local s="\${1:-0}"; [[ "\$s" =~ ^[0-9]+\$ ]] || s=0; printf "%02d:%02d:%02d" "\$((s/3600))" "\$(((s%3600)/60))" "\$((s%60))"; }
fail_if(){ local step="\$1" rc="\$2"; if [[ "\$rc" -ne 0 ]]; then echo "[\${step}][FAIL] rc=\$rc" >&2; exit "\$rc"; fi; }

echo "[JOB-START] \$(date '+%F %T')"
SECONDS=0
mkdir -p "\${OUT_DIR}"

# ─────────────────────────────────────────────────────────────
# 1) QC: BBDuk → FastQC → MultiQC
# ─────────────────────────────────────────────────────────────
S_QC=\$SECONDS
echo "[QC][START] \$(date '+%F %T')"

conda activate bbduk-fastqc
python "${QC_SCRIPT}" \\
  --r1 "\${RAW_DIR}/\${SAMPLE}_1.fastq.gz" \\
  --r2 "\${RAW_DIR}/\${SAMPLE}_2.fastq.gz" \\
  --outdir "\${OUT_DIR}" \\
  --bbduk "${BBDUK}" \\
  --threads "\$THREADS" \\
  --minlen 90 --qtrimq 10 --entropy 0.90 --maxns 0 --maq 8
rc=\$?; conda deactivate
DT_QC=\$((SECONDS-S_QC)); echo "[QC][END]   \$(date '+%F %T') | elapsed=\$(HMS \$DT_QC) | rc=\$rc"
fail_if "QC" "\$rc"

CLEAN_R1="\${OUT_DIR}/1.QC/3.clean_fastq/\${SAMPLE}_1.fastq.gz"
CLEAN_R2="\${OUT_DIR}/1.QC/3.clean_fastq/\${SAMPLE}_2.fastq.gz"
[[ -s "\$CLEAN_R1" && -s "\$CLEAN_R2" ]] || { echo "[QC][ERROR] missing: \$CLEAN_R1 or \$CLEAN_R2" >&2; exit 1; }

# ─────────────────────────────────────────────────────────────
# 2) Unicycler (short-read)
# ─────────────────────────────────────────────────────────────
S_UNI=\$SECONDS
echo "[UNI][START] \$(date '+%F %T')]"

conda activate unicycler
UNI_OUT="\${OUT_DIR}/2.unicycler_output/\${SAMPLE}"
mkdir -p "\$(dirname -- "\$UNI_OUT")"

SPADES_PATH="${SPADES_PATH}"
[[ -x "\$SPADES_PATH" ]] || { echo "[ERR] spades.py not executable: \$SPADES_PATH"; conda deactivate; exit 127; }

UNICYCLER_MODE="\${UNICYCLER_MODE:-normal}"   # conservative|normal|bold
# Optional: set REUSE_ASSEMBLY_FROM to the output root of a previous full run.
if [[ -n "\${REUSE_ASSEMBLY_FROM:-}" ]]; then
  python "${REUSE_SCRIPT}" "\$REUSE_ASSEMBLY_FROM" "\$SAMPLE" "\$CLEAN_R1" "\$CLEAN_R2" \\
    "\$UNI_OUT" "\$UNICYCLER_MODE" "\$THREADS" "\$SPADES_PATH"
  echo "[UNI][REUSE] \$REUSE_ASSEMBLY_FROM"
else
  unicycler \\
    -1 "\$CLEAN_R1" -2 "\$CLEAN_R2" \\
    -o "\$UNI_OUT" --mode "\$UNICYCLER_MODE" \\
    --threads "\$THREADS" \\
    --spades_path "\$SPADES_PATH" --keep 3
fi

rc=\$?; conda deactivate
DT_UNI=\$((SECONDS-S_UNI))
echo "[UNI][END] \$(date '+%F %T') | elapsed=\$(HMS \$DT_UNI) | rc=\$rc"
fail_if "UNI" "\$rc"

REF0="\${UNI_OUT}/assembly.fasta"
[[ -s "\$REF0" ]] || { echo "[UNI] assembly.fasta missing"; exit 1; }

# ─────────────────────────────────────────────────────────────
# 3) bwa-mem2 (map reads → assembly)
# ─────────────────────────────────────────────────────────────
S_BWA=\$SECONDS
echo "[BWA][START] \$(date '+%F %T')]"
REF="\$REF0"
WORK="\${OUT_DIR}/2.unicycler_output/\${SAMPLE}/mapping"
mkdir -p "\$WORK"

conda activate bwa-mem2
if [[ ! -f "\${REF}.bwt.2bit.64" ]]; then
  bwa-mem2 index "\$REF"
fi

bwa-mem2 mem -t "\$THREADS" "\$REF" "\$CLEAN_R1" "\$CLEAN_R2" \\
  | samtools sort -@ "\$THREADS" -o "\${WORK}/reads2contigs.bam" -
samtools index "\${WORK}/reads2contigs.bam"
rc=\$?; conda deactivate
DT_BWA=\$((SECONDS-S_BWA)); echo "[BWA][END]   \$(date '+%F %T') | elapsed=\$(HMS \$DT_BWA) | rc=\$rc"
fail_if "BWA" "\$rc"

# ─────────────────────────────────────────────────────────────
# 4) Pilon ×2
# ─────────────────────────────────────────────────────────────
S_PIL=\$SECONDS
echo "[PILON][START] \$(date '+%F %T')]"
THREADS_PIL="\$THREADS"

PILON_DIR="\${OUT_DIR}/2.unicycler_output/\${SAMPLE}/pilon"
mkdir -p "\$PILON_DIR"

# Round 1
conda activate bwa-mem2
samtools faidx "\$REF0"
# Round 1 uses the same reads, reference and mapping options as step 3.
cp --reflink=auto -- "\${WORK}/reads2contigs.bam" "\${PILON_DIR}/pilon1.bam"
cp --reflink=auto -- "\${WORK}/reads2contigs.bam.bai" "\${PILON_DIR}/pilon1.bam.bai"
conda deactivate

conda activate pilon
pilon --genome "\$REF0" --frags "\${PILON_DIR}/pilon1.bam" \\
  --output "\${SAMPLE}_pilon1" --outdir "\$PILON_DIR" \\
  --threads "\$THREADS_PIL" --changes --fix all
rc=\$?; conda deactivate
fail_if "PILON:round1" "\$rc"

REF1="\${PILON_DIR}/\${SAMPLE}_pilon1.fasta"
[[ -s "\$REF1" ]] || { echo "[PILON][ERR] pilon1.fasta missing"; exit 1; }

# Round 2
conda activate bwa-mem2
samtools faidx "\$REF1"
bwa-mem2 index "\$REF1"
bwa-mem2 mem -t "\$THREADS_PIL" "\$REF1" "\$CLEAN_R1" "\$CLEAN_R2" \\
  | samtools sort -@ "\$THREADS_PIL" -o "\${PILON_DIR}/pilon2.bam" -
samtools index "\${PILON_DIR}/pilon2.bam"
conda deactivate

conda activate pilon
pilon --genome "\$REF1" --frags "\${PILON_DIR}/pilon2.bam" \\
  --output "\${SAMPLE}_pilon2" --outdir "\$PILON_DIR" \\
  --threads "\$THREADS_PIL" --changes --fix all
rc=\$?; conda deactivate
fail_if "PILON:round2" "\$rc"

REF2="\${PILON_DIR}/\${SAMPLE}_pilon2.fasta"
[[ -s "\$REF2" ]] || { echo "[PILON][ERR] pilon2.fasta missing"; exit 1; }
DT_PIL=\$((SECONDS-S_PIL))
echo "[PILON][END] \$(date '+%F %T') | elapsed=\$(HMS \$DT_PIL)"
echo "[PILON][OUT] \$REF2"

# ─────────────────────────────────────────────────────────────
# 5) QUAST
# ─────────────────────────────────────────────────────────────
S_QS=\$SECONDS
echo "[QUAST][START] \$(date '+%F %T')]"

conda activate quast
QUAST_OUT="\${OUT_DIR}/2.unicycler_output/\${SAMPLE}/quast"
mkdir -p "\$QUAST_OUT"

FINAL_BAM="\${PILON_DIR}/pilon2.bam"
if [[ -s "\$FINAL_BAM" ]]; then
  quast "\$REF2" -o "\$QUAST_OUT" --threads "\$THREADS" --labels "\${SAMPLE}_pilon2" --bam "\$FINAL_BAM"
else
  echo "[QUAST][WARN] pilon2.bam not found; running without --bam"
  quast "\$REF2" -o "\$QUAST_OUT" --threads "\$THREADS" --labels "\${SAMPLE}_pilon2"
fi
rc=\$?; conda deactivate
DT_QS=\$((SECONDS-S_QS))
echo "[QUAST][END] \$(date '+%F %T') | elapsed=\$(HMS \$DT_QS) | rc=\$rc"
fail_if "QUAST" "\$rc"

RPT="\${QUAST_OUT}/report.tsv"
if [[ -s "\$RPT" ]]; then
  echo "[QUAST][SUMMARY] \$(basename "\$RPT")"
  awk -F'\t' '
    \$1=="# contigs"{c=\$0}
    \$1=="N50"{n=\$0}
    \$1=="Total length"{t=\$0}
    \$1=="GC (%)"{g=\$0}
    END{
      if(c!="") print "[METRIC] " c;
      if(n!="") print "[METRIC] " n;
      if(t!="") print "[METRIC] " t;
      if(g!="") print "[METRIC] " g;
    }' "\$RPT"
else
  echo "[QUAST][WARN] report.tsv not found in \$QUAST_OUT"
fi

# ─────────────────────────────────────────────────────────────
# Summary
# ─────────────────────────────────────────────────────────────
echo "[JOB-END] \$(date '+%F %T')"
echo "[SUMMARY] TOTAL=\$(HMS \${SECONDS})"
echo "[OUTPUT]  Assembly (pilon2) = \${REF2}"
echo "[OUTPUT]  QUAST report      = \${RPT}"
EOF

  chmod +x "$JOB_FILE"
  echo "✅ 생성: $JOB_FILE"
  ((count++)) || true
done

echo "🎯 완료: ${count}개 생성"
echo "RAW_DIR=${RAW_DIR}"
echo "OUT_DIR=${OUT_DIR}"
echo "JOB_DIR=${JOB_DIR}"
