#!/bin/bash
# 새 서버에서 WGS 파이프라인(make_jobs.sh) 실행 환경 구축
# 사용법: bash setup_env.sh [설치경로]   (기본: $HOME/wgs_tools)
set -euo pipefail

BASE="${1:-$HOME/wgs_tools}"
mkdir -p "$BASE" && cd "$BASE"

# 1) Miniforge (conda + mamba)
if [[ ! -d "$BASE/miniforge3" ]]; then
  wget -q https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash Miniforge3-Linux-x86_64.sh -b -p "$BASE/miniforge3"
  rm Miniforge3-Linux-x86_64.sh
fi
source "$BASE/miniforge3/etc/profile.d/conda.sh"
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict

# 2) conda 환경 (스크립트의 환경 이름과 동일하게)
mk(){ local env="$1"; shift
  if conda env list | awk '{print $1}' | grep -qx "$env"; then echo "✔ $env 이미 있음"
  else mamba create -y -n "$env" "$@"; fi; }
mk bbduk-fastqc python=3.10 bbmap fastqc multiqc
mk unicycler   unicycler
mk bwa-mem2    bwa-mem2 samtools
mk pilon       pilon
mk quast       quast python=3.11   # QUAST 5.3은 Python 3.12+에서 distutils 에러

# 3) SPAdes 3.15.5 (스크립트가 --spades_path로 직접 지정)
#    GitHub 사전빌드 바이너리는 일부 서버에서 spades-core segfault(-11) → conda 빌드 사용
mk spades3155  spades=3.15.5 python=3.10

# 4) 설치 확인
conda run -n bbduk-fastqc bbduk.sh --version 2>&1 | grep -i version | head -1 || true
conda run -n unicycler   unicycler --version
conda run -n bwa-mem2    bwa-mem2 version
conda run -n pilon       pilon --version
conda run -n quast       quast --version
conda run -n spades3155 spades.py --version

cat <<MSG

✅ 설치 완료. make_jobs.sh 실행 전에 아래를 설정하세요:

export CONDA_SH="$BASE/miniforge3/etc/profile.d/conda.sh"
export BBDUK="$BASE/miniforge3/envs/bbduk-fastqc/bin/bbduk.sh"
export SPADES_PATH="$BASE/miniforge3/envs/spades3155/bin/spades.py"
export QC_SCRIPT="/경로/shotgun_bbduk_fastqc.py"     # ← 기존 서버에서 복사해 올 것
export RAW_DIR="/경로/rawdata"
export OUT_DIR="/경로/output"
MSG
