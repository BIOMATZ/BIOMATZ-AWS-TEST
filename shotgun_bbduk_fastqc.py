# -*- coding: utf-8 -*-

from __future__ import print_function
import os, sys, argparse, subprocess, errno
from os.path import join, basename, isfile

# -------- helpers --------
def mkdir_ok(p):
    try:
        os.makedirs(p)
    except OSError as e:
        if e.errno != errno.EEXIST:
            raise

def run(cmd_list, log_path=None):
    # cmd_list: ["prog","arg1","arg2",...]
    p = subprocess.Popen(cmd_list, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    out, err = p.communicate()
    if log_path:
        with open(log_path, "a") as f:
            if out: f.write(out)
            if err: f.write(err)
    if p.returncode != 0:
        sys.stderr.write("CMD FAILED: {0}\n{1}\n".format(" ".join(cmd_list), err))
        sys.exit(1)

def sample_id_from_fastq(path):
    b = basename(path)
    if b.endswith('_1.fastq.gz'): return b[:-len('_1.fastq.gz')]
    if b.endswith('_2.fastq.gz'): return b[:-len('_2.fastq.gz')]
    sys.exit("[ERR] Input must end with _1.fastq.gz or _2.fastq.gz: {0}".format(b))

def get_threads(default_str="8"):
    try:
        t = int(os.environ.get('SLURM_CPUS_PER_TASK', default_str))
    except Exception:
        t = int(default_str)
    return t

# -------- args --------
ap = argparse.ArgumentParser(description="BBDuk → FastQC → MultiQC (샘플 단위)")
ap.add_argument("--r1", required=True, help="R1 fastq.gz")
ap.add_argument("--r2", required=True, help="R2 fastq.gz")
ap.add_argument("--outdir", required=True, help="출력 루트 (예: .../output)")
ap.add_argument("--bbduk", default="/home/hrlee/bbmap/bbduk.sh", help="bbduk.sh 경로")
ap.add_argument("--minlen", type=int, default=90, help="BBDuk minlen (default 90)")
ap.add_argument("--qtrimq", type=int, default=10, help="BBDuk trimq (quality trimming, default 10)")
ap.add_argument("--entropy", type=float, default=0.90, help="BBDuk entropy 컷 (비활성화는 음수)")
ap.add_argument("--maxns", type=int, default=0, help="BBDuk maxns (default 0)")
ap.add_argument("--maq",   type=int, default=8, help="BBDuk minavgquality (default 8)")
ap.add_argument("--threads", type=int, default=get_threads("15"), help="QC worker threads")
args = ap.parse_args()
if args.threads < 1:
    ap.error("--threads must be positive")

r1, r2 = args.r1, args.r2
if not isfile(r1): sys.exit("[ERR] R1 not found: {0}".format(r1))
if not isfile(r2): sys.exit("[ERR] R2 not found: {0}".format(r2))

s1, s2 = sample_id_from_fastq(r1), sample_id_from_fastq(r2)
if s1 != s2:
    sys.exit("[ERR] R1/R2 prefix mismatch: {0} vs {1}".format(s1, s2))
SAMPLE = s1

OUT = args.outdir
THREADS = args.threads

# 디렉토리 설계
QC_ROOT         = join(OUT, "1.QC")
BBDUK_ADAPT_DIR = join(QC_ROOT, "0.bbduk_adapter_minlen{0}".format(args.minlen))
BBDUK_ARTF_DIR  = join(QC_ROOT, "1.bbduk_artifacts")
BBDUK_QTRIM_DIR = join(QC_ROOT, "2.bbduk_qtrim_q{0}_entropy{1}".format(args.qtrimq, args.entropy))
CLEAN_DIR       = join(QC_ROOT, "3.clean_fastq")
FASTQC_DIR      = join(QC_ROOT, "4.fastqc")
MULTIQC_DIR     = join(QC_ROOT, "5.multiqc")

for d in [BBDUK_ADAPT_DIR, BBDUK_ARTF_DIR, BBDUK_QTRIM_DIR, CLEAN_DIR, FASTQC_DIR, MULTIQC_DIR]:
    mkdir_ok(d)

def subdirs(root):
    fdir = join(root, "1.fastq"); ldir = join(root, "2.log"); sdir = join(root, "3.stat")
    mkdir_ok(fdir); mkdir_ok(ldir); mkdir_ok(sdir)
    return fdir, ldir, sdir

# ------ 0) Adapter trimming ------
fdir, ldir, sdir = subdirs(BBDUK_ADAPT_DIR)
af_r1 = join(fdir, SAMPLE + ".adapfilt_1.fastq.gz")
af_r2 = join(fdir, SAMPLE + ".adapfilt_2.fastq.gz")
af_log = join(ldir, SAMPLE + ".log")
af_stat = join(sdir, SAMPLE + ".txt")

cmd = [
    args.bbduk,
    "threads={0}".format(THREADS),
    "in1=" + r1, "in2=" + r2,
    "out1=" + af_r1, "out2=" + af_r2,
    "minlen={0}".format(args.minlen),
    "ref=adapters", "ktrim=r", "k=23", "mink=11", "hdist=1",
    "tbo", "tpe", "ordered",
    "stats=" + af_stat
]
run(cmd, af_log)
print("[BBDuk] adapter-trim done:", SAMPLE)

# ------ 1) Artifacts/PhiX filtering ------
fdir, ldir, sdir = subdirs(BBDUK_ARTF_DIR)
art_r1 = join(fdir, SAMPLE + ".artfilt_1.fastq.gz")
art_r2 = join(fdir, SAMPLE + ".artfilt_2.fastq.gz")
art_log = join(ldir, SAMPLE + ".log")
art_stat = join(sdir, SAMPLE + ".txt")

cmd = [
    args.bbduk,
    "threads={0}".format(THREADS),
    "in1=" + af_r1, "in2=" + af_r2,
    "out1=" + art_r1, "out2=" + art_r2,
    "ref=artifacts,phix", "k=31", "ordered", "cardinality",
    "stats=" + art_stat
]
run(cmd, art_log)
print("[BBDuk] artifacts/PhiX done:", SAMPLE)

# ------ 2) Quality trimming ------
fdir, ldir = join(BBDUK_QTRIM_DIR, "1.fastq"), join(BBDUK_QTRIM_DIR, "2.log")
mkdir_ok(fdir); mkdir_ok(ldir)
qt_r1 = join(fdir, SAMPLE + ".qtrim_1.fastq.gz")
qt_r2 = join(fdir, SAMPLE + ".qtrim_2.fastq.gz")
qt_log = join(ldir, SAMPLE + ".log")

cmd = [
    args.bbduk,
    "threads={0}".format(THREADS),
    "in1=" + art_r1, "in2=" + art_r2,
    "out1=" + qt_r1, "out2=" + qt_r2,
    "qtrim=r", "trimq={0}".format(args.qtrimq),
    "minlen={0}".format(args.minlen),
    "ordered",
    "maxns={0}".format(args.maxns),
    "maq={0}".format(args.maq)
]
if args.entropy is not None and float(args.entropy) >= 0:
    cmd.append("entropy={0}".format(args.entropy))
run(cmd, qt_log)
print("[BBDuk] quality-trim done:", SAMPLE)

# ------ 3) Clean symlink (다운스트림에서 고정 경로 사용) ------
clean_r1 = join(CLEAN_DIR, SAMPLE + "_1.fastq.gz")
clean_r2 = join(CLEAN_DIR, SAMPLE + "_2.fastq.gz")
for dst, src in [(clean_r1, qt_r1), (clean_r2, qt_r2)]:
    try:
        if isfile(dst): os.remove(dst)
        os.symlink(src, dst)
    except Exception:
        # symlink 불가 환경이면 복사로 대체
        run(["/bin/cp", "-f", src, dst])

# ------ 4) FastQC → 5) MultiQC ------
run(["fastqc", "-t", str(THREADS), "--outdir", FASTQC_DIR, clean_r1, clean_r2])
#run(["multiqc", FASTQC_DIR, "-ip", "-o", MULTIQC_DIR])

# 요약
print("[OK] QC pipeline done:", SAMPLE)
print("CLEAN_R1={0}".format(clean_r1))
print("CLEAN_R2={0}".format(clean_r2))
print("FASTQC_DIR={0}".format(FASTQC_DIR))
#print("MULTIQC_DIR={0}".format(MULTIQC_DIR))
