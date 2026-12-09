"""Reuse Unicycler output only when the reads, command and versions match."""

import argparse
from filecmp import cmp
from pathlib import Path
import re
from shutil import copy2
from subprocess import check_output, SubprocessError
import sys
from tempfile import TemporaryDirectory


def tool_version(executable, option="--version"):
    output = check_output([str(executable), option], text=True)
    match = re.search(r"\d+(?:\.\d+)+", output)
    if not match:
        raise ValueError(f"cannot read version: {executable}")
    return match.group()


def reuse(args):
    source = args.previous_output.resolve()
    clean = source / "1.QC" / "3.clean_fastq"
    previous_reads = [clean / f"{args.sample}_{mate}.fastq.gz" for mate in (1, 2)]
    previous_assembly = source / "2.unicycler_output" / args.sample
    log = (previous_assembly / "unicycler.log").read_text()
    expected_options = (
        f" -1 {previous_reads[0]} -2 {previous_reads[1]} -o {previous_assembly}"
        f" --mode {args.mode} --threads {args.threads}"
        f" --spades_path {args.spades} --keep 3"
    )
    if not any(
        line.startswith("Command: ") and line.endswith(expected_options)
        for line in log.splitlines()
    ):
        raise ValueError("previous Unicycler command does not match")
    if not re.search(r"(?m)^Assembly complete \(", log):
        raise ValueError("previous assembly did not finish")

    unicycler_version = re.escape(tool_version("unicycler"))
    if not re.search(rf"(?m)^Unicycler version: v?{unicycler_version}\s*$", log):
        raise ValueError("Unicycler version differs")
    dependencies = (
        ("spades.py", args.spades, "--version"),
        ("makeblastdb", "makeblastdb", "-version"),
        ("tblastn", "tblastn", "-version"),
    )
    for name, executable, flag in dependencies:
        version = re.escape(tool_version(executable, flag))
        if not re.search(rf"(?m)^\s*{re.escape(name)}\s+{version}\+?\s+good\s*$", log):
            raise ValueError(f"{name} version differs")
    if not all(
        cmp(current, previous, shallow=False)
        for current, previous in zip((args.r1, args.r2), previous_reads)
    ):
        raise ValueError("QC output reads differ")

    fasta = previous_assembly / "assembly.fasta"
    if not fasta.is_file() or not fasta.stat().st_size:
        raise ValueError("previous assembly.fasta is missing or empty")
    if args.destination.exists():
        raise ValueError("destination already exists")
    with TemporaryDirectory(prefix=".assembly-reuse-", dir=args.destination.parent) as directory:
        staged = Path(directory)
        for file in [fasta, previous_assembly / "unicycler.log", *previous_assembly.glob("*.gfa")]:
            copy2(file, staged / file.name)
        staged.rename(args.destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous_output", type=Path)
    parser.add_argument("sample")
    parser.add_argument("r1", type=Path)
    parser.add_argument("r2", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("mode")
    parser.add_argument("threads", type=int)
    parser.add_argument("spades", type=Path)
    try:
        reuse(parser.parse_args())
    except (OSError, ValueError, SubprocessError) as error:
        print(f"[UNI][REUSE SKIPPED] {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
