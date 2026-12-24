"""Command-line help for servers: example commands, option listing and batch-scheduler submission."""
from __future__ import annotations

import shlex
import shutil
import subprocess
from pathlib import Path

EXAMPLES = r"""
OncoMOSAIC command line - example commands
==========================================

 First time
   oncomosaic check                         # tools run on this machine?
   oncomosaic setup --all                   # download engines + GRCh38/GENCODE packs now (else on first use)
   oncomosaic example --dir ~/om_example    # small real tumor/normal WES + RNA + 450K data set

 Samplesheet (CSV)
   sample,patient,type,assay,fastq_1,fastq_2,idat_prefix,condition
   P1_T,P1,tumor,WES,P1_T_R1.fq.gz,P1_T_R2.fq.gz,,
   P1_N,P1,normal,WES,P1_N_R1.fq.gz,P1_N_R2.fq.gz,,
   P1_RNA,P1,tumor,RNA,P1_RNA_R1.fq.gz,P1_RNA_R2.fq.gz,,tumor
   P1_ME,P1,tumor,450K,,,idat/2057xxxx_R01C01,
   oncomosaic validate samples.csv

 DNA (WES / WGS / panels)
   oncomosaic run samples.csv -o results --mode somatic,germline          # tumor/normal + germline
   oncomosaic run samples.csv -o results --bed capture_kit.bed --padding 100
   oncomosaic run samples.csv -o results --mode somatic --somatic-callers mutect2
   oncomosaic run samples.csv -o results --mode germline --germline-filter hard --no-bqsr
   oncomosaic run samples.csv -o results --min-vaf 0.02 --tumor-only
   oncomosaic run samples.csv -o results --somatic-callers mutect2,varscan2,strelka2   # consensus of 3
   oncomosaic run samples.csv -o results --germline-callers haplotypecaller,deepvariant
   oncomosaic run samples.csv -o results --annotation-engine vep --oncoplot-top 30     # VEP + MAF + oncoplot

 RNA-seq
   oncomosaic run rna.csv -o results --strandedness reverse
   oncomosaic run rna.csv -o results --aligner star                                   # STAR 2-pass
   oncomosaic run rna.csv -o results --deg-methods deseq2,edger,limma --deg-reference normal --fdr 0.05 --lfc 1

 Methylation (450K / EPIC / EPICv2)
   oncomosaic run meth.csv -o results --normalization funnorm --detection-p 0.01 --drop-xy

 Any option (see 'oncomosaic options')
   oncomosaic run samples.csv --set dna.somatic.min_vaf=0.03 --set rna.deg.top_heatmap=100
   oncomosaic run samples.csv -c my_settings.yaml          # YAML file with the options you change
   oncomosaic run samples.csv --dry-run                    # print every command, run nothing

 Resources and disk
   oncomosaic run samples.csv --threads 32 --memory 64 --tmp /scratch/$USER/om
   oncomosaic run samples.csv --keep-intermediates         # default deletes intermediates as soon as used
   (re-running the same command resumes: finished steps are skipped)

 HPC clusters
   export ONCOMOSAIC_HOME=/project/shared/oncomosaic       # one shared copy of reference + engines per lab
   oncomosaic setup --all                                  # once, by one person
   oncomosaic submit samples.csv -o results --scheduler slurm --partition compute --time 24:00:00 \
       --threads 32 --memory 64 [--account lab] [--extra "--qos=long"]
   oncomosaic submit samples.csv -o results --scheduler pbs --queue batch --time 24:00:00 --threads 16
   oncomosaic submit ... --print                           # write the job script only, do not submit
""".strip("\n")


def print_options(cfg: dict) -> None:
    def walk(node, prefix=""):
        for k, v in node.items():
            key = f"{prefix}{k}"
            if isinstance(v, dict):
                walk(v, key + ".")
            else:
                print(f"  {key:42s} {v}")
    print("Options (change with --set key=value or a YAML file via -c):\n")
    walk({k: v for k, v in cfg.items() if k != "reference"})


def job_script(scheduler: str, args, run_argv: list[str]) -> str:
    exe = shutil.which("oncomosaic") or "oncomosaic"
    name = args.job_name or "oncomosaic"
    th, mem = args.threads or 8, args.memory or 32
    log = Path(args.outdir).resolve() / "logs"
    lines = ["#!/bin/bash"]
    if scheduler == "slurm":
        lines += [f"#SBATCH --job-name={name}", "#SBATCH --nodes=1", "#SBATCH --ntasks=1",
                  f"#SBATCH --cpus-per-task={th}", f"#SBATCH --mem={mem}G", f"#SBATCH --time={args.time}",
                  f"#SBATCH --output={log}/%x-%j.out"]
        if args.partition: lines.append(f"#SBATCH --partition={args.partition}")
        if args.account: lines.append(f"#SBATCH --account={args.account}")
    elif scheduler == "pbs":
        lines += [f"#PBS -N {name}", f"#PBS -l select=1:ncpus={th}:mem={mem}gb", f"#PBS -l walltime={args.time}",
                  f"#PBS -j oe", f"#PBS -o {log}/"]
        if args.queue: lines.append(f"#PBS -q {args.queue}")
        if args.account: lines.append(f"#PBS -A {args.account}")
    elif scheduler == "sge":
        lines += [f"#$ -N {name}", f"#$ -pe smp {th}", f"#$ -l h_vmem={max(1, mem // th)}G",
                  f"#$ -l h_rt={args.time}", "#$ -cwd", "#$ -j y", f"#$ -o {log}/"]
        if args.queue: lines.append(f"#$ -q {args.queue}")
    if args.extra:
        prefix = {"slurm": "#SBATCH", "pbs": "#PBS", "sge": "#$"}[scheduler]
        lines.append(f"{prefix} {args.extra}")
    lines += ["set -euo pipefail"]
    from .config import data_home
    lines.append(f"export ONCOMOSAIC_HOME={shlex.quote(str(data_home()))}")
    lines.append(" ".join([shlex.quote(exe), "run", *map(shlex.quote, run_argv),
                           "--threads", str(th), "--memory", str(mem)]))
    return "\n".join(lines) + "\n"


def submit(scheduler: str, args, run_argv: list[str]) -> int:
    text = job_script(scheduler, args, run_argv)
    out = Path(args.outdir).resolve()
    (out / "logs").mkdir(parents=True, exist_ok=True)
    script = out / f"oncomosaic.{scheduler}.sh"
    script.write_text(text)
    print(f"job script: {script}")
    if args.print:
        print(text)
        return 0
    cmd = {"slurm": "sbatch", "pbs": "qsub", "sge": "qsub"}[scheduler]
    if not shutil.which(cmd):
        print(f"'{cmd}' not found on this machine; submit the script yourself:  {cmd} {script}")
        return 1
    return subprocess.call([cmd, str(script)])
