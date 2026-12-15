"""Read-based KEGG annotation (arm B of the read-vs-assembly comparison).

Per sample: reads -> one FASTA -> FragGeneScan protein fragments -> chunks ->
hmmscan against KOfam (same command as the MAG `kegg` rule) -> KO counts per
read pair with the same KOfam cutoffs as the MAG annotation.

Expects the Snakefile to define READ_SAMPLES: {sample: {"r1": path, "r2": path}}.
Read pairs are written to the FASTA as `<id>.m1` / `<id>.m2`; FragGeneScan then
names each fragment `<id>.m<mate>_<start>_<end>_<strand>`, which is what
count_read_kos.py parses to find the pair and mate.
"""

import importlib.util
import os
from pathlib import Path

PACKAGE_DIR = config["package_dir"]
registry_path = Path(PACKAGE_DIR) / "database_registry.py"
registry_spec = importlib.util.spec_from_file_location("drakkar_database_registry", registry_path)
if registry_spec is None or registry_spec.loader is None:
    raise ImportError(f"Unable to load database registry from {registry_path}")
database_registry = importlib.util.module_from_spec(registry_spec)
registry_spec.loader.exec_module(database_registry)

SEQKIT_MODULE = config["SEQKIT_MODULE"]
FRAGGENESCAN_MODULE = config["FRAGGENESCAN_MODULE"]
HMMER_MODULE = config["HMMER_MODULE"]

KEGG_DB = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"]))
KEGG_DB_KOLIST = str(database_registry.database_artifact_path("kegg", config["KEGG_DB"], "_ko_list.tsv"))

# Protein fragments per hmmscan job, FragGeneScan threads, hmmscan time per chunk.
READS_CHUNK_FRAGMENTS = positive_config_int("reads_chunk_fragments", 200000)
READS_FGS_THREADS = positive_config_int("reads_fgs_threads", 8)
READS_HMMSCAN_MINUTES = positive_config_int("reads_hmmscan_minutes", 720)

READS_DIR = f"{OUTPUT_DIR}/reads_annotating"

rule reads_to_fasta:
    input:
        r1=lambda wildcards: READ_SAMPLES[wildcards.sample]["r1"],
        r2=lambda wildcards: READ_SAMPLES[wildcards.sample]["r2"]
    output:
        fna=temp(f"{READS_DIR}/fasta/{{sample}}.fna"),
        pairs=f"{READS_DIR}/fasta/{{sample}}.npairs"
    threads: 1
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(2*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(30, int(input.size_mb * 0.2)) * 2 ** (attempt - 1))
    message: "Writing reads of {wildcards.sample} as one FASTA with mate tags..."
    shell:
        r"""
        mkdir -p $(dirname {output.fna:q})
        # R1 then R2. Read id = first header token without @ and any /1 or /2.
        zcat {input.r1:q} | awk -v counts={output.pairs:q} '
            NR%4==1 {{ id=substr($1,2); sub(/\/[12]$/,"",id); print ">" id ".m1"; np++ }}
            NR%4==2 {{ print }}
            END {{ print np+0 > counts }}' > {output.fna:q}
        zcat {input.r2:q} | awk '
            NR%4==1 {{ id=substr($1,2); sub(/\/[12]$/,"",id); print ">" id ".m2" }}
            NR%4==2 {{ print }}' >> {output.fna:q}
        """


rule reads_fraggenescan:
    input:
        f"{READS_DIR}/fasta/{{sample}}.fna"
    output:
        faa=f"{READS_DIR}/fraggenescan/{{sample}}.faa"
    params:
        fgs_module=FRAGGENESCAN_MODULE,
        prefix=lambda wildcards: f"{READS_DIR}/fraggenescan/{wildcards.sample}"
    threads: READS_FGS_THREADS
    resources:
        # Starting guesses; tune after the pilot run.
        mem_mb=lambda wildcards, input, attempt: cap_mem_mb(max(8*1024, int(input.size_mb * 2)) * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(60, int(input.size_mb * 0.5)) * 2 ** (attempt - 1))
    message: "Predicting protein fragments from reads of {wildcards.sample}..."
    shell:
        r"""
        module purge
        module load {params.fgs_module}
        mkdir -p $(dirname {output.faa:q})
        # Short-read mode (-complete=0) with the Illumina 0.5% error model.
        run_FragGeneScan.pl -genome={input:q} -out={params.prefix:q} \
            -complete=0 -train=illumina_5 -thread={threads}
        # Only the protein file is used downstream.
        rm -f {params.prefix:q}.ffn {params.prefix:q}.out {params.prefix:q}.gff
        """


checkpoint reads_split_fragments:
    input:
        f"{READS_DIR}/fraggenescan/{{sample}}.faa"
    output:
        chunks=directory(f"{READS_DIR}/chunks/{{sample}}"),
        nfrag=f"{READS_DIR}/chunks/{{sample}}.nfragments"
    params:
        seqkit_module=SEQKIT_MODULE,
        size=READS_CHUNK_FRAGMENTS
    threads: 4
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(4*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, input, attempt: cap_runtime(max(15, int(input.size_mb * 0.05)) * 2 ** (attempt - 1))
    message: "Splitting fragments of {wildcards.sample} into chunks..."
    shell:
        r"""
        module purge
        module load {params.seqkit_module}
        mkdir -p {output.chunks:q}
        # Writes {wildcards.sample}.part_001.faa, .part_002.faa, ...
        seqkit split2 -j {threads} -s {params.size} -O {output.chunks:q} {input:q}
        grep -c '^>' {input:q} > {output.nfrag:q} || true
        """


rule reads_kegg_chunk:
    wildcard_constraints:
        part=r"\d+"
    input:
        f"{READS_DIR}/chunks/{{sample}}/{{sample}}.part_{{part}}.faa"
    output:
        tsv=f"{READS_DIR}/kegg/{{sample}}/{{sample}}.part_{{part}}.tsv"
    params:
        hmmer_module=HMMER_MODULE,
        db=KEGG_DB
    threads: 1
    resources:
        mem_mb=lambda wildcards, attempt: cap_mem_mb(8*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, attempt: cap_runtime(READS_HMMSCAN_MINUTES * 2 ** (attempt - 1))
    message: "Annotating KEGG orthologs of fragment chunk {wildcards.part} of {wildcards.sample}..."
    shell:
        r"""
        module purge
        module load {params.hmmer_module}
        mkdir -p $(dirname {output.tsv:q})
        # Same permissive reporting as the MAG kegg rule: the KOfam cutoffs are
        # applied later by parse_kegg in count_read_kos.py. The full text output
        # is discarded to save disk.
        hmmscan --cpu {threads} -o /dev/null --tblout {output.tsv:q} -E 10 --domE 10 --noali {params.db:q} {input:q}
        """


def reads_kegg_tables(wildcards):
    """hmmscan tables of every chunk; evaluated after the split checkpoint ran."""
    chunk_dir = checkpoints.reads_split_fragments.get(sample=wildcards.sample).output.chunks
    parts = glob_wildcards(os.path.join(chunk_dir, f"{wildcards.sample}.part_{{part}}.faa")).part
    return expand(
        f"{READS_DIR}/kegg/{{sample}}/{{sample}}.part_{{part}}.tsv",
        sample=wildcards.sample,
        part=sorted(parts),
    )


rule reads_count_kos:
    input:
        tables=reads_kegg_tables,
        pairs=f"{READS_DIR}/fasta/{{sample}}.npairs",
        nfrag=f"{READS_DIR}/chunks/{{sample}}.nfragments"
    output:
        counts=f"{READS_DIR}/counts/{{sample}}_ko_counts.tsv",
        summary=f"{READS_DIR}/counts/{{sample}}_summary.tsv"
    params:
        package_dir=PACKAGE_DIR,
        kolist=KEGG_DB_KOLIST
    threads: 1
    conda:
        f"{PACKAGE_DIR}/workflow/envs/annotating_function.yaml"
    resources:
        # Holds every (pair, KO) combination in memory; measure in the pilot.
        mem_mb=lambda wildcards, attempt: cap_mem_mb(16*1024 * 2 ** (attempt - 1)),
        runtime=lambda wildcards, attempt: cap_runtime(120 * 2 ** (attempt - 1))
    message: "Counting KOs per read pair for {wildcards.sample}..."
    shell:
        r"""
        PYTHON_BIN="${{CONDA_PREFIX}}/bin/python"
        mkdir -p $(dirname {output.counts:q})
        $PYTHON_BIN {params.package_dir}/workflow/scripts/count_read_kos.py \
            --tblout {input.tables} \
            --ko-list {params.kolist:q} \
            --sample {wildcards.sample:q} \
            --total-pairs $(cat {input.pairs:q}) \
            --total-fragments $(cat {input.nfrag:q}) \
            --out-counts {output.counts:q} \
            --out-summary {output.summary:q}
        """
