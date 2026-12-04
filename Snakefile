# AMD metagenomes vs GTDB rs226 singleton pangenome
# replaces acquire_metadata_w_branchwater_AMD.ipynb

# Read the accession file: strip newlines/whitespace, skip blank lines -> list of accessions
SAMPLE_LST = [x.strip() for x in open("/group/ctbrowngrp6/2026_hehouts_AMD/sra_accessions_AMD.txt") if x.strip()][:3]

# Folder of precomputed wort signatures, one <accession>.sig per SRA metagenome
SRA_SIGS_DIR = "/group/ctbrowngrp5/wort/wort-sra/sigs"
# GTDB rs226 databases: one signature per species (singleton representatives), zipped, one per k-size
GTDB_SIGS = {
    21: "/home/ctbrown/scratch3/2026-gtdb-dl/gtdb-cds-rs226.species.singleton.sig.zip",
    31: "/home/ctbrown/scratch3/2026-gtdb-dl/gtdb-cds-rs226.k31.species.singleton.sig.zip",
}

#KSIZE = [21, 31]
KSIZE = 31

# --------- SLURM settings -----------
SLURM_ACCOUNT   = "ctbrowngrp"
SLURM_PARTITION = "bmh"            # or high2
MANYSEARCH_THREADS = 4
MANYSEARCH_MEM     = "32GB"
MANYSEARCH_RUNTIME = 120            # minutes
# ------------------------------------


rule all:
    input:
        expand("/group/ctbrowngrp6/2026_hehouts_AMD/manysearch/{sample_i}_k{k}.csv",
               k=KSIZE, sample_i=SAMPLE_LST)

# One job per metagenome per k-size. GTDB is the query, the metagenome is 'against'.
rule manysearch:
    input:
        query=lambda w: GTDB_SIGS[int(w.k)],           # picks the database for this job's k
        against=f"{SRA_SIGS_DIR}/{{sample_i}}.sig",    # double braces keep {sample_i} as a wildcard inside the f-string
    output:
        "/group/ctbrowngrp6/2026_hehouts_AMD/manysearch/{sample_i}_k{k}.csv"
    threads: MANYSEARCH_THREADS
    resources:
        mem=MANYSEARCH_MEM,
        runtime=MANYSEARCH_RUNTIME,
        slurm_account=SLURM_ACCOUNT,
        slurm_partition=SLURM_PARTITION,
    conda:
        "/group/ctbrowngrp6/2026_hehouts_AMD/env.yml"
    shell:
      """
        sourmash scripts manysearch \
        -k {wildcards.k} --scaled 1000 --threshold 0 \
        -c {threads} \
        {input.query} \
        {input.against} \
        -o {output}
      """