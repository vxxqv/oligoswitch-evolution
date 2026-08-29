# Optional rules are deliberately absent from rule all. Each stops if the named
# executable or required empirical input is missing, preventing placeholder output.

rule alignment_sensitivity_external:
    input:
        fasta="data/curated/{family}/sequences.fasta"
    output:
        mafft="results/full_scale/{family}/alignment.mafft.fasta",
        clustalo="results/full_scale/{family}/alignment.clustalo.fasta",
        prank="results/full_scale/{family}/alignment.prank.best.fas"
    conda:
        "../../envs/sequence_external.yaml"
    shell:
        "mafft --localpair --maxiterate 1000 {input.fasta} > {output.mafft} && "
        "clustalo --force --threads 1 -i {input.fasta} -o {output.clustalo} && "
        "prank -d={input.fasta} -o=results/full_scale/{wildcards.family}/alignment.prank -F"

rule iupred3_annotation_external:
    input:
        fasta="data/curated/{family}/representative.fasta"
    output:
        "results/full_scale/{family}/iupred3_long.tsv"
    conda:
        "../../envs/sequence_external.yaml"
    shell:
        "iupred3.py {input.fasta} long > {output}"

rule foldseek_remote_homology_external:
    input:
        query="data/curated/{family}/representative.pdb",
        database=lambda wildcards: config.get("foldseek_database", "resources/foldseek/pdb")
    output:
        "results/full_scale/{family}/foldseek_hits.tsv"
    conda:
        "../../envs/structure_external.yaml"
    shell:
        "foldseek easy-search {input.query} {input.database} {output} work/foldseek/{wildcards.family} --format-output query,target,evalue,bits,alntmscore,qtmscore,ttmscore"

rule colabfold_competing_stoichiometries_external:
    input:
        fasta="data/deep_cases/{case}/competing_stoichiometries.fasta"
    output:
        directory("results/deep_cases/{case}/colabfold")
    conda:
        "../../envs/structure_prediction.yaml"
    shell:
        "colabfold_batch --num-recycle 6 --num-models 5 --amber --use-gpu-relax {input.fasta} {output}"

rule gromacs_replicate_external:
    input:
        tpr="data/deep_cases/{case}/replicate_{replicate}.tpr"
    output:
        xtc="results/deep_cases/{case}/md/replicate_{replicate}.xtc",
        log="results/deep_cases/{case}/md/replicate_{replicate}.log"
    conda:
        "../../envs/md.yaml"
    shell:
        "gmx mdrun -s {input.tpr} -deffnm results/deep_cases/{wildcards.case}/md/replicate_{wildcards.replicate} -ntmpi 1"
