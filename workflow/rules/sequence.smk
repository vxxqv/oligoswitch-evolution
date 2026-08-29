"""Full-scale sequence rules.

These rules are opt-in because they require external database snapshots. They
write explicit logs and never replace the bundled validation data.
"""

rule mmseqs_family_clustering:
    input:
        fasta="data/full_scale/proteins.fasta"
    output:
        clusters="results/full_scale/sequence/clusters.tsv"
    log:
        "results/full_scale/logs/mmseqs.log"
    conda:
        "../../envs/sequence.yaml"
    params:
        minimum_identity=config.get("sequence", {}).get("mmseqs_broad_identity", 0.25),
        coverage=config.get("sequence", {}).get("minimum_alignment_coverage", 0.75),
        temporary="results/full_scale/tmp/mmseqs"
    shell:
        "mmseqs easy-cluster {input.fasta} results/full_scale/sequence/mmseqs {params.temporary} "
        "--min-seq-id {params.minimum_identity} -c {params.coverage} --cov-mode 0 > {log} 2>&1 && "
        "cp results/full_scale/sequence/mmseqs_cluster.tsv {output.clusters}"

rule mafft_family_alignment:
    input:
        fasta="data/full_scale/families/{family}.fasta"
    output:
        alignment="results/full_scale/sequence/alignments/{family}.fasta"
    log:
        "results/full_scale/logs/mafft/{family}.log"
    conda:
        "../../envs/sequence.yaml"
    shell:
        "mafft --localpair --maxiterate 1000 --thread 1 {input.fasta} > {output.alignment} 2> {log}"

rule trimal_alignment_sensitivity:
    input:
        alignment="results/full_scale/sequence/alignments/{family}.fasta"
    output:
        trimmed="results/full_scale/sequence/trimmed/{family}.fasta"
    log:
        "results/full_scale/logs/trimal/{family}.log"
    conda:
        "../../envs/sequence.yaml"
    shell:
        "trimal -in {input.alignment} -out {output.trimmed} -gt 0.70 2> {log}"

rule meme_family_motifs:
    input:
        alignment="results/full_scale/sequence/trimmed/{family}.fasta"
    output:
        xml="results/full_scale/motifs/{family}/meme.xml"
    log:
        "results/full_scale/logs/meme/{family}.log"
    conda:
        "../../envs/sequence.yaml"
    shell:
        "meme {input.alignment} -protein -mod zoops -minw 4 -maxw 15 "
        "-nmotifs 20 -oc results/full_scale/motifs/{wildcards.family} > {log} 2>&1"
