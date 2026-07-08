rule iqtree_family_tree:
    input:
        alignment="results/full_scale/sequence/trimmed/{family}.fasta"
    output:
        tree="results/full_scale/phylogeny/{family}/{family}.treefile",
        report="results/full_scale/phylogeny/{family}/{family}.iqtree"
    log:
        "results/full_scale/logs/iqtree/{family}.log"
    conda:
        "../../envs/phylogenetics.yaml"
    params:
        prefix=lambda wildcards: f"results/full_scale/phylogeny/{wildcards.family}/{wildcards.family}"
    shell:
        "iqtree2 -s {input.alignment} -m MFP -B 1000 --alrt 1000 --seed 20260827 "
        "-pre {params.prefix} > {log} 2>&1"

rule stochastic_character_maps:
    input:
        tree="results/full_scale/phylogeny/{family}/{family}.treefile",
        states="data/full_scale/states/{family}.csv"
    output:
        summary="results/full_scale/phylogeny/{family}/stochastic_map_summary.csv"
    log:
        "results/full_scale/logs/stochastic_maps/{family}.log"
    conda:
        "../../envs/phylogenetics.yaml"
    shell:
        "Rscript R/stochastic_character_mapping.R {input.tree} {input.states} {output.summary} "
        "20260827 10000 > {log} 2>&1"
