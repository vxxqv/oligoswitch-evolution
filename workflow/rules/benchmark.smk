rule benchmark_features:
    input:
        "data/manifests/download_manifest.csv"
    output:
        "results/benchmark/assembly_features.csv",
        "results/benchmark/interface_features.csv",
        "results/benchmark/homolog_geometry.csv",
        "results/benchmark/provenance.json",
        "figures/benchmark/benchmark_interface_contacts.svg"
    log:
        "logs/benchmark_features.log"
    shell:
        "python scripts/run_benchmark.py > {log} 2>&1"

rule empirical_hero_figures:
    input:
        "results/benchmark/assembly_features.csv",
        "results/benchmark/interface_features.csv",
        "results/benchmark/homolog_geometry.csv"
    output:
        "results/empirical_atlas/mapped_interface_contrasts.csv",
        "results/empirical_atlas/residue_position_events.csv",
        "results/empirical_atlas/pairwise_sequence_identity.csv",
        "results/empirical_atlas/assembly_principal_coordinates.csv",
        "results/empirical_atlas/hero_figure_metadata.json",
        "figures/main/fig01_empirical_structural_atlas.png",
        "figures/main/fig02_empirical_mechanism_atlas.png",
        "figures/main/fig03_residue_interface_rewiring.png"
    log:
        "logs/empirical_hero_figures.log"
    shell:
        "python scripts/run_empirical_hero_figures.py > {log} 2>&1"

rule release_audit:
    input:
        "results/benchmark/provenance.json"
    output:
        touch("results/release_audit.ok")
    log:
        "logs/release_audit.log"
    shell:
        "python scripts/verify_release.py > {log} 2>&1"
