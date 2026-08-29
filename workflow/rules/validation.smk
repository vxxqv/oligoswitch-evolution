rule deep_numerical_validation:
    input:
        "config/simulation.yaml"
    output:
        manifest="results/validation/simulation_manifest.json",
        fig1="figures/main/fig01_multiscale_workflow.png",
        fig2="figures/main/fig02_ctmc_validation.png",
        fig3="figures/main/fig03_stochastic_mapping.png",
        fig4="figures/main/fig04_sequence_motif_validation.png",
        fig6="figures/main/fig06_prediction_validation.png",
        fig7="figures/main/fig07_mutational_paths.png",
        fig8="figures/main/fig08_free_energy_validation.png"
    conda:
        "../../envs/core.yaml"
    shell:
        "python scripts/run_deep_validation.py"

rule release_audit:
    input:
        benchmark="results/benchmark/provenance.json",
        validation="results/validation/simulation_manifest.json"
    output:
        touch("results/release_audit.ok")
    shell:
        "python scripts/verify_release.py"
