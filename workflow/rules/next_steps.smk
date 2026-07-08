rule natural_topology_indel_function_latent:
    input:
        structures="data/manifests/natural_structures.csv",
        settings="config/next_steps.yaml"
    output:
        topology="results/next_steps/assembly_topology.tsv",
        contrasts="results/next_steps/topology_contrasts.tsv",
        indels="results/next_steps/natural_indel_events.tsv",
        function="results/next_steps/interface_ligand_proximity.tsv",
        latent="results/next_steps/latent_validation.tsv",
        bootstrap="results/next_steps/latent_paired_improvement_bootstrap.tsv",
        stability="results/next_steps/evidence_stability_surface.tsv",
        summary="results/next_steps/summary.json",
        figure_natural="figures/main/fig11_natural_topology_indel_function.png",
        figure_latent="figures/main/fig12_latent_state_robustness.png"
    conda:
        "../../envs/next_steps.yaml"
    shell:
        "python scripts/run_next_steps_analysis.py"

