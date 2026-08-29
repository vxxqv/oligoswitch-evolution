rule mixed_effects_transition_model:
    input:
        features="results/full_scale/modeling/transition_features.csv"
    output:
        coefficients="results/full_scale/modeling/mixed_effects_coefficients.csv",
        diagnostics="results/full_scale/modeling/mixed_effects_diagnostics.csv"
    log:
        "results/full_scale/logs/mixed_effects.log"
    conda:
        "../../envs/modeling.yaml"
    shell:
        "Rscript R/fit_transition_models.R {input.features} {output.coefficients} "
        "{output.diagnostics} > {log} 2>&1"

rule external_tool_preflight:
    input:
        "config/resource_lock.json"
    output:
        "results/full_scale/runtime_preflight.json"
    shell:
        "python scripts/preflight_runtime.py --output {output}"
