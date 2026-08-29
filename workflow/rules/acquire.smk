rule acquire_benchmark:
    input:
        "data/manifests/benchmark_structures.csv"
    output:
        "data/manifests/download_manifest.csv"
    log:
        "logs/acquire_benchmark.log"
    shell:
        "python scripts/download_assemblies.py --manifest {input} --output-manifest {output} > {log} 2>&1"
