rule seqkit_stats_final:
    input:
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("final"),
    output:
        tsv = "results/seqkit/{species}-final.tsv"
    resources:
        runtime=60,
        mem_mb=32000,
        cpus_per_task=24,
    threads:
        24
    log:
        "results/logs/seqkit/{species}-final.log"
    shell:
        """
        seqkit stats -j {threads} -G "- . N X" -Ta {input.fa} > {output.tsv}
        """

rule seqkit_fx2tab_final:
    input:
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("final"),
    output:
        tsv = "results/seqkit/{species}-final.per-seq.tsv"
    resources:
        runtime=60,
        mem_mb=32000,
        cpus_per_task=24,
    threads:
        24
    log:
        "results/logs/seqkit/{species}-final.per-seq.log"
    shell:
        """
        seqkit fx2tab -H -n -l --gc -C N -C X -B X -B N -j {threads} {input.fa} > {output.tsv}
        """

rule seqkit_fx2tab_ref:
    input:
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("ref"),
    output:
        tsv = "results/seqkit/{species}-ref.per-seq.tsv"
    resources:
        runtime=60,
        mem_mb=32000,
        cpus_per_task=24,
    threads:
        24
    log:
        "results/logs/seqkit/{species}-ref.per-seq.log"
    shell:
        """
        seqkit fx2tab -H -n -l --gc -C N -C X -B X -B N -j {threads} {input.fa} > {output.tsv}
        """
