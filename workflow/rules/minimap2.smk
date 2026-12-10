rule minimap2_final_vs_ref:
    input:
        final = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("final"),
        ref = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("ref"),
    output:
        paf = "results/minimap2-final-vs-ref/{species}.paf",
    threads: 48
    resources:
        runtime=12,
        mem_mb=64000,
        cpus_per_task=48
    shell:
        """
        minimap2 -xasm5 -t {threads} {input.ref} {input.final} > {output.paf}
        """