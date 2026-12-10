rule quast_lg:
    input:
        final = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("final"),
        primary = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("primary"),
        primalt = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("primalt"),
        hap1 = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("hap1"),
        hap2 = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("hap2"),
        pacbio = lambda wc: config.get("hifi").get(wc.species),
        ref = lambda wc: config.get("ASSEMBLIES").get(wc.species).get("ref"),
    output:
        odir = directory("results/quast-lg/{species}"),
    threads: 48
    resources:
        runtime=840,
        mem_mb=128000,
        cpus_per_task=48
    shell:
        """
        quast-lg.py \
            --labels final,primary,primalt,hap1,hap2 \
            -r {input.ref} \
            --pacbio {input.pacbio} \
            -o {output.odir} \
            -t {threads}  $(realpath {input.final}) \
            $(realpath {input.primary}) $(realpath {input.primalt}) $(realpath {input.hap1}) $(realpath {input.hap2})
        """