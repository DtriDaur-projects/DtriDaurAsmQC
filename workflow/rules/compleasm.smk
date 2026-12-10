# -------------------------------------------------
# Completeness: compleasm/BUSCO
# -------------------------------------------------
localrules: compleasm_dl
rule compleasm_dl:
    output:
        directory("results/compleasm/mb_downloads")
    resources:
        mem_mb=16000,
        cpus_per_task=1,
        runtime=240,
    log:
        "results/logs/compleasm/compleasm.download.log"
    shell:
        """
        pixi run -e compleasm compleasm download -L {output} diptera
        """

rule compleasm_run:
    input:
        dl = "results/compleasm/mb_downloads",
        fa = lambda wc: config.get("ASSEMBLIES").get(wc.species).get(wc.assembly),
    output:
        directory("results/compleasm/{species}-{assembly}")
    resources:
        mem_mb=24000,
        cpus_per_task=48,
        runtime=60,
    threads:
        48
    #log:
    #    "results/logs/compleasm/{species}.{assembly}.log"
    shell:
        """
        pixi run -e compleasm compleasm run -t {threads} -a {input.fa} -l diptera -L {input.dl} -o {output}
        """
