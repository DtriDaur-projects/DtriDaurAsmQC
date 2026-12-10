rule meryl_count:
    input:
        fq = lambda wc: config.get("hifi").get(wc.species),
        #male_r1 = lambda wc: collect(rules.fastp.output.r1, readset=[x for x in config.get("READSETS").keys() if f"{wc.species}_male_" in x]),
        #female_r1 = lambda wc: collect(rules.fastp.output.r1, readset=[x for x in config.get("READSETS").keys() if f"{wc.species}_female_" in x]),
        #male_r2 = lambda wc: collect(rules.fastp.output.r2, readset=[x for x in config.get("READSETS").keys() if f"{wc.species}_male_" in x]),
        #female_r2 = lambda wc: collect(rules.fastp.output.r2, readset=[x for x in config.get("READSETS").keys() if f"{wc.species}_female_" in x]),
    output:
        o = directory("results/merqury/reads/{species}/kmers.meryl")
    params:
        k = 31,
        mem="60G",
    resources:
        runtime=240,
        mem_mb=64000,
        cpus_per_task=24
    threads:
        24
    shell:
        """
        meryl memory={params.mem} threads={threads} k={params.k} count output {output.o} {input}
        """

rule merqury:
    input:
        meryl = rules.meryl_count.output.o,
        g= lambda wc: config.get("ASSEMBLIES").get(wc.species).get(wc.assembly),
    output:
        o = directory("results/merqury/{species}-{assembly}/merqury/")
    resources:
        runtime=24,
        mem_mb=8000,
        cpus_per_task=2
    threads:
        2
    shell:
        """
        mkdir -p {output.o} &&
        cp {input.g} {output.o} &&
        ln -s $(realpath {input.meryl}) {output.o}/kmers.meryl &&
        cd {output.o} &&
        merqury.sh $(basename {input.meryl}) $(basename {input.g}) {wildcards.species} > {wildcards.species}.log
        """
