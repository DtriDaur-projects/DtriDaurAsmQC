
rule fastp:
    """
    We trimmed reads from the combined fastqs for each library with fastp with
    default parameters.
    """
    input:
        r1=lambda wc: config.get("READSETS").get(wc.readset).get("r1"),
        r2=lambda wc: config.get("READSETS").get(wc.readset).get("r2"),
    output:
        r1 = "results/fastp/{readset}_r1.trimmed.fq.gz",
        r2 = "results/fastp/{readset}_r2.trimmed.fq.gz",
        html = "results/fastp/{readset}_fastp.html",
        json = "results/fastp/{readset}_fastp.json"
    threads:
        6
    resources:
        runtime=60,
        mem_mb=64000,
        cpus=4
    priority: 3
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
        --out1 {output.r1} --out2 {output.r2} \
        -j {output.json} -h {output.html} \
        -w {threads} -R {wildcards.readset}_fastp
        """


# see Carvalho and Clark, 2013 for details on the pipeline
# https://genome.cshlp.org/content/suppl/2013/09/24/gr.156034.113.DC1/Supplemental_Material_Ykmer_ms_SM.pdf
# https://genome.cshlp.org/content/genome/suppl/2013/09/24/gr.156034.113.DC1/Supplemental_Material_Ykmer_ms_SM.pdf

# and here for the script
#https://genome.cshlp.org/content/23/11/1894/suppl/DC1


# -----------------------------------------------------------------------------
# YGS rd 1 (pre-purge)
# -----------------------------------------------------------------------------


# ----------------
# get female kmers
# ----------------

rule ygs_filter_female_reads_0:
    """
    note that the order of the flags seems to be required to avoid error
    """
    input:
        raw=lambda wc: collect(rules.fastp.output.r1, readset=[x for x in config.get("READSETS").keys() if f"{wc.species}_female_" in x]),
    output:
        #unzip=temp("results/assembly/ygs/{species}/female.fastq"),
        jelly="results/ygs/{species}/female.jelly"
    log:
        "results/logs/ygs_filter_female_short_reads_0/{species}.log"
    params:
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=128000,
        cpus_per_task=64,
        runtime=180,
    shell:
        """
        jellyfish count --mer-len={params.k} --size=10G --output={output.jelly} --quality-start=33 -C \
            --min-quality=20 --counter-len=4 --threads={resources.cpus_per_task} \
            <(zcat {input.raw}) 2> {log}
        """

rule ygs_filter_female_reads:
    """
    uses 3 libraries, so increase min count versus ygs runs from prior assembly
    """
    input:
        rules.ygs_filter_female_reads_0.output.jelly
    output:
        tmp = temp("results/ygs/{species}/female.fasta"),
        fasta = "results/ygs/{species}/female.fasta.gz",
    log:
        "results/logs/ygs_filter_female_short_reads/{species}.log"
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        jellyfish dump --lower-count=5 {input} > {output.tmp} 2> {log}
        gzip -k {output.tmp}
        """

rule ygs_female_bit_array:
    input:
        rules.ygs_filter_female_reads.output.fasta,
    output:
        trace="results/ygs/{species}/female.trace.gz",
        partial="results/ygs/{species}/female.trace_result",
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {input})
        cd $(dirname {input})
        perl $YGSPATH kmer_size={params.k} mode=trace trace=$fname 
        """


# ----------------------------
# male/validating bit array
# ----------------------------

rule ygs_filter_male_reads_0:
    """
    note that the order of the flags seems to be required to avoid error
    """
    input:
        raw = lambda wc: config.get("hifi").get(wc.species)
    output:
        jelly="results/ygs/{species}/male.jelly"
    log:
        "results/logs/ygs_filter_male_reads_0/{species}.log"
    params:
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=128000,
        cpus_per_task=64,
        runtime=360,
    shell:
        """
        jellyfish count --mer-len={params.k} --size=10G --output={output.jelly} --quality-start=33 -C \
            --min-quality=20 --counter-len=4 --threads={resources.cpus_per_task} \
            <(zcat {input.raw}) 2> {log}
        """


rule ygs_filter_male_reads:
    """
    per ygs paper supp file instructions, difference between here and female is lower-count
    """
    input:
        rules.ygs_filter_male_reads_0.output.jelly
    output:
        tmp = temp("results/ygs/{species}/male.fasta"),
        fasta = "results/ygs/{species}/male.fasta.gz",
    log:
        "results/logs/ygs_filter_male_reads/{species}.log"
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        jellyfish dump --lower-count=1 {input} > {output.tmp} 2> {log}
        gzip -k {output.tmp}
        """

rule ygs_validating_bit_array:
    input:
        rules.ygs_filter_male_reads.output.fasta,
    output:
        trace="results/ygs/{species}/male.trace.gz",
        partial="results/ygs/{species}/male.trace_result",
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=40,
    shell:
        """
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {input})
        cd $(dirname {input})
        perl $YGSPATH kmer_size={params.k} mode=trace trace=$fname 
        """

# ----------------
# get repetitive bit array
# ----------------

rule ygs_repetitive_bit_array:
    """
    apparently slow on large contigs, but hasn't been an issue for me so far
    done on primary fa to avoid filtering out kmers that are present in both the primary and
    alternative contigs - if they're present in two copies (1 p + 1 a) they would not be considered
    in the final run step of ygs
    """
    input:
        lambda wc: config.get("ASSEMBLIES").get(wc.species).get("primary"),
    output:
        fa = "results/ygs/{species}/{assembly}.fa.gz",
        ctg="results/ygs/{species}/{assembly}.ctg_rep.gz",
        gen="results/ygs/{species}/{assembly}.gen_rep.gz",
        partial="results/ygs/{species}/{assembly}.contig_result",
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=128000,
        cpus_per_task=1,
        runtime=180,
    shell:
        """
        gzip -c {input} > {output.fa}
        YGSPATH=$(realpath {params.ygspath})
        fname=$(basename {output.fa})
        cd $(dirname {output.fa})
        perl $YGSPATH kmer_size={params.k} mode=contig contig=$fname 
        """

# ----------------
# final run
# ----------------
rule ygs_final_run:
    input:
        contig =  lambda wc: config.get("ASSEMBLIES").get(wc.species).get(wc.assembly),
        # the whole post jbat asm contig = rules.ygs_repetitive_bit_array.output.fa,
        trace = rules.ygs_female_bit_array.output.trace,
        gen_rep = rules.ygs_repetitive_bit_array.output.gen,
        male_trace = rules.ygs_validating_bit_array.output.trace,
    output:
        final="results/ygs/{species}/{assembly}_female_male.final_result",
        fa = "results/ygs/{species}/{assembly}.fa",
    params:
        ygspath = config.get("YGS_SCRIPT"),
        k = config.get("YGS_KMER_SIZE")
    resources:
        mem_mb=12000,
        cpus_per_task=1,
        runtime=60*9,
    shell:
        """
        cp {input.contig} {output.fa}
        YGSPATH=$(realpath {params.ygspath})
        cd $(dirname {output.final})
        perl $YGSPATH kmer_size={params.k} mode=final_run contig=$(basename {output.fa}) trace=$(basename {input.trace}) gen_rep=$(basename {input.gen_rep}) male_trace=$(basename {input.male_trace})
        """

localrules: ygs_parse_final_run
rule ygs_parse_final_run:
    input:
        rules.ygs_final_run.output.final
    output:
        tsv = "results/ygs/{species}/{species}.{assembly}.ygs.tsv",
    shell:
        """
        echo 'ctg\ttotal_kmers\tP_SC_UK\tP_VSC_UK' > {output.tsv}
        grep ">" {input} | tr -d '>' | tr -s '[:blank:]' '\t' | cut -f 1,3,8,11 >> {output.tsv}
        """

# rule separate_contigs_by_ygs:
#     input:
#         tsv = rules.ygs_parse_final_run.output.tsv,
#         fa = rules.hifiasm.output.primary_fa,
#     output:
#         ytxt="results/assembly/ygs/{species}/y_linked.txt",
#         y="results/assembly/ygs/{species}/y_linked.fasta",
#         nony="results/assembly/ygs/{species}/non_y.fasta",
#     params:
#         cutoff = lambda wc: config.get("YGS_CUTOFF").get(wc.species)
#     singularity:
#         "docker://quay.io/biocontainers/seqkit:2.8.1--h9ee0642_0"
#     resources:
#         mem_mb=6000,
#         cpus_per_task=1,
#         runtime=10,
#     shell:
#         """
#         awk -F'\t' '$4 >= {params.cutoff}' {input} | cut -f 1 > {output.ytxt}
        
#         seqkit grep -r -n -f {output.ytxt} {input.fa} > {output.y}
#         seqkit grep -v -r -n -f {output.ytxt} {input.fa} > {output.nony}
#         """

