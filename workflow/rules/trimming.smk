# Trimming and adapter removal rules (fastp and cutadapt)

rule trim_adapters_SE:
    input:
        lambda w: smkf.get_sample_fastq1(w.sample),
    output:
        fq1 = temp("Results/{sample}.adap_trimmed.R1.SE.fq.gz"),
        html = "Results/FASTQ_reports/{sample}.SE.fastp.html",
        json = "Results/FASTQ_reports/{sample}.SE.fastp.json",
    log:
        "logs/trim_adapters_SE/{sample}.log",
    threads: 6
    envmodules:
        config["fastp"],
    benchmark:
        "benchmarks/trim_adapters_SE/{sample}.tsv",
    shell:
        """
        fastp \\
          --thread {threads} \\
          -i {input} \\
          --html {output.html} \\
          --json {output.json} \\
          -o {output.fq1} \\
          > {log} 2>&1
        """

rule trim_adapters_PE:
    input:
        unpack(smkf.trim_adapters_PE_input),
    output:
        fq1 = temp("Results/{sample}.adap_trimmed.R1.PE.fq.gz"),
        fq2 = temp("Results/{sample}.adap_trimmed.R2.PE.fq.gz"),
        html = "Results/FASTQ_reports/{sample}.PE.fastp.html",
        json = "Results/FASTQ_reports/{sample}.PE.fastp.json",
    log:
        "logs/trim_adapters_PE/{sample}.log",
    threads: 6
    envmodules:
        config["fastp"],
    benchmark:
        "benchmarks/trim_adapters_PE/{sample}.tsv",
    shell:
        """
        fastp \\
          --thread {threads} \\
          -i {input.fastq1} \\
          -I {input.fastq2} \\
          --html {output.html} \\
          --json {output.json} \\
          -o {output.fq1} \\
          -O {output.fq2} \\
          > {log} 2>&1
        """

# The Adaptase tail (low complexity, median 8 bases) is added to the 3' end of
# each ssDNA fragment, so it is read at the start of read 2 only. Read 1 starts
# at the fragment's genomic 5' end and is left untrimmed. Following IDT's
# "Tail trimming for better data" technical note (RUO22-0691_001), 10 bases are
# removed from the start of read 2, after adapter trimming (fastp).
# Single-end adaptase libraries have no read 2 and skip this rule.
# cutadapt is run on read 2 alone: with no length filter (-m) it writes every
# read, so read 1 and read 2 stay in the same order.
rule trim_adaptase:
    input:
        "Results/{sample}.adap_trimmed.R2.PE.fq.gz",
    output:
        fq2 = temp("Results/{sample}.adap_trimmed.adaptase_trimmed.R2.PE.fq.gz"),
    log:
        "logs/trim_adaptase/{sample}.R2.PE.log",
    threads: 4
    envmodules:
        config["cutadapt"],
    benchmark:
        "benchmarks/trim_adaptase/{sample}.R2.PE.tsv",
    shell:
        """
        cutadapt \\
          --cores {threads} \\
          -u 10 \\
          -o {output.fq2} \\
          {input} \\
          > {log} 2>&1
        """
