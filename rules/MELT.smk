rule melt:
    input:
        rules.bam_converter.output.align
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/MELT/MELT.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    singularity:
        config["paths"]["sif"]
    params:
        ref = config["paths"]["reference"],
        script = config["algorithms"]["melt"]["script"],
        jar = config["algorithms"]["melt"]["jar"],
        lib = config["algorithms"]["melt"]["lib"],
        gene = config["algorithms"]["melt"]["gene"],
        bowtie = config["algorithms"]["melt"]["bowtie2"],
        cores = "-n 8"
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/MELT/{sample}.MELT.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/MELT/{sample}.benchmark.MELT.tsv"
    message: """ Searching MEI with MELT """
    shell:
        """
        cd {base_out}/1.SV_CALLING/{wildcards.sample}/MELT

        perl {params.script} \
        --bam {input} \
        --ref {params.ref} \
        -mj {params.jar} \
        -ml {params.lib} \
        -mg {params.gene} \
        -bp {params.bowtie} \
        -p {wildcards.sample} \
        -mt ALU,LINE1,SVA,HERVK \
        {params.cores} 2> {log}
        """


