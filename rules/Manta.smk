rule manta_config:
    input:
        rules.bam_converter.output.align
    output:
        script = base_out + "/1.SV_CALLING/{sample}/Manta/runWorkflow.py"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=1000,
        cpus_per_task=1
    params:
        rundir = base_out + "/1.SV_CALLING/{sample}/Manta",
        ref = config["paths"]["reference"],
        reg = config["paths"]["contigs"]
    conda:
        config["algorithms"]["manta"]["manta_env"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Manta/{sample}.Manta_config.log",
        config["paths"]["log_dir"] + "/1.SV_CALLING/Manta/{sample}.Manta_config.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Manta/{sample}.benchmark.Manta_config.tsv"
    message: """ Manta configuration """
    shell:
        """
        configManta.py \
        --bam {input} \
        --referenceFasta {params.ref} \
        --callRegions {params.reg} \
        --runDir {params.rundir} 2> {log[1]} 1> {log[0]}
        """

rule manta_calling:
    input:
        rules.manta_config.output.script
    output:
        sv = base_out + "/1.SV_CALLING/{sample}/Manta/results/variants/diploidSV.vcf.gz",
        can_sv = base_out + "/1.SV_CALLING/{sample}/Manta/results/variants/candidateSV.vcf.gz",
        indel = base_out + "/1.SV_CALLING/{sample}/Manta/results/variants/candidateSmallIndels.vcf.gz"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    conda:
        config["algorithms"]["manta"]["manta_env"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Manta/{sample}.manta_calling.log",
        config["paths"]["log_dir"] + "/1.SV_CALLING/Manta/{sample}.manta_calling.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Manta/{sample}.benchmark.manta_calling.tsv"
    message: """ Running Manta for SV detection """
    shell:
        """
        {input} \
        -m local \
        -j 8 \
        -g 48 2> {log[1]} 1> {log[0]}
        """

rule manta_convert:
    input:
        rules.manta_calling.output.sv
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/Manta/Manta.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=24000,
        cpus_per_task=4
    singularity:
        config["paths"]["sif"]
    params:
        convert_script = config["algorithms"]["manta"]["script"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Manta/{sample}.manta_converting.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Manta/{sample}.benchmark.manta_converting.tsv"
    message: """ Converting Manta VCF """
    shell:
        """
        perl {params.convert_script} {input} 0 ALL > {output.vcf} 2> {log} &&
        rm -r {base_out}/1.SV_CALLING/{wildcards.sample}/Manta/*ork* {base_out}/1.SV_CALLING/{wildcards.sample}/Manta/results
        """


    
