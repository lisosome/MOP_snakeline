rule wham_calling:
    input:
        rules.bam_converter.output.align,
        rules.bam_converter.output.idx
    output:
        cnvrt = temp(base_out + "/1.SV_CALLING/{sample}/Wham/{sample}.to_convert.vcf")
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    singularity:
        config["paths"]["sif"]
    params:
        ref = config["paths"]["reference"],
        cores = "-x 4",
        out_dir = "/1.SV_CALLING/{sample}/Wham",
        whamg_path = config["algorithms"]["whamg"]["sing_path"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Wham/{sample}.Wham_calling.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Wham/{sample}.benchmark.Wham_calling.tsv"
    message: """ Calling SV with Wham """
    shell:
        """
        cd {base_out}/{params.out_dir}
        # ponytail: dropped -c -W isolation flags; add singularity_args per-rule if whamg needs a clean env
        {params.whamg_path} -f {input[0]} -a {params.ref} {params.cores} > {output.cnvrt} 2> {log}
        """

rule wham_convert:
    input:
        rules.wham_calling.output.cnvrt
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/Wham/Wham.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=24000,
        cpus_per_task=4
    params:
        script = config["algorithms"]["whamg"]["script"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Wham/{sample}.Wham_convert.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Wham/{sample}.benchmark.Wham_convert.tsv"
    message: """ Converting Whamg output """
    shell:
        """
        {params.script} {input} 0 > {output.vcf} 2> {log}
        """



