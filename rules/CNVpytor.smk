rule cnvnator:
    input:
        rules.bam_converter.output.align
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/CNVnator/CNVnator.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=80000,
        cpus_per_task=4
    singularity:
        config["paths"]["sif"]
    params:
        cnvnator_script = config["algorithms"]["cnvpytor"]["script"],
        ref = config["paths"]["reference"],
        out_dir = "/1.SV_CALLING/{sample}/CNVnator",
        cnvnator_bin = config["algorithms"]["cnvpytor"]["cnvnator_bin"],
        root_dir = config["algorithms"]["cnvpytor"]["root_dir"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/CNVnator/{sample}.cnvnator.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/CNVnator/{sample}.cnvnator.tsv"
    message: """Running CNVnator!"""
    shell:
        """
        cd {base_out}/{params.out_dir}

        perl {params.cnvnator_script} \
        -b {input} \
        -r {params.ref} \
        -p {wildcards.sample} \
        -cp {params.cnvnator_bin} \
        -rd {params.root_dir} \
        --build 38 2> {log}
        """