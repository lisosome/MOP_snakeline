rule inGAP:
    input:
        base_out + "/0.BAM/{sample}/{sample}.sorted.fixedmate.bam"
    output:
        out = temp(base_out + "/1.SV_CALLING/{sample}/inGAP/{chr}/inGAP.{sample}.vcf"),
        #fa = temp(config["paths"]["reference"] + ".{chr}.fa")
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=105000,
        cpus_per_task=5
    params:
        jar = config["algorithms"]["inGAP"]["jar"],
        run_script = config["algorithms"]["inGAP"]["run"],
        ref = config["paths"]["reference"],
        out_dir = "1.SV_CALLING/{sample}/inGAP/{chr}"
    #envmodules:
    #    "samtools/1.17",
    #    "java/19.0.1"
    singularity: sif_sand
    message:
        """ Calling SV using inGAP on {wildcards.chr} for sample {wildcards.sample}! """
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/inGAP/{chr}/{sample}.{chr}.inGAP.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/inGAP/{chr}/{sample}.{chr}.inGAP.benchmark.tsv"
    shell:
        """
        cd {base_out}/{params.out_dir}
        {params.run_script} -b {input} -r {params.ref} -ij {params.jar} -p {wildcards.sample} -c {wildcards.chr} 2> {log}
        """

rule concat_inGAP:
    input:
        get_all_ingap_vcf
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/inGAP/inGAP.{sample}.vcf"
    resources:
         partition="THIN",
         runtime=5760,
         mem_mb=48000,
         cpus_per_task=8
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/inGAP/{sample}.inGAP_concat.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/inGAP/{sample}.benchmark.inGAP_concat.tsv"
    message:
        """ Concatenating inGAP output splitted by chromosome! """
    shell:
        """
        cat {input} > {output.vcf} 2> {log}
        """
rule clean_inGAP:
    input:
        rules.concat_inGAP.output.vcf
    output:
        tok = temp(base_out + "/1.SV_CALLING/{sample}/inGAP/ingap_clean.token")
    resources:
         partition="THIN",
         runtime=5760,
         mem_mb=20000,
         cpus_per_task=2
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/inGAP/{sample}.inGAP_clean.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/inGAP/{sample}.benchmark.inGAP_clean.tsv"
    message:
        """ Cleaning temporary files from inGAP calling! """
    shell:
        """
        cd {base_out}/1.SV_CALLING/{wildcards.sample}/inGAP
        rm -r chr* 2>&1 {log} && touch {output.tok}
        """

