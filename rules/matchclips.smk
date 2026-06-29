rule matchclip:
    #wildcard_constraints:
        #chr="chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)$"
    input:
        #base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/BAM/{sample}.{chr}.bam"
        rules.bam_split.output.bam
    output:
        out = temp(base_out + "/1.SV_CALLING/{sample}/MATCHCLIP/{chr}/MATCHCLIP.{sample}.vcf")
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=60000,
        cpus_per_task=10
    params:
        bnr = config["algorithms"]["matchclips"]["bin"],
        run_script = config["algorithms"]["matchclips"]["run"],
        ref = config["paths"]["reference"],
        out_dir = "1.SV_CALLING/{sample}/MATCHCLIP/{chr}"
    singularity: sif_sand
    message:
        """ Calling SV using MATCHCLIP on {wildcards.chr} for sample {wildcards.sample}! """
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/MATCHCLIP/{chr}/{sample}.{chr}.MATCHCLIP.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/MATCHCLIP/{chr}/{sample}.{chr}.MATCHCLIP.benchmark.tsv"
    shell:
        """
        cd {base_out}/{params.out_dir}
        {params.run_script} -b {input} -r {params.ref} -cp {params.bnr} -p {wildcards.sample} -c {wildcards.chr} -n 10 2> {log}
        """

rule concat_matchclip:
    input:
        lambda sample: get_all_sv_vcf(sample, tool="MATCHCLIP")
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/MATCHCLIP/MATCHCLIP.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/MATCHCLIP/{sample}.MATCHCLIP_concat.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/MATCHCLIP/{sample}.benchmark.MATCHCLIP_concat.tsv"
    message:
        """ Concatenating MATCHCLIP output splitted by chromosome! """
    shell:
        """
        cat {input} > {output.vcf} 2> {log}
        """

rule clean_matchclip:
    input:
        rules.concat_matchclip.output.vcf
    output:
        tok = 
        base_out + "/1.SV_CALLING/{sample}/MATCHCLIP/MATCHCLIP_clean.token"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=20000,
        cpus_per_task=2
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/MATCHCLIP/{sample}.MATCHCLIP_clean.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/MATCHCLIP/{sample}.benchmark.MATCHCLIP_clean.tsv"
    message:
        """ Cleaning temporary files from MATCHCLIP calling! """
    shell:
        """
        cd {base_out}/1.SV_CALLING/{wildcards.sample}/MATCHCLIP
        rm -r chr* 2>&1 {log} && touch {output.tok}
        """


