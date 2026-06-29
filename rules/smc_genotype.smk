rule smc:
    input:
        rules.joint_call.output.vcf,
        rules.sex_manifest.output.tsv
    output:
        gt = base_out + "/3.SMC/" + config["proj_name"] + ".vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=96000,
        cpus_per_task=16
    log:
        config["paths"]["log_dir"] + "/3.SMC/smc_genotyping.log",
        config["paths"]["log_dir"] + "/3.SMC/smc_genotyping.err"
    benchmark:
        config["paths"]["bench_dir"] + "/3.SMC/smc_genotyping.benchmark.tsv"
    params:
        mop = config["joint_call"]["mopline"],
        lr = config["joint_call"]["multiLR"],
        out_dir = "3.SMC",
        proj = config["proj_name"],
        sample_dir = "1.SV_CALLING"
    conda:
        "../envs/smc.yaml"
    message: """ Executing SMC genotyping """
    shell:
        """
        {params.mop} smc -v {input} -ts 9tools \
        -od {base_out}/{params.out_dir} \
        -sd {base_out}/{params.sample_dir} \
        -g {input[1]} \
        -b 38 \
        -p {params.proj} -n 16
        """