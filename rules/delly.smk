rule delly_call:
    input:
        rules.bam_converter.output.align
    output:
        dels = temp(base_out + "/1.SV_CALLING/{sample}/DELLY/{sample}.DEL.to_convert.bcf"),
        dl_idx = temp(base_out + "/1.SV_CALLING/{sample}/DELLY/{sample}.DEL.to_convert.bcf.csi"),
        dups = temp(base_out + "/1.SV_CALLING/{sample}/DELLY/{sample}.DUP.to_convert.bcf"),
        dp_idx = temp(base_out + "/1.SV_CALLING/{sample}/DELLY/{sample}.DUP.to_convert.bcf.csi"),
        inv = temp(base_out + "/1.SV_CALLING/{sample}/DELLY/{sample}.INV.to_convert.bcf"),
        iv_idx = temp(base_out + "/1.SV_CALLING/{sample}/DELLY/{sample}.INV.to_convert.bcf.csi")
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    params:
        ref = config["paths"]["reference"]
    conda:
        "../envs/delly.yaml"
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/DELLY/{sample}.DELLY.calling.log",
        config["paths"]["log_dir"] + "/1.SV_CALLING/DELLY/{sample}.DELLY.calling.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/DELLY/{sample}.benchmark.DELLY.calling.tsv"
    message: """ Calling SV using Delly2 """
    shell:
        """
        delly call -g {params.ref} -o {output.dels} -t DEL {input} 2> {log[1]} 1> {log[0]}
        delly call -g {params.ref} -o {output.dups} -t DUP {input} 2>> {log[1]} 1>> {log[0]}
        delly call -g {params.ref} -o {output.inv} -t INV {input} 2>> {log[1]} 1>> {log[0]}
        """
    
rule delly_convert:
    input:
        dels = rules.delly_call.output.dels,
        dups = rules.delly_call.output.dups,
        inv = rules.delly_call.output.inv 
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/DELLY/DELLY.{sample}.vcf"
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=24000,
        cpus_per_task=4
    params:
        script = config["algorithms"]["delly"]["script"],
        args = "0 ALL"
    envmodules:
        "bcftools/1.21"
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/DELLY/{sample}.DELLY.convert.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/DELLY/{sample}.benchmark.DELLY.convert.tsv"
    message: """ Converting Delly2 output """
    shell:
        """
        {params.script} {input.dels},{input.dups},{input.inv} {params.args} > {output.vcf} 2> {log}
        """
