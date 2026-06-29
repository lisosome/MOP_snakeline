rule softsv_calling:
    #wildcard_constraints:
        #chr="chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)$"
    input:
        rules.bam_split.output.bam
    output:
        #tocl = temp(base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/VCF/SoftSV.{sample}.{chr}.vcf")
        tok = base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/SoftSV.{sample}.{chr}.token"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    singularity:
        config["paths"]["sif"]
    params:
        softsv_bin = config["algorithms"]["softsv"]["bin"],
        out_dir = "1.SV_CALLING/{sample}/SoftSV/{chr}/VCF"
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/SoftSV/{chr}/{sample}.{chr}.SoftSV_calling.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/SoftSV/{chr}/{sample}.{chr}.benchmark.SoftSV_calling.tsv"
    message: """ Calling SV with SoftSV for {wildcards.sample} on chromosome {wildcards.chr} """
    shell:
        """
        mkdir -p {base_out}/{params.out_dir}
        {params.softsv_bin} -i {input} -r {wildcards.chr} -o {base_out}/{params.out_dir} && touch {output.tok}
        """
#{params.run_script} -b /input/{wildcards.sample}.{wildcards.chr}.bam -r /reference/{params.ref_name} -p {wildcards.sample}.{wildcards.chr} -cp {params.softsv_bin} -c {wildcards.chr} 2> {log}
rule convert_softsv:
    input:
        rules.softsv_calling.output.tok
    output:
        temp(base_out + "/1.SV_CALLING/{sample}/SoftSV/{chr}/VCF/SoftSV.{sample}.{chr}.vcf")
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=18000,
        cpus_per_task=3
    params:
        convert_script = config["algorithms"]["softsv"]["convert_script"]
    log:
        log = config["paths"]["log_dir"] + "/1.SV_CALLING/SoftSV/{chr}/{sample}.{chr}.SoftSV_converting.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/SoftSV/{chr}/{sample}.{chr}.benchmark.SoftSV_converting.tsv"
    message: """ Converting SoftSV output for {wildcards.sample} on chromosome {wildcards.chr}! """
    run:
        import glob
        import os
        with open(log.log, "w") as log:
            file_patterns = ['deletions*.txt', 'inversions*.txt', 'insertion*.txt', 'tandems*.txt', 'translocation*.txt']
            matching_files = []
            wdir = os.path.join(base_out, f"1.SV_CALLING/{wildcards.sample}/SoftSV/{wildcards.chr}/VCF")
            log.write(f"searching in the following directory: {wdir}\n")
            for pattern in file_patterns:
                files = glob.glob(os.path.join(wdir, pattern))
                log.write(f"The following SoftSV output files were found: {', '.join(files)}\n")
                existing_files = [file for file in files if os.path.exists(file)]
                log.write(f"The follwing files exist: {', '.join(existing_files)}\n")
                matching_files.extend(existing_files)
            file_str = ','.join(matching_files)
            log.write(f"The final string is {file_str}\n")
            log.write(f"The command will be {params.convert_script} {file_str} 0 37 {wildcards.chr} > {output}\n")
            cmd = f"""{params.convert_script} {file_str} 0 37 {wildcards.chr} > {output}"""
            shell(cmd)

rule concat_softsv:
    input:
        get_all_softsv_vcf
    output:
        vcf = base_out + "/1.SV_CALLING/{sample}/SoftSV/SoftSV.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=18000,
        cpus_per_task=3
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/SoftSV/{sample}.SoftSV_concat.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/SoftSV/{sample}.benchmark.SoftSV_concat.tsv"
    #params:
        #work_dir = base_out + "/1.SV_CALLING/{sample}/SoftSV"
    message:
        """ Concatenating SoftSV output splitted by chromosome! """
    shell:
        """
        cat {input} > {output.vcf} 2> {log}
        """










#cat {work_dir}/SoftSV.{wildcard.sample}.chr{1..22}.vcf {work_dir}/SoftSV.{wildcard.sample}.chrX.vcf {work_dir}/SoftSV.{wildcard.sample}.chrY.vcf > {output.vcf}    


