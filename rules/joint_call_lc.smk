rule create_cov:
    input:
        base_out + "/0.BAM/{sample}/{sample}.sorted.fixedmate.bam"
    output:
        #cov = directory(base_out + "/1.SV_CALLING/{sample}/Cov")
        tok = base_out + "/1.SV_CALLING/{sample}/Cov/create_cov.{sample}.token"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=100000,
        cpus_per_task=20
    priority: 50
    params:
        ref = config["paths"]["reference"],
        out_dir = "1.SV_CALLING/{sample}",
        args = "-sn {sample} -rl 150",
        script = config["joint_call"]["create_cov_script"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/CREATE_COV/{sample}.create_cov.log",
        config["paths"]["log_dir"] + "/1.SV_CALLING/CREATE_COV/{sample}.create_cov.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/CREATE_COV/{sample}.benchmark.create_cov.tsv"
    singularity:
        sif_sand
    message: """ Creating coverage profiles for BAM """
    shell:
        """
        perl {params.script} -b {input} {params.args} -r {params.ref} -sd {base_out}/{params.out_dir} 2> {log[1]} 1> {log[0]} && touch {output.tok}
        """         

checkpoint merging:
    input:
        #sv_fol = base_out + "/1.SV_CALLING"
        rules.create_cov.output.tok
    output:
        mrged = base_out + "/1.SV_CALLING/{sample}/MERGING/{sample}.Merge.ALL.vcf",
        tok = base_out + "/1.SV_CALLING/{sample}/MERGING/{sample}.merging.tok"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    priority: 49
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/MERGING/{sample}.merging.log",
        config["paths"]["log_dir"] + "/1.SV_CALLING/MERGING/{sample}.merging.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/MERGING/{sample}.benchmark.merging.tsv"
    params:
        mop = config["joint_call"]["mopline"],
        mop_args = "merge_9tools_lc -s {sample} -d MERGING -rl 150",
        sv_fol = base_out + "/1.SV_CALLING"
    singularity:
        sif_sand
    message: """ Merging the calls from 9 tools """
    shell:
        """
        cd {params.sv_fol}

        {params.mop} {params.mop_args} 2> {log[1]} 1> {log[0]} && 
        
        if [[ -f {output.mrged} ]];then
            touch {output.tok}
        else
            echo "Merged file for {wildcards.sample} not created"
            exit 1
        fi
        """

rule create_smpl_list:
    input:
        config["paths"]["samples"]
    output:
        lst = base_out + "/1.SV_CALLING/" + config["proj_name"] + ".sample_list_for_coverage_adding.tsv"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=2000,
        cpus_per_task=2
    priority: 48
    singularity:
        sif_sand
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/ADD_COV/sample_list_creation.err"
    message: """ Sample list creation """
    shell:
        """
        tail -n+2 {input} | cut -d " " -f1 > {output.lst} 2> {log}
        """
  
rule add_coverage:
    input:
        vcf = rules.merging.output.mrged,
        lst = rules.create_smpl_list.output.lst,
        tk = rules.merging.output.tok
    output:
        #no_add = base_out + "/1.SV_CALLING/{sample}/MERGING/{sample}.Merge.ALL.noAdd.vcf",
        gt = base_out + "/1.SV_CALLING/{sample}/ADD_COV/{sample}.Merge.ALL.vcf",
        #tok = base_out + "/1.SV_CALLING/{sample}/ADD_COV/{sample}.add_cov.token"
        #rnm = directory(base_out + "/1.SV_CALLING/{sample}/ADD_COV")
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    priority: 47
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/ADD_COV/{sample}.add_cov.log",
        config["paths"]["log_dir"] + "/1.SV_CALLING/ADD_COV/{sample}.add_cov.err"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/ADD_COV/{sample}.benchmark.add_cov.tsv"
    params:
        mop = config["joint_call"]["mopline"],
        mop_args = "-vd MERGING -b 38 -ts 9tools -n 8"
    singularity:
        sif_sand
    message: """ Adding coverage information to merged VCFs """
    shell:
        """
        cd {base_out}/1.SV_CALLING
        {params.mop} add_cov -s {input.lst} {params.mop_args} 2> {log[1]} 1> {log[0]} &&
        mv {input.vcf} {output.gt} 2>> {log[1]} 1>> {log[0]}
        """
rule sex_manifest:
    input:
        man = config["paths"]["samples"]
    output:
        tsv = base_out + "/2.JOINT_CALL/" + config["proj_name"] + ".samples_sex.tsv"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=2000,
        cpus_per_task=2
    priority: 46
    log:
        config["paths"]["log_dir"] + "/2.JOINT_CALL/sample_sex_manifest.err"
    benchmark:
        config["paths"]["bench_dir"] + "/2.JOINT_CALL/sample_sex_manifest.benchmark.tsv"
    singularity:
        sif_sand
    message: """ Creating manifest for sex aware joint calling """
    shell:
        """
        tail -n+2 {input.man} | cut -d " " -f1,3 | awk -F" " 'BEGIN{{OFS="\t"}}{{gsub(/1/, "M", $2);gsub(/2/, "F", $2);print $0}}' > {output.tsv} 2> {log}
        """
   
rule joint_call:
    input:
        rules.create_smpl_list.output.lst,
        rules.sex_manifest.output.tsv,
        expand(base_out + "/1.SV_CALLING/{sample}/ADD_COV/{sample}.Merge.ALL.vcf", sample = sample_names),
        #expand(rules.add_coverage.output.tok)
    output:
        vcf = base_out + "/2.JOINT_CALL/" + config["proj_name"] + ".All-samples.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    priority: 45
    params:
        proj = config["proj_name"],
        add_cov_fol = "ADD_COV",
        out_dir = "2.JOINT_CALL",
        mop = config["joint_call"]["mopline"]
    singularity:
        sif_sand
    log:
        config["paths"]["log_dir"] + "/2.JOINT_CALL/joint_calling.log",
        config["paths"]["log_dir"] + "/2.JOINT_CALL/joint_calling.err"
    benchmark:
        config["paths"]["bench_dir"] + "/2.JOINT_CALL/joint_calling.benchmark.tsv"
    message: """ Joint Calling of SV """
    shell:
        """
        cd {base_out}/1.SV_CALLING
        {params.mop} joint_call -s {input[0]} -md {params.add_cov_fol} -od {base_out}/{params.out_dir} -p {params.proj} -b 38 -g {input[1]} 2> {log[1]} 1> {log[0]}
        """