rule lumpy_discordant:
    input:
        rules.bam_converter.output.align
    output:
        disc = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.discordant.sort.bam"),
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=72000,
        cpus_per_task=12
    envmodules:
        "samtools/1.21"
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Lumpy/{sample}.Lumpy_discordant.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Lumpy/{sample}.benchmark.Lumpy_discordant.tsv"
    message: """ Creating Lumpy discordant reads BAM for {wildcards.sample}! """
    shell:
        """
        samtools view -@ 12 -uF 0x0002 {input} | samtools view -@ 12 -uF 0x100 - | samtools view -@ 12 -uF 0x0004 - | samtools view -@ 12 -uF 0x0008 - | samtools view -@ 12 -uF 0x0400 - | samtools sort -@ 12 - -T {wildcards.sample}.discordant.sort -o {output.disc}
        """

rule lumpy_split_reads:
    input:
        rules.bam_converter.output.align
    output:
        sr = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.sr.sort.bam"),
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=72000,
        cpus_per_task=12
    conda:
        "../envs/lumpy.yaml"
    params:
        lumpy_scripts = config["algorithms"]["lumpy"]["lumpy_scripts"],
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Lumpy/{sample}.split_reads.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Lumpy/{sample}.benchmark.split_reads.tsv"
    message: """ Creating Lumpy split reads reads BAM for {wildcards.sample}! """
    shell:
        """
        samtools view -h {input} | {params.lumpy_scripts}/extractSplitReads_BwaMem -i stdin | samtools view -Sb - | samtools sort - -T {wildcards.sample}.sr.sort -o {output.sr}
        """

rule samtools_stats:
    input:
        rules.bam_converter.output.align
    output:
        #avg_ins = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.av_insert_size"),
        #ins_std = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.insert_size_std"),
        #avg_read_len = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.avg_read_len"),
        samst = base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.samtools.stats.tsv",
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=60000,
        cpus_per_task=10
    #params:
        #wdir = "1.SV_CALLING/{sample}/Lumpy",
        #pre_script = os.path.join(workflow.basedir, "scripts/lumpy_preprocess.py")
    envmodules:
        "samtools/1.17",
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Lumpy/{sample}.samtools_stats.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Lumpy/{sample}.benchmark.samtools_stats.tsv"
    message: """ Calculating samtools stats for Lumpy execution for {wildcards.sample}! """
    shell:
        """
        samtools stats -@ 10 {input} > {output.samst} 2> {log}
        """

rule lumpy_histo:
    input:
        rules.bam_converter.output.align,
        rules.samtools_stats.output.samst,
    output:
        histo = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.histo"),
        final_stats = temp(base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.insert_size_final_stats")
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=36000,
        cpus_per_task=6
    conda:
        "../envs/lumpy.yaml"
    params:
        lumpy_scripts = config["algorithms"]["lumpy"]["lumpy_scripts"],
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Lumpy/{sample}.histo.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Lumpy/{sample}.benchmark.histo.tsv"
    message: """ Creating Lumpy insert size statistics {wildcards.sample}! """
    shell:
        """
        ins_sd="$(printf "%.0f" $(grep 'insert size standard deviation' {input[1]} | cut -f3))"
        ave_readlen="$(printf "%.0f" $(grep 'average length' {input[1]} | cut -f3))"

        echo "Average read length: ${{ave_readlen}}" >> {log}
        echo "Insert size std: ${{ins_sd}}" >> {log}

        samtools view {input[0]} | tail -n+100000 | python {params.lumpy_scripts}/pairend_distro.py -r ${{ave_readlen}} -X ${{ins_sd}} -N 10000 -o {output.histo} > {output.final_stats} 2>> {log} || echo $? 2>> {log}      
        """

rule lumpy_call:
    input:
        rules.lumpy_discordant.output.disc,
        rules.lumpy_split_reads.output.sr,
        rules.lumpy_histo.output.histo,
        rules.lumpy_histo.output.final_stats,
        rules.samtools_stats.output.samst
    output:
        tocl = base_out + "/1.SV_CALLING/{sample}/Lumpy/{sample}.lumpy.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=48000,
        cpus_per_task=8
    params:
        args = "-mw 4 -tt 0.0",
        tmp_dir = config["paths"]["tmp_dir"]
    conda:
        "../envs/lumpy.yaml"
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Lumpy/{sample}.Lumpy_calling.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Lumpy/{sample}.benchmark.Lumpy_calling.tsv"
    message: """ Calling SV with Lumpy for {wildcards.sample}!"""
    shell:
        """
        ave_inssize="$(printf "%.0f" $(cut -f1 {input[3]} | cut -d ":" -f2))"
        ins_sd="$(printf "%.0f" $(cut -f2 {input[3]} | cut -d ":" -f2))"
        ave_readlen="$(printf "%.0f" $(grep 'average length' {input[4]} | cut -f3))"

        calltemp=$(mktemp -d -p {params.tmp_dir} -t lumpy_call_{wildcards.sample}-XXXXXXXXXX)
        
        lumpy {params.args} -t ${{calltemp}}/{wildcards.sample} \
        -pe bam_file:{input[0]},histo_file:{input[2]},mean:${{ave_inssize}},stdev:${{ins_sd}},read_length:${{ave_readlen}},min_non_overlap:150,discordant_z:4,back_distance:20,weight:1,id:1,min_mapping_threshold:20 \
        -sr bam_file:{input[1]},back_distance:20,weight:1,id:2,min_mapping_threshold:20 > {output.tocl} 2> {log}
        """

rule convert_lumpy:
    input:
        rules.lumpy_call.output.tocl
    output:
        conv = base_out + "/1.SV_CALLING/{sample}/Lumpy/Lumpy.{sample}.vcf"
    resources:
        partition="THIN",
        runtime=5760,
        mem_mb=18000,
        cpus_per_task=3
    params:
        convert_script = config["algorithms"]["lumpy"]["convert_script"]
    log:
        config["paths"]["log_dir"] + "/1.SV_CALLING/Lumpy/{sample}.Lumpy_converting.log"
    benchmark:
        config["paths"]["bench_dir"] + "/1.SV_CALLING/Lumpy/{sample}.benchmark.Lumpy_converting.tsv"
    message: """ Converting Lumpy output for {wildcards.sample}! """
    shell:
        """
        {params.convert_script} {input} 0 ALL > {output.conv} 2> {log}
        """
















