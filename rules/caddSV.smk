rule bed_for_cadd:
    input:
        rules.svafotate.output.svaf
    output:
        bed = base_out + "/4.ANNOTATION/CADDSV/" + "id_" + config["proj_name"] + ".bed"
        #config = base_out + "/4.ANNOTATION/CADDSV/" + config["proj_name"] + ".config.yaml"
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=10000,
        cpus_per_task=5
    log:
        config["paths"]["log_dir"] + "/4.ANNOTATION/bed_for_cadd.log"
    benchmark:
        config["paths"]["bench_dir"] + "/4.ANNOTATION/bed_for_cadd.benchmark.tsv"
    envmodules:
        "bcftools/1.17",
        "bedtools2/2.21.0"
    params:
        proj = config["proj_name"]
    message: """ Creating the input bed file for CADDSV """
    shell:
        """
        bcftools view -i 'SVTYPE == "INS" || SVTYPE == "DUP" || SVTYPE == "DEL"' {input} | bcftools query -f "%CHROM\\t%POS\\t%END\\t%SVTYPE\\n" | bedtools sort -i - > {output.bed} 2> {log}
        """

SDIR = os.path.dirname(config['cadd_config']['snakefile'])
module cadd_sv:
    snakefile: config['cadd_config']['snakefile']
    config: config['cadd_config']

use rule * from cadd_sv as cadd_sv_*

use rule prep_chr1 from cadd_sv as cadd_sv_prep_chr1 with:
    input:
        rules.bed_for_cadd.output.bed


rule output_fixing:
    input:
        'output/' + config["proj_name"] + '_score.bed'
    output:
        tab = base_out + "/4.ANNOTATION/CADDSV/" + config["proj_name"] + '.caddSV.annotated.tab'
    resources:
        partition="EPYC",
        runtime=5760,
        mem_mb=30000,
        cpus_per_task=3
    log:
        config["paths"]["log_dir"] + "/4.ANNOTATION/cadd_bed_fixing.log"
    benchmark:
        config["paths"]["bench_dir"] + "/4.ANNOTATION/cadd_bed_fixing.benchmark.tsv"
    message: """ Trasforming CADDSV output! """
    shell:
        """
        cat <(echo -e "CHROM\\tSTART\\tEND\\tTYPE\\tCADDSV") <(cut -f1-4,6 {input} | awk -F'\\t' 'BEGIN{{OFS=FS}}{{print "chr",$0}}') > {output.tab} 2> {log}
        """
    

    
    
