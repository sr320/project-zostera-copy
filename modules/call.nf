// Per-sample structural variant and SNP evidence calling (PLAN.md 3.4):
//   NUCLEAR_REGIONS (non-organelle BEDs for delly/manta/bcftools)
//   -> DELLY_CALL (paired-end SV breakpoints -> BCF)
//   -> MANTA_CALL (paired-end SV breakpoints & small indels -> VCF)
//   -> CNVPYTOR_CALL (read-depth CNVs -> .pytor & TSV)
//   -> BCFTOOLS_CALL (SNP/indel gVCF & stats)
//
// Outputs follow gannet's layout (data/data_host.yaml):
//   evidence/<BIOPROJECT>/<sample>/

// Build exclusion (organelle scaffolds for delly -x) and inclusion (callable
// nuclear contigs for manta --callRegions and bcftools -R) BED files from the
// bundle's FASTA index and optional features/organelles.bed. Scaffolds marked
// `_like` are only partly organelle and remain callable, matching alignqc.
process NUCLEAR_REGIONS {
    tag "${params.genome_assembly}"
    label 'process_low'
    container 'quay.io/biocontainers/bcftools:1.23--h3a4d415_0'

    input:
    path fai
    path organelles

    output:
    path "organelles_exclude.bed", emit: exclude_bed
    tuple path("nuclear_regions.bed.gz"), path("nuclear_regions.bed.gz.tbi"), emit: nuclear_bed

    script:
    def org = organelles.name == 'NO_FILE' ? '/dev/null' : organelles
    """
    awk -F '\\t' -v ORG=${org} -v MINLEN=${params.min_chrom_len} '
        BEGIN {
            while ((getline l < ORG) > 0) {
                split(l, a, "\\t")
                if (a[1] != "" && a[4] !~ /_like\$/) org[a[1]] = 1
            }
        }
        \$1 in org {
            print \$1 "\\t0\\t" \$2 > "organelles_exclude.bed"
            next
        }
        MINLEN + 0 <= 0 || \$2 + 0 >= MINLEN + 0 {
            print \$1 "\\t0\\t" \$2 > "nuclear_regions.bed"
        }
    ' ${fai}
    touch organelles_exclude.bed nuclear_regions.bed
    bgzip -f nuclear_regions.bed
    tabix -p bed nuclear_regions.bed.gz
    """

    stub:
    """
    touch organelles_exclude.bed
    echo | gzip -c > nuclear_regions.bed.gz
    touch nuclear_regions.bed.gz.tbi
    """
}

// Per-sample structural variant calling with Delly (paired-end only).
process DELLY_CALL {
    tag "${meta.sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/delly:1.3.3--h4d20210_0'
    publishDir path: { "${params.outdir}/evidence/${meta.bioproject}/${meta.sample_id}" }, mode: params.publish_mode, pattern: "*.delly.bcf*"

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai
    path exclude_bed

    output:
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.delly.bcf"), path("${meta.sample_id}.${params.genome_assembly}.delly.bcf.csi"), emit: bcf
    path "versions_delly.yml", emit: versions

    script:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    exclude_opt=""
    if [ -s "${exclude_bed}" ]; then
        exclude_opt="-x ${exclude_bed}"
    fi
    OMP_NUM_THREADS=${task.cpus} delly call -g ${fasta} \$exclude_opt ${params.delly_args} -o ${prefix}.delly.bcf ${cram}
    printf 'DELLY_CALL:\\n  delly: "%s"\\n' "\$(delly --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_delly.yml
    """

    stub:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    touch ${prefix}.delly.bcf ${prefix}.delly.bcf.csi
    printf 'DELLY_CALL:\\n  delly: "stub"\\n' > versions_delly.yml
    """
}

// Per-sample structural variant calling with Manta (paired-end only).
process MANTA_CALL {
    tag "${meta.sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/manta:1.6.0--py27h9948957_6'
    publishDir path: { "${params.outdir}/evidence/${meta.bioproject}/${meta.sample_id}" }, mode: params.publish_mode, pattern: "*.manta.*.vcf.gz*"

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai
    tuple path(nuclear_bed), path(nuclear_tbi)

    output:
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.manta.diploidSV.vcf.gz"), path("${meta.sample_id}.${params.genome_assembly}.manta.diploidSV.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.manta.candidateSmallIndels.vcf.gz"), path("${meta.sample_id}.${params.genome_assembly}.manta.candidateSmallIndels.vcf.gz.tbi"), emit: indels
    path "versions_manta.yml", emit: versions

    script:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    configManta.py --bam ${cram} --referenceFasta ${fasta} --callRegions ${nuclear_bed} --runDir manta_run ${params.manta_args}
    manta_run/runWorkflow.py -m local -j ${task.cpus}
    mv manta_run/results/variants/diploidSV.vcf.gz ${prefix}.manta.diploidSV.vcf.gz
    mv manta_run/results/variants/diploidSV.vcf.gz.tbi ${prefix}.manta.diploidSV.vcf.gz.tbi
    mv manta_run/results/variants/candidateSmallIndels.vcf.gz ${prefix}.manta.candidateSmallIndels.vcf.gz
    mv manta_run/results/variants/candidateSmallIndels.vcf.gz.tbi ${prefix}.manta.candidateSmallIndels.vcf.gz.tbi
    printf 'MANTA_CALL:\\n  manta: "%s"\\n' "\$(configManta.py --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_manta.yml
    """

    stub:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    echo | gzip -c > ${prefix}.manta.diploidSV.vcf.gz
    touch ${prefix}.manta.diploidSV.vcf.gz.tbi
    echo | gzip -c > ${prefix}.manta.candidateSmallIndels.vcf.gz
    touch ${prefix}.manta.candidateSmallIndels.vcf.gz.tbi
    printf 'MANTA_CALL:\\n  manta: "stub"\\n' > versions_manta.yml
    """
}

// Per-sample read-depth CNV calling with CNVpytor (paired- or single-end).
process CNVPYTOR_CALL {
    tag "${meta.sample_id}"
    label 'process_low'
    container 'quay.io/biocontainers/cnvpytor:1.3.2--pyhdfd78af_0'
    publishDir path: { "${params.outdir}/evidence/${meta.bioproject}/${meta.sample_id}" }, mode: params.publish_mode, pattern: "*.cnvpytor.*"

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.cnvpytor.pytor"), path("${meta.sample_id}.${params.genome_assembly}.cnvpytor.tsv"), emit: cnv
    path "versions_cnvpytor.yml", emit: versions

    script:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    def bins = params.cnvpytor_bins.toString().replaceAll(',', ' ').trim()
    """
    cnvpytor -root ${prefix}.cnvpytor.pytor -rd ${cram} -T ${fasta} -j ${task.cpus}
    cnvpytor -root ${prefix}.cnvpytor.pytor -his ${bins}
    cnvpytor -root ${prefix}.cnvpytor.pytor -partition ${bins}
    cnvpytor -root ${prefix}.cnvpytor.pytor -call ${bins} > ${prefix}.cnvpytor.tsv
    printf 'CNVPYTOR_CALL:\\n  cnvpytor: "%s"\\n' "\$(cnvpytor --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_cnvpytor.yml
    """

    stub:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    touch ${prefix}.cnvpytor.pytor ${prefix}.cnvpytor.tsv
    printf 'CNVPYTOR_CALL:\\n  cnvpytor: "stub"\\n' > versions_cnvpytor.yml
    """
}

// Per-sample SNP/indel gVCF calling with bcftools (paired- or single-end).
process BCFTOOLS_CALL {
    tag "${meta.sample_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/bcftools:1.23--h3a4d415_0'
    publishDir path: { "${params.outdir}/evidence/${meta.bioproject}/${meta.sample_id}" }, mode: params.publish_mode, pattern: "*.snps.*"

    input:
    tuple val(meta), path(cram), path(crai)
    path fasta
    path fai
    tuple path(nuclear_bed), path(nuclear_tbi)

    output:
    tuple val(meta), path("${meta.sample_id}.${params.genome_assembly}.snps.g.vcf.gz"), path("${meta.sample_id}.${params.genome_assembly}.snps.g.vcf.gz.tbi"), emit: gvcf
    path "${meta.sample_id}.${params.genome_assembly}.snps.stats.txt", emit: stats
    path "versions_bcftools.yml", emit: versions

    script:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    bcftools mpileup --threads ${task.cpus} -Ou -f ${fasta} -R ${nuclear_bed} \\
        -q ${params.snp_min_mq} -Q ${params.snp_min_bq} -a FORMAT/AD,FORMAT/DP ${params.mpileup_args} ${cram} \\
      | bcftools call --threads ${task.cpus} -m --gvcf ${params.gvcf_depth} ${params.call_args} \\
          -Oz -o ${prefix}.snps.g.vcf.gz
    bcftools index -t --threads ${task.cpus} ${prefix}.snps.g.vcf.gz
    bcftools stats -F ${fasta} ${prefix}.snps.g.vcf.gz > ${prefix}.snps.stats.txt
    printf 'BCFTOOLS_CALL:\\n  bcftools: "%s"\\n' "\$(bcftools --version | head -1 | cut -d' ' -f2)" > versions_bcftools.yml
    """

    stub:
    def prefix = "${meta.sample_id}.${params.genome_assembly}"
    """
    echo | gzip -c > ${prefix}.snps.g.vcf.gz
    touch ${prefix}.snps.g.vcf.gz.tbi ${prefix}.snps.stats.txt
    printf 'BCFTOOLS_CALL:\\n  bcftools: "stub"\\n' > versions_bcftools.yml
    """
}
