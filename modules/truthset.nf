// Phase 2 assembly-based SV truth-set and gene presence/absence workflow (PLAN.md 3.4, 3.6):
//   MINIMAP2_ASM (minimap2 --eqx --cs)
//     -> SORT_ASM_BAM (sorted, indexed BAM)
//     -> SVIM_ASM_CALL -> INDEX_SV_VCF (all query assemblies: BCF/VCF + summary)
//     -> PREPARE_SYRI -> SYRI_CALL (chromosome-scale assemblies only, shared chroms)
//     -> GENE_PRESENCE (bedtools coverage of reference genes.bed)
//
// Outputs follow gannet's layout (data/data_host.yaml):
//   assemblies/<ASSEMBLY_ID>/

// Align one query assembly to the reference with CIGAR =/X (--eqx) and --cs
// tags required by both svim-asm and SyRI.
process MINIMAP2_ASM {
    tag "${meta.assembly_id} (${meta.preset})"
    label 'process_high'
    container 'quay.io/biocontainers/minimap2:2.30--h577a1d6_0'

    input:
    tuple val(meta), path(query_fasta, stageAs: 'query.fna')
    path ref_fasta

    output:
    tuple val(meta), path("${meta.assembly_id}.vs.${params.genome_assembly}.sam"), emit: sam
    path "versions_minimap2.yml", emit: versions

    script:
    def out = "${meta.assembly_id}.vs.${params.genome_assembly}.sam"
    """
    minimap2 -a -x ${meta.preset} --eqx --cs -t ${task.cpus} ${params.minimap2_args} \\
        ${ref_fasta} ${query_fasta} > ${out}
    printf 'MINIMAP2_ASM:\\n  minimap2: "%s"\\n' "\$(minimap2 --version 2>&1 | head -1)" > versions_minimap2.yml
    """

    stub:
    def out = "${meta.assembly_id}.vs.${params.genome_assembly}.sam"
    """
    touch ${out}
    printf 'MINIMAP2_ASM:\\n  minimap2: "stub"\\n' > versions_minimap2.yml
    """
}

// Coordinate-sort and index the assembly-to-reference alignment.
process SORT_ASM_BAM {
    tag "${meta.assembly_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'
    publishDir path: { "${params.outdir}/assemblies/${meta.assembly_id}" }, mode: params.publish_mode, pattern: "*.bam*"

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.assembly_id}.vs.${params.genome_assembly}.bam"), path("${meta.assembly_id}.vs.${params.genome_assembly}.bam.bai"), emit: bam
    path "versions_samtools.yml", emit: versions

    script:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    samtools sort -@ ${task.cpus} -o ${prefix}.bam ${sam}
    samtools index -@ ${task.cpus} ${prefix}.bam
    printf 'SORT_ASM_BAM:\\n  samtools: "%s"\\n' "\$(samtools --version | head -1 | cut -d' ' -f2)" > versions_samtools.yml
    """

    stub:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    touch ${prefix}.bam ${prefix}.bam.bai
    printf 'SORT_ASM_BAM:\\n  samtools: "stub"\\n' > versions_samtools.yml
    """
}

// Call structural variants from a single haploid/collapsed query assembly.
process SVIM_ASM_CALL {
    tag "${meta.assembly_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/svim-asm:1.0.3--pyhdfd78af_0'

    input:
    tuple val(meta), path(bam), path(bai)
    path ref_fasta
    path ref_fai

    output:
    tuple val(meta), path("${meta.assembly_id}.vs.${params.genome_assembly}.svim_asm.vcf"), emit: vcf
    path "versions_svim_asm.yml", emit: versions

    script:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    svim-asm haploid --sample ${meta.assembly_id} --min_sv_size ${params.min_sv_size} \\
        ${params.svim_asm_args} svim_out ${bam} ${ref_fasta}
    mv svim_out/variants.vcf ${prefix}.svim_asm.vcf
    printf 'SVIM_ASM_CALL:\\n  svim-asm: "%s"\\n' "\$(svim-asm --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_svim_asm.yml
    """

    stub:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n' > ${prefix}.svim_asm.vcf
    printf 'SVIM_ASM_CALL:\\n  svim-asm: "stub"\\n' > versions_svim_asm.yml
    """
}

// Sort, bgzip, tabix-index the svim-asm VCF and write a per-SVTYPE summary table.
process INDEX_SV_VCF {
    tag "${meta.assembly_id}"
    label 'process_low'
    container 'quay.io/biocontainers/bcftools:1.23--h3a4d415_0'
    publishDir path: { "${params.outdir}/assemblies/${meta.assembly_id}" }, mode: params.publish_mode, pattern: "*.svim_asm.*"

    input:
    tuple val(meta), path(vcf)

    output:
    tuple val(meta), path("${meta.assembly_id}.vs.${params.genome_assembly}.svim_asm.vcf.gz"), path("${meta.assembly_id}.vs.${params.genome_assembly}.svim_asm.vcf.gz.tbi"), emit: vcf
    path "${meta.assembly_id}.vs.${params.genome_assembly}.svim_asm.summary.tsv", emit: summary
    path "versions_bcftools.yml", emit: versions

    script:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    bcftools sort -Oz -o ${prefix}.svim_asm.vcf.gz ${vcf}
    bcftools index -t ${prefix}.svim_asm.vcf.gz
    {
        printf 'svtype\\tcount\\tmedian_abs_svlen\\tmax_abs_svlen\\n'
        bcftools query -f '%INFO/SVTYPE\\t%INFO/SVLEN\\n' ${prefix}.svim_asm.vcf.gz \\
            | awk -F '\\t' 'NF >= 1 && \$1 != "" { l = \$2 + 0; if (l < 0) l = -l; print \$1 "\\t" l }' \\
            | sort -k1,1 -k2,2n \\
            | awk -F '\\t' '
                function flush() {
                    if (n == 0) return
                    med = (n % 2 ? a[(n + 1) / 2] : (a[n / 2] + a[n / 2 + 1]) / 2)
                    printf "%s\\t%d\\t%.0f\\t%.0f\\n", cur, n, med, a[n]
                    delete a; n = 0
                }
                \$1 != cur { flush(); cur = \$1 }
                { n++; a[n] = \$2 + 0 }
                END { flush() }
            '
    } > ${prefix}.svim_asm.summary.tsv
    printf 'INDEX_SV_VCF:\\n  bcftools: "%s"\\n' "\$(bcftools --version | head -1 | cut -d' ' -f2)" > versions_bcftools.yml
    """

    stub:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    echo | gzip -c > ${prefix}.svim_asm.vcf.gz
    touch ${prefix}.svim_asm.vcf.gz.tbi
    printf 'svtype\\tcount\\tmedian_abs_svlen\\tmax_abs_svlen\\n' > ${prefix}.svim_asm.summary.tsv
    printf 'INDEX_SV_VCF:\\n  bcftools: "stub"\\n' > versions_bcftools.yml
    """
}

// Subset reference, query, and BAM to shared chromosomes matching syri_chrom_regex.
// Avoids SyRI failures from unanchored scaffold name collisions (e.g. scaffold_7
// is 9.1 Mb in v3.1 vs 160 kb in Zmar913-Mar3).
process PREPARE_SYRI {
    tag "${meta.assembly_id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.23.1--ha83d96e_0'

    input:
    tuple val(meta), path(query_fasta, stageAs: 'query.fna'), path(bam), path(bai)
    path ref_fasta
    path ref_fai

    output:
    tuple val(meta), path("ref.chr.fna"), path("qry.chr.fna"), path("aln.chr.bam"), path("aln.chr.bam.bai"), emit: syri_in

    script:
    """
    samtools faidx ${query_fasta}
    awk -F '\\t' -v RE='${params.syri_chrom_regex}' '
        NR == FNR { if (\$1 ~ RE) ref[\$1] = 1; next }
        (\$1 in ref) { print \$1 }
    ' ${ref_fai} ${query_fasta}.fai > shared_chroms.txt
    if [ ! -s shared_chroms.txt ]; then
        echo "No shared chromosomes matched syri_chrom_regex=${params.syri_chrom_regex} for ${meta.assembly_id}" >&2
        exit 1
    fi
    xargs samtools faidx ${ref_fasta} < shared_chroms.txt > ref.chr.fna
    xargs samtools faidx ${query_fasta} < shared_chroms.txt > qry.chr.fna
    samtools view -h ${bam} \\
        | awk -F '\\t' '
            BEGIN { while ((getline l < "shared_chroms.txt") > 0) keep[l] = 1 }
            /^@SQ/ {
                sn = ""
                for (i = 2; i <= NF; i++) if (\$i ~ /^SN:/) { sn = substr(\$i, 4); break }
                if (sn in keep) print
                next
            }
            /^@/ { print; next }
            (\$3 in keep) { print }
        ' \\
        | samtools view -b -o aln.chr.bam -
    samtools index aln.chr.bam
    """

    stub:
    """
    touch ref.chr.fna qry.chr.fna aln.chr.bam aln.chr.bam.bai
    """
}

// Synteny and structural rearrangements (including inversions) with SyRI on shared chromosomes.
process SYRI_CALL {
    tag "${meta.assembly_id}"
    label 'process_medium'
    container 'quay.io/biocontainers/syri:1.8.2--py310h0c14f88_0'
    publishDir path: { "${params.outdir}/assemblies/${meta.assembly_id}" }, mode: params.publish_mode, pattern: "*.syri.*"

    input:
    tuple val(meta), path(ref_chr_fa), path(qry_chr_fa), path(chr_bam), path(chr_bai)

    output:
    tuple val(meta), path("${meta.assembly_id}.vs.${params.genome_assembly}.syri.vcf"), path("${meta.assembly_id}.vs.${params.genome_assembly}.syri.out"), path("${meta.assembly_id}.vs.${params.genome_assembly}.syri.summary"), emit: syri
    path "versions_syri.yml", emit: versions

    script:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    syri -c ${chr_bam} -r ${ref_chr_fa} -q ${qry_chr_fa} -F B --nc ${task.cpus} --prefix ${prefix}. ${params.syri_args}
    printf 'SYRI_CALL:\\n  syri: "%s"\\n' "\$(syri --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_syri.yml
    """

    stub:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    touch ${prefix}.syri.vcf ${prefix}.syri.out ${prefix}.syri.summary
    printf 'SYRI_CALL:\\n  syri: "stub"\\n' > versions_syri.yml
    """
}

// Reference gene breadth of coverage from assembly-to-reference alignment (PAV check).
process GENE_PRESENCE {
    tag "${meta.assembly_id}"
    label 'process_low'
    container 'quay.io/biocontainers/bedtools:2.31.1--h13024bc_3'
    publishDir path: { "${params.outdir}/assemblies/${meta.assembly_id}" }, mode: params.publish_mode, pattern: "*.gene_coverage.tsv.gz"

    input:
    tuple val(meta), path(bam), path(bai)
    path genes_bed

    output:
    tuple val(meta), path("${meta.assembly_id}.vs.${params.genome_assembly}.gene_coverage.tsv.gz"), emit: cov
    path "versions_bedtools.yml", emit: versions

    script:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    {
        printf 'gene_id\\tchrom\\tstart\\tend\\tstrand\\tn_alignments\\tcovered_bp\\tgene_len\\tbreadth\\n'
        bedtools coverage -a ${genes_bed} -b ${bam} \\
            | awk -F '\\t' 'OFS="\\t" { print \$4, \$1, \$2, \$3, \$6, \$7, \$8, \$9, \$10 }'
    } | gzip -c > ${prefix}.gene_coverage.tsv.gz
    printf 'GENE_PRESENCE:\\n  bedtools: "%s"\\n' "\$(bedtools --version 2>&1 | grep -Eo '[0-9]+\\.[0-9]+\\.[0-9]+' | head -1)" > versions_bedtools.yml
    """

    stub:
    def prefix = "${meta.assembly_id}.vs.${params.genome_assembly}"
    """
    printf 'gene_id\\tchrom\\tstart\\tend\\tstrand\\tn_alignments\\tcovered_bp\\tgene_len\\tbreadth\\n' | gzip -c > ${prefix}.gene_coverage.tsv.gz
    printf 'GENE_PRESENCE:\\n  bedtools: "stub"\\n' > versions_bedtools.yml
    """
}
