#!/usr/bin/env nextflow
/*
 * Zostera :: truthset workflow. Query assemblies in; minimap2 alignments,
 * svim-asm SV VCFs, SyRI synteny/rearrangement calls (chromosome-scale only),
 * and reference gene coverage (PAV check) out (PLAN.md 3.4, 3.6; docs/workflows.md).
 *
 *   MINIMAP2_ASM (asm5/asm10, --eqx --cs)
 *     -> SORT_ASM_BAM                     -> assemblies/<ID>/<ID>.vs.<REF>.bam(.bai)
 *     -> SVIM_ASM_CALL -> INDEX_SV_VCF    -> assemblies/<ID>/<ID>.vs.<REF>.svim_asm.{vcf.gz,vcf.gz.tbi,summary.tsv}
 *     -> PREPARE_SYRI -> SYRI_CALL        -> assemblies/<ID>/<ID>.vs.<REF>.syri.{vcf,out,summary}  (level == chromosome)
 *     -> GENE_PRESENCE                    -> assemblies/<ID>/<ID>.vs.<REF>.gene_coverage.tsv.gz
 *     -> RUN_MANIFEST
 *
 *   zostera truthset-samplesheet --source figshare --out samplesheets/truthset.tsv
 *   nextflow run workflows/truthset -profile klone --samplesheet samplesheets/truthset.tsv
 *   nextflow run workflows/truthset -profile test -stub
 */

nextflow.enable.dsl = 2

include { MINIMAP2_ASM; SORT_ASM_BAM; SVIM_ASM_CALL; INDEX_SV_VCF; PREPARE_SYRI; SYRI_CALL; GENE_PRESENCE } from '../../modules/truthset.nf'

// The assembly sample sheet, checked whole before anything runs.
def readSheet(path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { it.trim() }
    def header = lines[0].split('\t', -1) as List
    def missing = ['assembly_id', 'level'] - header
    if (missing) error "${path}: missing column(s) ${missing}"
    def rows = lines.drop(1).collect { line ->
        def v = line.split('\t', -1) as List
        [header, v + [''] * Math.max(0, header.size() - v.size())].transpose().collectEntries()
    }
    if (!rows) error "${path} has no rows"
    def dup = rows.countBy { it.assembly_id }.findAll { it.value > 1 }.keySet()
    if (dup) error "${path}: assembly_id(s) listed twice: ${dup.take(5)}"
    rows.each { r ->
        if (!(r.assembly_id ==~ /[A-Za-z0-9._-]+/)) error "${path}: assembly_id ${r.assembly_id} is not path-safe"
        if (r.assembly_id == params.genome_assembly.toString()) {
            error "${path}: query assembly ${r.assembly_id} matches reference genome_assembly"
        }
        r.level = r.level.toString().trim().toLowerCase()
        if (!(r.level in ['chromosome', 'scaffold', 'contig'])) {
            error "${path}: ${r.assembly_id} level must be chromosome, scaffold, or contig (got ${r.level})"
        }
        r.species = r.species ?: ''
        r.preset = r.preset ?: params.minimap2_preset.toString()
        r.fasta = r.fasta ?: "${params.reference_dir}/${r.assembly_id}/genomic.fna"
        if (!file(r.fasta).exists()) error "${path}: FASTA not found for ${r.assembly_id}: ${r.fasta}"
    }
    return rows
}

// The FASTA of the reference bundle: alignment_fasta in reference_provenance.json.
def alignmentFasta(String bundle) {
    def prov = file("${bundle}/reference_provenance.json")
    if (!prov.exists()) error "${bundle} has no reference_provenance.json; fetch it first: zostera fetch-reference"
    return new groovy.json.JsonSlurper().parse(prov.toFile()).alignment_fasta ?: 'genomic.fna'
}

// Tool versions, parameters and the sample sheet, written by Nextflow itself.
process RUN_MANIFEST {
    publishDir "${params.outdir}/runs/${workflow.runName}", mode: params.publish_mode

    input:
    val versions
    val samplesheet
    val run_params

    output:
    path "run_manifest.json"
    path "samplesheet.tsv"

    exec:
    def doc = new groovy.json.JsonSlurper().parseText(run_params)
    doc.versions = parseVersions(versions)
    task.workDir.resolve('run_manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(doc)) + '\n'
    task.workDir.resolve('samplesheet.tsv').text = samplesheet
}

workflow {
    if (!params.samplesheet) error "--samplesheet is required (zostera truthset-samplesheet)"
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fastaName = alignmentFasta(bundle)
    def refFasta = file("${bundle}/${fastaName}", checkIfExists: true)
    def refFai   = file("${bundle}/${fastaName}.fai")
    if (!refFai.exists()) error "${refFai} is missing; run workflows/reference first"
    def genesBed = file("${bundle}/features/genes.bed")
    def runGenes = params.run_gene_presence && genesBed.exists()

    def rows = readSheet(params.samplesheet)
    def nChr = rows.count { it.level == 'chromosome' }
    log.info "truthset: ${rows.size()} assembl(y/ies) (${nChr} chromosome, ${rows.size() - nChr} scaffold/contig) -> ${params.genome_assembly}"
    if (params.run_syri && rows.size() > nChr) {
        log.info "truthset: skipping SYRI_CALL for ${rows.size() - nChr} non-chromosome assembl(y/ies)"
    }
    if (params.run_gene_presence && !genesBed.exists()) {
        log.info "truthset: ${genesBed} missing; skipping GENE_PRESENCE"
    }

    query_ch = Channel.fromList(rows).map { r ->
        def meta = [assembly_id: r.assembly_id, species: r.species, level: r.level, preset: r.preset]
        tuple(meta, file(r.fasta))
    }

    MINIMAP2_ASM(query_ch, refFasta)
    SORT_ASM_BAM(MINIMAP2_ASM.out.sam)
    SVIM_ASM_CALL(SORT_ASM_BAM.out.bam, refFasta, refFai)
    INDEX_SV_VCF(SVIM_ASM_CALL.out.vcf)

    versions = MINIMAP2_ASM.out.versions.first().map { it.text }
        .mix(SORT_ASM_BAM.out.versions.first().map { it.text })
        .mix(SVIM_ASM_CALL.out.versions.first().map { it.text })
        .mix(INDEX_SV_VCF.out.versions.first().map { it.text })
    done = INDEX_SV_VCF.out.vcf.filter { false }

    if (params.run_syri && nChr > 0) {
        syri_ch = query_ch
            .filter { it[0].level == 'chromosome' }
            .map { meta, qfa -> tuple(meta.assembly_id, meta, qfa) }
            .join(SORT_ASM_BAM.out.bam.map { meta, bam, bai -> tuple(meta.assembly_id, bam, bai) })
            .map { id, meta, qfa, bam, bai -> tuple(meta, qfa, bam, bai) }
        PREPARE_SYRI(syri_ch, refFasta, refFai)
        SYRI_CALL(PREPARE_SYRI.out.syri_in)
        versions = versions.mix(SYRI_CALL.out.versions.first().map { it.text })
        done = done.mix(SYRI_CALL.out.syri.filter { false })
    }

    if (runGenes) {
        GENE_PRESENCE(SORT_ASM_BAM.out.bam, genesBed)
        versions = versions.mix(GENE_PRESENCE.out.versions.first().map { it.text })
        done = done.mix(GENE_PRESENCE.out.cov.filter { false })
    }

    def run_params = groovy.json.JsonOutput.toJson([
        workflow: 'truthset', genome_assembly: params.genome_assembly, alignment_fasta: fastaName,
        samplesheet: params.samplesheet.toString(), assemblies: rows.size(), chromosome_assemblies: nChr,
        minimap2_preset: params.minimap2_preset, minimap2_args: params.minimap2_args,
        min_sv_size: params.min_sv_size, svim_asm_args: params.svim_asm_args,
        run_syri: params.run_syri, syri_chrom_regex: params.syri_chrom_regex, syri_args: params.syri_args,
        run_gene_presence: runGenes,
        profile: workflow.profile, nextflow_version: nextflow.version.toString(), run_name: workflow.runName,
        commit: workflow.commitId ?: gitCommit(), session: workflow.sessionId.toString(), stub: workflow.stubRun,
    ])
    RUN_MANIFEST(versions.mix(done).collect(), file(params.samplesheet).text, run_params)
}

// versions_*.yml texts ("PROCESS:\n  tool: \"x.y\"") -> [PROCESS: [tool: 'x.y']]
def parseVersions(List texts) {
    def out = [:]
    texts.findAll { it }.sort().each { text ->
        def proc = null
        text.eachLine { line ->
            if (!line.startsWith(' ')) { proc = line.trim().replaceAll(/:$/, ''); out[proc] = [:] }
            else if (line.contains(':')) {
                def (k, v) = line.trim().split(':', 2) as List
                out[proc][k.trim()] = v.trim().replaceAll(/^"|"$/, '')
            }
        }
    }
    return out
}

def gitCommit() {
    try {
        def proc = ['git', '-C', projectDir.toString(), 'rev-parse', 'HEAD'].execute()
        proc.waitFor()
        return proc.exitValue() == 0 ? proc.text.trim() : null
    } catch (Exception ignored) {
        return null
    }
}
