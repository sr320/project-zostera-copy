#!/usr/bin/env nextflow
/*
 * Zostera :: call workflow. Per-sample CRAM in; short-read SV evidence
 * (delly, manta, CNVpytor) and SNP/indel gVCFs out (PLAN.md 3.4; docs/workflows.md).
 *
 *   NUCLEAR_REGIONS (non-organelle BEDs from .fai + features/organelles.bed)
 *     -> DELLY_CALL (paired-end only)     -> evidence/<BP>/<sample>/*.delly.bcf(.csi)
 *     -> MANTA_CALL (paired-end only)     -> evidence/<BP>/<sample>/*.manta.{diploidSV,candidateSmallIndels}.vcf.gz(.tbi)
 *     -> CNVPYTOR_CALL (all samples)      -> evidence/<BP>/<sample>/*.cnvpytor.{pytor,tsv}
 *     -> BCFTOOLS_CALL (all samples)      -> evidence/<BP>/<sample>/*.snps.g.vcf.gz(.tbi), .snps.stats.txt
 *     -> RUN_MANIFEST
 *
 * Pool-seq rows (role == 'pool', e.g. PRJNA891275) are rejected by default
 * because diploid variant/genet calling is invalid on pooled DNA; pass
 * --allow_pools true to override.
 *
 *   nextflow run workflows/call -profile klone --samplesheet samplesheets/call-batch1.tsv
 *   nextflow run workflows/call -profile test -stub          # DAG smoke test
 */

nextflow.enable.dsl = 2

include { NUCLEAR_REGIONS; DELLY_CALL; MANTA_CALL; CNVPYTOR_CALL; BCFTOOLS_CALL } from '../../modules/call.nf'

// The CRAM sample sheet, checked whole before anything runs.
def readSheet(path) {
    def lines = file(path, checkIfExists: true).readLines().findAll { it.trim() }
    def header = lines[0].split('\t', -1) as List
    def missing = ['sample_id', 'bioproject', 'cram', 'crai'] - header
    if (missing) error "${path}: missing column(s) ${missing}"
    def rows = lines.drop(1).collect { line ->
        def v = line.split('\t', -1) as List
        [header, v + [''] * Math.max(0, header.size() - v.size())].transpose().collectEntries()
    }
    if (!rows) error "${path} has no rows"
    def dup = rows.countBy { it.sample_id }.findAll { it.value > 1 }.keySet()
    if (dup) error "${path}: sample_id(s) listed twice: ${dup.take(5)}"
    rows.each { r ->
        if (!(r.sample_id ==~ /[A-Za-z0-9._-]+/)) error "${path}: sample_id ${r.sample_id} is not path-safe"
        r.layout = (r.layout ?: 'PAIRED').toUpperCase()
        if (!(r.layout in ['PAIRED', 'SINGLE'])) error "${path}: ${r.sample_id} layout must be PAIRED or SINGLE"
        r.role = (r.role ?: 'population').toLowerCase()
        if (r.role == 'pool' && !params.allow_pools) {
            error "${path}: ${r.sample_id} (${r.bioproject}) has role=pool (Pool-seq, e.g. PRJNA891275). Diploid SV/SNP calling is disabled for pooled libraries; remove the row or pass --allow_pools true."
        }
        ['bioproject', 'cram', 'crai'].each { c ->
            if (!r[c]) error "${path}: ${r.sample_id} has no ${c}"
        }
    }
    return rows
}

// Resolve a CRAM or CRAI: an absolute path or URL is used directly; a bare
// filename resolves under <cram_source>/<BIOPROJECT>/<sample>/<file>.
def cramFile(String bioproject, String sampleId, String name) {
    if (name ==~ /^(https?|s3|gs):.*/ || name.startsWith('/')) {
        def f = file(name)
        if (name.startsWith('/') && !f.exists()) error "CRAM/CRAI not found: ${f}"
        return f
    }
    def src = params.cram_source.toString().replaceAll('/+$', '')
    def f = file("${src}/${bioproject}/${sampleId}/${name}")
    if (!(src ==~ /^(https?|s3|gs):.*/) && !f.exists()) error "CRAM/CRAI not found: ${f}"
    return f
}

// The FASTA reads were aligned to: alignment_fasta in the bundle's provenance.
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
    if (!params.samplesheet) error "--samplesheet is required (sample_id, bioproject, cram, crai)"
    if (!(params.run_delly || params.run_manta || params.run_cnvpytor || params.run_snps)) {
        error "all callers disabled; enable at least one of run_delly, run_manta, run_cnvpytor, run_snps"
    }
    def bundle = "${params.reference_dir}/${params.genome_assembly}"
    def fastaName = alignmentFasta(bundle)
    def fasta  = file("${bundle}/${fastaName}", checkIfExists: true)
    def fai    = file("${bundle}/${fastaName}.fai")
    if (!fai.exists()) error "${fai} is missing; run workflows/reference first"
    def orgBed = file("${bundle}/features/organelles.bed")
    def organelles = orgBed.exists() ? orgBed : file("${projectDir}/../../assets/NO_FILE")

    def rows = readSheet(params.samplesheet)
    def nSingle = rows.count { it.layout == 'SINGLE' }
    log.info "call: ${rows.size()} sample(s) (${rows.size() - nSingle} paired, ${nSingle} single) -> ${params.genome_assembly}; CRAM from ${params.cram_source}"
    if (nSingle && (params.run_delly || params.run_manta)) {
        log.info "call: skipping DELLY_CALL/MANTA_CALL for ${nSingle} single-end sample(s); paired-end reads are required"
    }

    samples_ch = Channel.fromList(rows).map { r ->
        def meta = [sample_id: r.sample_id, bioproject: r.bioproject, layout: r.layout, role: r.role,
                    nuclear_depth: r.nuclear_depth ?: null]
        tuple(meta, cramFile(r.bioproject, r.sample_id, r.cram), cramFile(r.bioproject, r.sample_id, r.crai))
    }
    paired_ch = samples_ch.filter { it[0].layout == 'PAIRED' }

    NUCLEAR_REGIONS(fai, organelles)

    versions = Channel.empty()
    done = Channel.empty()

    if (params.run_delly) {
        DELLY_CALL(paired_ch, fasta, fai, NUCLEAR_REGIONS.out.exclude_bed)
        versions = versions.mix(DELLY_CALL.out.versions.first().map { it.text })
        done = done.mix(DELLY_CALL.out.bcf.filter { false })
    }
    if (params.run_manta) {
        MANTA_CALL(paired_ch, fasta, fai, NUCLEAR_REGIONS.out.nuclear_bed)
        versions = versions.mix(MANTA_CALL.out.versions.first().map { it.text })
        done = done.mix(MANTA_CALL.out.vcf.filter { false })
    }
    if (params.run_cnvpytor) {
        CNVPYTOR_CALL(samples_ch, fasta, fai)
        versions = versions.mix(CNVPYTOR_CALL.out.versions.first().map { it.text })
        done = done.mix(CNVPYTOR_CALL.out.cnv.filter { false })
    }
    if (params.run_snps) {
        BCFTOOLS_CALL(samples_ch, fasta, fai, NUCLEAR_REGIONS.out.nuclear_bed)
        versions = versions.mix(BCFTOOLS_CALL.out.versions.first().map { it.text })
        done = done.mix(BCFTOOLS_CALL.out.gvcf.filter { false })
    }

    def run_params = groovy.json.JsonOutput.toJson([
        workflow: 'call', genome_assembly: params.genome_assembly, alignment_fasta: fastaName,
        samplesheet: params.samplesheet.toString(),
        cram_source: params.cram_source, samples: rows.size(), paired_samples: rows.size() - nSingle,
        run_delly: params.run_delly, run_manta: params.run_manta,
        run_cnvpytor: params.run_cnvpytor, run_snps: params.run_snps,
        allow_pools: params.allow_pools, min_chrom_len: params.min_chrom_len,
        cnvpytor_bins: params.cnvpytor_bins, snp_min_mq: params.snp_min_mq,
        snp_min_bq: params.snp_min_bq, gvcf_depth: params.gvcf_depth,
        delly_args: params.delly_args, manta_args: params.manta_args,
        mpileup_args: params.mpileup_args, call_args: params.call_args,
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
