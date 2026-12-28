nextflow.enable.dsl=2

// Each task works in an isolated directory. Publish native CodeSpring result names.
def shq(value) { "'" + value.toString().replace("'", "'\"'\"'") + "'" }
def csv(paths) { paths instanceof List ? paths.join(',') : paths.toString() }
def scriptPath(name) { shq("${params.scripts}/${name}") }

process TRIM_READS {
    tag "$sample"
    cpus 4
    memory '8 GB'
    publishDir "${params.outdir}/cutadapt", mode: 'copy', overwrite: true, saveAs: { name -> new File(name).name }
    input:
    tuple val(sample), val(trim1), val(trim2), path(r1, stageAs: 'r1??/*'), path(r2, stageAs: 'r2??/*')
    output:
    tuple val(sample), val(trim1), val(trim2), path('trimmed/*')
    script:
    def trimScript = params.paired ? 'cutadapt_PE/cutadapt_PE.sh' : 'cutadapt_SE/cutadapt_SE.sh'
    """
    mkdir -p trimmed
    bash ${scriptPath(trimScript)} ${shq(params.min_length)} ${shq(params.adapter1)} ${shq(params.adapter2)} ${shq("trimmed/${trim1}")} ${shq("trimmed/${trim2}")} ${shq(csv(r1))} ${shq(csv(r2))}
    """
}

process QUALITY_CONTROL {
    tag "$sample"
    cpus 4
    memory '4 GB'
    publishDir "${params.outdir}/fastqc_cutadapt", mode: 'copy', overwrite: true, saveAs: { name -> new File(name).name }
    input:
    tuple val(sample), val(trim1), val(trim2), path(reads, stageAs: 'trimmed/*')
    output:
    path 'qc/*'
    script:
    def filenames = params.paired ? "trimmed/${trim1},trimmed/${trim2}" : "trimmed/${trim1}"
    """
    mkdir -p qc
    bash ${scriptPath('FastQC/fastqc.sh')} ${shq(filenames)} qc
    """
}

process ALIGN_STAR {
    tag "$sample"
    cpus 4
    memory '200 GB'
    publishDir "${params.outdir}/star", mode: 'copy', overwrite: true
    input:
    tuple val(sample), val(trim1), val(trim2), path(reads, stageAs: 'trimmed/*')
    output:
    tuple val(sample), path("${sample}")
    script:
    def alignScript = params.paired ? 'STAR/star_PE.sh' : 'STAR/star_SE.sh'
    def secondRead = params.paired ? shq("trimmed/${trim2}") : ''
    """
    mkdir -p ${shq(sample)}
    bash ${scriptPath(alignScript)} ${shq("${sample}/${sample}")} ${shq(params.star_index)} ${shq("trimmed/${trim1}")} ${secondRead}
    """
}

process COUNT_FEATURES {
    tag "$sample"
    cpus 4
    memory '4 GB'
    publishDir "${params.outdir}/featurecounts", mode: 'copy', overwrite: true
    input:
    tuple val(sample), path(alignment, stageAs: 'alignment/*')
    output:
    path "${sample}"
    script:
    def countScript = params.paired ? 'featureCounts/featurecounts_PE.sh' : 'featureCounts/featurecounts_SE.sh'
    """
    mkdir -p ${shq(sample)}
    bash ${scriptPath(countScript)} ${shq("alignment/${sample}/${sample}Aligned.sortedByCoord.out.bam")} ${shq(params.gtf)} ${shq(params.feature)} ${shq("${sample}/${sample}")} ${shq(params.strand_bed)}
    """
}

process BUILD_MATRIX {
    cpus 1
    memory '8 GB'
    publishDir "${params.outdir}/counts", mode: 'copy', overwrite: true
    input:
    path count_dirs, stageAs: 'featurecounts/*'
    output:
    path 'count_matrix.txt', emit: matrix
    path 'featurecounts_summary.txt', optional: true
    script:
    """
    bash ${shq(params.r_runner)} ${shq(params.matrix_script)} featurecounts .
    """
}

process DIFFERENTIAL_EXPRESSION {
    cpus 4
    memory '4 GB'
    publishDir "${params.outdir}/deseq2/${params.scope}", mode: 'copy', overwrite: true, saveAs: { name -> name }
    input:
    path matrix
    path design, stageAs: 'input_design.tsv'
    output:
    path 'design_matrix.txt'
    path 'DEG_*.txt'
    path 'normalized_counts_*.txt'
    path '*.png', optional: true
    path '*.rds', optional: true
    script:
    // Keep all contrasts in the same task for shared PCA generation and consistent design.
    def contrasts = params.comparisons.collect { comp ->
        "bash ${shq(params.r_runner)} ${scriptPath('DESeq2/DESeq2.R')} ${shq(matrix)} ${shq(design)} . ${shq(params.reference)} ${shq(comp)} NoRedundant ${shq(params.project)} ${shq(params.compare_col)}"
    }.join('\n')
    """
    cp ${shq(design)} design_matrix.txt
    ${contrasts}
    """
}

process ENRICHMENT {
    tag "${comparison} / ${geneset}"
    cpus 4
    memory '16 GB'
    publishDir { "${params.outdir}/gseapy/${params.scope}/${comparison}_vs_${params.reference}" }, mode: 'copy', overwrite: true
    input:
    path degs, stageAs: 'deseq/*'
    tuple val(comparison), val(geneset), val(set_slug)
    output:
    path "$set_slug"
    script:
    """
    bash ${shq(params.gsea_runner)} ${shq(params.scripts)} ${shq(params.gsea_script)} ${shq(params.project)} ${shq(params.results_root)} ${shq(geneset)} ${shq(params.genome)} ${shq(params.reference)} ${shq(comparison)} ${shq(set_slug)}
    """
}

workflow {
    samples = Channel.fromPath(params.samples, checkIfExists: true).splitCsv(header: true, sep: '\t').map { row ->
        tuple(row.sample, row.trim1, row.trim2,
            row.r1.split(',').collect { file(it, checkIfExists: true) },
            row.r2.split(',').collect { file(it, checkIfExists: true) })
    }
    TRIM_READS(samples)
    QUALITY_CONTROL(TRIM_READS.out)
    ALIGN_STAR(TRIM_READS.out)
    COUNT_FEATURES(ALIGN_STAR.out)
    BUILD_MATRIX(COUNT_FEATURES.out.collect())
    if (params.comparisons) {
        DIFFERENTIAL_EXPRESSION(BUILD_MATRIX.out.matrix, file(params.design, checkIfExists: true))
        if (params.genesets) {
            libraries = Channel.fromList(params.comparisons.collectMany { comp ->
                params.genesets.collect { library -> tuple(comp, library.name, library.slug) }
            })
            ENRICHMENT(DIFFERENTIAL_EXPRESSION.out[1].collect(), libraries)
        }
    }
}
