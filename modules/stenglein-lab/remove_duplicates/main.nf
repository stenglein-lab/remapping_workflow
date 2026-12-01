// Modified from: https://raw.githubusercontent.com/nf-core/modules/refs/heads/master/modules/nf-core/picard/markduplicates/main.nf
// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process REMOVE_DUPLICATES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/picard:3.5.0--hdfd78af_1' 
        : 'biocontainers/picard:3.5.0--hdfd78af_1'}"

    input:
    tuple val(meta), path(reads), path(fasta)

    output:
    tuple val(meta), path("*.md.bam"),              emit: bam
    tuple val(meta), path("*.md.bam"), path(fasta), emit: bam_fasta
    tuple val(meta), path("*.metrics.txt"),         emit: metrics

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    def avail_mem = 3072
    if (!task.memory) {
        log.info('[Picard MarkDuplicates] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.')
    }
    else {
        avail_mem = (task.memory.mega * 0.8).intValue()
    }

    """
    picard \\
        -Xmx${avail_mem}M \\
        MarkDuplicates \\
        ${args} \\
        --INPUT ${reads} \\
        --OUTPUT ${reads.baseName}.md.bam \\
        --METRICS_FILE ${meta.id}.metrics.txt \\
        --REMOVE_DUPLICATES true

    """
}

