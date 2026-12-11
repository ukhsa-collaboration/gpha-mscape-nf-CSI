#!/usr/bin/env nextflow

process REPORT_GENERATION{
    /*
        This process takes the modified config file and runs the report generation.

        Inputs:
            - meta: sample metadata
            - config: path to modified config file

        Outputs:
            - report: tuple of meta with summary HTML report file
    */
    executor 'local'
    conda 'assets/environment.yml'
    cpus 2
    memory '2GB'
    publishDir "${params.outdir}/${meta.id}/report", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(config)

    output:
    tuple val(meta), path("${meta.id}_report.html"), emit : report

    script:
    """
    reports --config $config 
    """
}