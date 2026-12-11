#!/usr/bin/env nextflow

include { REPORT_GENERATION } from '../modules/html_report'

workflow WRITE_REPORT {
    take:
    ch_report_input 

    main:
        REPORT_GENERATION(ch_report_input)


}
