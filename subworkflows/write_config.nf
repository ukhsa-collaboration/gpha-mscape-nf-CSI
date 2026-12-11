#!/usr/bin/env nextflow

include { EDIT_CONFIG } from '../modules/report_config'

workflow WRITE_CONFIG {
    take:
    ch_config_input 

    main:
        EDIT_CONFIG(ch_config_input)

    emit:
    config = EDIT_CONFIG.out.config  // channel: [ val(meta), path(config) ]


}
