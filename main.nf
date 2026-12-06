#!/usr/bin/env nextflow

/*
 * sc-integrate-nf
 * Per-sample QC  ->  merge + Harmony integration + clustering  ->  marker genes
 */

include { QC }        from './modules/qc.nf'
include { INTEGRATE } from './modules/integrate.nf'
include { MARKERS }   from './modules/markers.nf'
include { PSEUDOBULK } from './modules/pseudobulk.nf'

workflow {
    main:
    if (!params.input) {
        error("Missing samplesheet: add --input samplesheet.csv (or run with -profile test)")
    }

    // Samplesheet rows -> [sample_id, h5_file], one item per sample
    ch_samples = channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> [row.sample, file(row.h5)] }

    // QC runs once per sample, all samples in parallel
    QC(ch_samples)

    // collect() waits for every sample, then hands them over as one bundle
    INTEGRATE(QC.out.h5ad.collect())

// Both steps read the integrated file and run side by side
    MARKERS(INTEGRATE.out.h5ad)
    PSEUDOBULK(INTEGRATE.out.h5ad)

    // Group the files worth keeping
    ch_qc          = QC.out.plot.mix(INTEGRATE.out.qc_summary)
    ch_integration = INTEGRATE.out.h5ad.mix(INTEGRATE.out.plot)
    ch_markers     = MARKERS.out.all_markers.mix(MARKERS.out.top_markers, MARKERS.out.dotplot)
    ch_pseudobulk  = PSEUDOBULK.out.counts

    publish:
    qc          = ch_qc
    integration = ch_integration
    markers     = ch_markers
    pseudobulk  = ch_pseudobulk
}

// Where each group lands inside the output directory (results/ by default)
output {
    qc {
        path 'qc'
    }
    integration {
        path 'integration'
    }
    markers {
        path 'markers'
    }
    pseudobulk {
        path 'pseudobulk'
    }
}
