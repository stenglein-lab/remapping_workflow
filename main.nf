#!/usr/bin/env nextflow

include { REMAPPING_WORKFLOW   } from './subworkflows/stenglein-lab/remapping_workflow'

workflow {

  main: 
    REMAPPING_WORKFLOW ()

  publish:
     bam            = REMAPPING_WORKFLOW.out.bam
     bowtie2_log    = REMAPPING_WORKFLOW.out.bowtie2_log
     consensus      = REMAPPING_WORKFLOW.out.consensus
     coverage       = REMAPPING_WORKFLOW.out.coverage
     coverage_plots = REMAPPING_WORKFLOW.out.coverage_plots
     depth          = REMAPPING_WORKFLOW.out.depth
     strand_sp_cov  = REMAPPING_WORKFLOW.out.strand_specific_coverage
     mismatches     = REMAPPING_WORKFLOW.out.mismatches
     mismatches_pr  = REMAPPING_WORKFLOW.out.mismatches_per_ref
     mismatches_bp  = REMAPPING_WORKFLOW.out.mismatches_by_pos 
     mismatches_tot = REMAPPING_WORKFLOW.out.mismatches_total
     insert_sizes   = REMAPPING_WORKFLOW.out.insert_sizes
     low_freq_var   = REMAPPING_WORKFLOW.out.low_freq_var
     samples        = REMAPPING_WORKFLOW.out.samples
     stats          = REMAPPING_WORKFLOW.out.stats
     strand_bias    = REMAPPING_WORKFLOW.out.strand_bias
    
}

// specify where main output files will go
output {
    bam {
        path 'mapping/bam'
        mode 'link'
    }
    bowtie2_log {
        path 'mapping/mapping_logs'
        mode 'link'
    }
    consensus {
        path 'consensus_sequences'
        mode 'link'
    }
    coverage {
        path 'mapping/coverage'
        mode 'link'
    }
    coverage_plots {
        path 'coverage_plots'
        mode 'link'
    }
    depth {
        path 'mapping/depth'
        mode 'link'
    }
    strand_sp_cov {
        path 'mapping/strand_specific_coverage'
        mode 'link'
    }
    insert_sizes {
        path 'mapping/insert_sizes'
        mode 'link'
    }
    low_freq_var {
        path 'mapping/low_frequency_variants'
        mode 'link'
    }
    mismatches {
        path 'mapping/mismatches'
        mode 'link'
    }
    mismatches_pr {
        path 'mapping/mismatches'
        mode 'link'
    }
    mismatches_bp {
        path 'mapping/mismatches'
        mode 'link'
    }
    mismatches_tot {
        path 'mapping/mismatches'
        mode 'link'
    }
    samples {
        path 'sample_info'
        index { path 'sample_info.json' }
    }
    stats {
        path 'mapping/stats'
        mode 'link'
    }
    strand_bias {
        path 'mapping/strand_bias'
        mode 'link'
    }
}
