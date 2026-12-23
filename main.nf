#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/smrnaseq
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/smrnaseq
    Website: https://nf-co.re/smrnaseq
    Slack  : https://nfcore.slack.com/channels/smrnaseq
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { NFCORE_SMRNASEQ         } from './workflows/smrnaseq'
include { PREPARE_GENOME          } from './subworkflows/local/prepare_genome'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_smrnaseq_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_smrnaseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PIPELINE PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Defaults stay in nextflow.config: the config (and conf/*.config, test profiles,
    nf-core lint, nextflow_schema.json) is resolved before this block and takes
    precedence. This block declares the types, so Nextflow casts command-line values
    (e.g. `--skip_mirdeep false` -> Boolean false), also for the config closures.
    The iGenomes-derived references (fasta, mirtrace_species) are set in nextflow.config.
*/

params {
    // Input/output options
    input:                         String?
    outdir:                        String?
    email:                         String?
    multiqc_title:                 String?
    save_intermediates:            Boolean

    // UMI options
    with_umi:                      Boolean
    umitools_extract_method:       String
    umitools_method:               String
    umi_dedup_method:              String
    umi_dedup_strategy:            String
    umi_extract_tool:              String
    chelae_read_structure:         String?
    skip_umi_extract_before_dedup: Boolean?
    umitools_bc_pattern:           String?
    umi_discard_read:              Integer?
    save_umi_intermeds:            Boolean

    // Reference genome options
    genome:                        String?
    mirgenedb:                     Boolean
    fasta:                         String?
    mirtrace_species:              String?
    mirgenedb_species:             String?
    mirna_species:                 String?
    mirna_gtf:                     String?
    mirgenedb_gff:                 String?
    mature:                        String?
    mirgenedb_mature:              String?
    mirgenedb_star:                String?
    hairpin:                       String?
    mirgenedb_hairpin:             String?
    bowtie_index:                  String?
    bowtie_align_args:             String?
    mirna_forward_only:            Boolean
    save_reference:                Boolean
    igenomes_base:                 String
    igenomes_ignore:               Boolean

    // Trimming options
    clip_r1:                       Integer?
    three_prime_clip_r1:           Integer?
    three_prime_adapter:           String
    trim_fastq:                    Boolean
    fastp_min_length:              Integer
    fastp_max_length:              Integer
    save_trimmed_fail:             Boolean
    fastp_known_mirna_adapters:    String
    min_trimmed_reads:             Integer
    save_merged:                   Boolean
    phred_offset:                  Integer
    mirtrace_protocol:             String

    // Contamination filtering
    filter_contamination:          Boolean
    rrna:                          String?
    trna:                          String?
    cdna:                          String?
    ncrna:                         String?
    pirna:                         String?
    other_contamination:           String?

    // Skipping pipeline steps
    skip_fastqc:                   Boolean
    skip_mirdeep:                  Boolean
    skip_mirtop:                   Boolean
    mirdeep2_consensus_min_samples: Integer
    mirdeep2_consensus_min_probability: Integer
    skip_multiqc:                  Boolean
    skip_fastp:                    Boolean

    // Institutional config options
    custom_config_version:         String
    custom_config_base:            String
    config_profile_name:           String?
    config_profile_description:    String?
    config_profile_contact:        String?
    config_profile_url:            String?

    // Generic options
    version:                       Boolean
    publish_dir_mode:              String
    email_on_fail:                 String?
    plaintext_email:               Boolean
    force_completion_email:        Boolean
    max_multiqc_email_size:        String
    monochrome_logs:               Boolean
    multiqc_config:                String?
    multiqc_logo:                  String?
    multiqc_methods_description:   String?
    validate_params:               Boolean
    pipelines_testdata_base_path:  String
    trace_report_suffix:           String
    help:                          String?
    help_full:                     Boolean
    show_hidden:                   Boolean
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
workflow {

    main:

    //
    // SUBWORKFLOW : Prepare reference genome files
    //
    PREPARE_GENOME (
        params.fasta,
        params.bowtie_index,
        params.mirtrace_species,
        params.rrna,
        params.trna,
        params.cdna,
        params.ncrna,
        params.pirna,
        params.other_contamination,
        params.fastp_known_mirna_adapters,
        params.mirna_gtf
    )

    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.three_prime_adapter,
        params.phred_offset,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_SMRNASEQ (
        PREPARE_GENOME.out.has_fasta,
        PREPARE_GENOME.out.has_mirtrace_species,
        PREPARE_GENOME.out.mirna_adapters,
        PREPARE_GENOME.out.mirtrace_species,
        PREPARE_GENOME.out.reference_mature,
        PREPARE_GENOME.out.reference_hairpin,
        PREPARE_GENOME.out.mirna_gtf,
        PREPARE_GENOME.out.fasta,
        PREPARE_GENOME.out.bowtie_index,
        PREPARE_GENOME.out.rrna,
        PREPARE_GENOME.out.trna,
        PREPARE_GENOME.out.cdna,
        PREPARE_GENOME.out.ncrna,
        PREPARE_GENOME.out.pirna,
        PREPARE_GENOME.out.other_contamination,
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.three_prime_adapter,
        PIPELINE_INITIALISATION.out.phred_offset
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_SMRNASEQ.out.multiqc_report
    )

    publish:
    bowtie_index_untar   = PREPARE_GENOME.out.bowtie_index_untar
    bowtie_index_genome  = PREPARE_GENOME.out.bowtie_index_built
    genome_fasta         = PREPARE_GENOME.out.fasta
    cat_fastq            = NFCORE_SMRNASEQ.out.cat_fastq
    fastqc_raw           = NFCORE_SMRNASEQ.out.fastqc_raw
    fastqc_trim          = NFCORE_SMRNASEQ.out.fastqc_trim
    fastp_reports        = NFCORE_SMRNASEQ.out.fastp_reports
    fastp_logs           = NFCORE_SMRNASEQ.out.fastp_logs
    fastp_reads_fail     = NFCORE_SMRNASEQ.out.fastp_reads_fail
    fastp_reads          = NFCORE_SMRNASEQ.out.fastp_reads
    umi_extract_logs     = NFCORE_SMRNASEQ.out.umi_extract_logs
    umi_extract_reads    = NFCORE_SMRNASEQ.out.umi_extract_reads
    umi_dedup            = NFCORE_SMRNASEQ.out.umi_dedup
    umi_saturation       = NFCORE_SMRNASEQ.out.umi_saturation
    umi_dedup_fgumi      = NFCORE_SMRNASEQ.out.umi_dedup_fgumi
    umi_dedup_reference  = NFCORE_SMRNASEQ.out.umi_dedup_reference
    mirtrace             = NFCORE_SMRNASEQ.out.mirtrace
    contaminant_filter   = NFCORE_SMRNASEQ.out.contaminant_filter
    contaminant_index    = NFCORE_SMRNASEQ.out.contaminant_index
    mirna_reference      = NFCORE_SMRNASEQ.out.mirna_reference
    mirna_index_mature   = NFCORE_SMRNASEQ.out.mirna_index_mature
    mirna_index_hairpin  = NFCORE_SMRNASEQ.out.mirna_index_hairpin
    mirna_bam_mature     = NFCORE_SMRNASEQ.out.mirna_bam_mature
    mirna_bam_hairpin    = NFCORE_SMRNASEQ.out.mirna_bam_hairpin
    mirna_bam_seqcluster = NFCORE_SMRNASEQ.out.mirna_bam_seqcluster
    mirna_seqcluster     = NFCORE_SMRNASEQ.out.mirna_seqcluster
    mirna_edger_qc       = NFCORE_SMRNASEQ.out.mirna_edger_qc
    mirna_mirtop         = NFCORE_SMRNASEQ.out.mirna_mirtop
    mirna_ids            = NFCORE_SMRNASEQ.out.mirna_ids
    genome_quant_stats   = NFCORE_SMRNASEQ.out.genome_quant_stats
    genome_quant_bam     = NFCORE_SMRNASEQ.out.genome_quant_bam
    mirdeep2             = NFCORE_SMRNASEQ.out.mirdeep2
    multiqc              = NFCORE_SMRNASEQ.out.multiqc
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW OUTPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Published relative to `outputDir` (= params.outdir) using `workflow.output.mode`
    (= params.publish_dir_mode), see nextflow.config. The layout matches the one
    documented in docs/output.md.
----------------------------------------------------------------------------------------
*/

output {
    // Reference preparation
    //
    // Indices and reference files generated by the pipeline are saved to `genome/` with
    // `--save_reference`. Without it, `--save_intermediates` keeps saving the same files to
    // the historical `bowtie_index/` folders. Each file is published once, to `genome/` when
    // both flags are set. User-provided indices are never published here.
    bowtie_index_untar {
        path 'untar'
        enabled params.save_intermediates
    }
    bowtie_index_genome {
        path (params.save_reference ? 'genome/index' : 'bowtie_index/genome')
        enabled params.save_reference || params.save_intermediates
    }
    genome_fasta {
        path (params.save_reference ? 'genome' : 'bowtie_index/genome')
        enabled params.save_reference || params.save_intermediates
    }

    // Read QC and trimming
    cat_fastq {
        path 'cat_fastq'
        enabled params.save_merged
    }
    fastqc_raw {
        path 'fastqc/raw'
        enabled params.save_intermediates
    }
    fastqc_trim {
        path 'fastqc/trimmed'
        enabled params.save_intermediates
    }
    fastp_reports {
        path 'fastp/on_raw'
    }
    fastp_logs {
        path 'fastp/on_raw/log'
    }
    fastp_reads_fail {
        path 'fastp/on_raw'
        enabled params.save_trimmed_fail
    }
    fastp_reads {
        path 'fastp/fastq'
        enabled params.save_merged
    }

    // UMI handling
    umi_extract_logs {
        path 'umi_dedup/fastq_extracted_umi'
    }
    umi_extract_reads {
        path 'umi_dedup/fastq_extracted_umi'
        enabled params.save_umi_intermeds
    }
    umi_dedup {
        path 'umi_dedup/fastq_deduplicated'
        enabled params.save_umi_intermeds
    }
    umi_saturation {
        path 'umi_dedup/saturation'
    }
    // Only with --umi_dedup_method fgumi (experimental)
    umi_dedup_fgumi {
        path 'umi_dedup/fgumi'
    }
    umi_dedup_reference {
        path 'umi_dedup/reference'
    }

    // miRNA QC
    mirtrace {
        path { meta, _files -> "mirtrace/${meta.id}" }
    }

    // Contamination filtering
    contaminant_filter {
        path 'contaminant_filter/filter'
        enabled params.save_intermediates
    }
    contaminant_index {
        path { meta, _index -> "genome/index/contaminants/${meta.id}" }
        enabled params.save_reference
    }

    // miRNA quantification
    mirna_reference {
        path 'mirna_quant/reference'
        enabled params.save_intermediates
    }
    mirna_index_mature {
        path (params.save_reference ? 'genome/index/mirna_mature' : 'bowtie_index/mirna_mature')
        enabled params.save_reference || params.save_intermediates
    }
    mirna_index_hairpin {
        path (params.save_reference ? 'genome/index/mirna_hairpin' : 'bowtie_index/mirna_hairpin')
        enabled params.save_reference || params.save_intermediates
    }
    mirna_bam_mature {
        path 'mirna_quant/bam/mature'
        enabled params.save_intermediates
    }
    mirna_bam_hairpin {
        path 'mirna_quant/bam/hairpin'
        enabled params.save_intermediates
    }
    mirna_bam_seqcluster {
        path 'mirna_quant/bam/seqcluster'
        enabled params.save_intermediates
    }
    mirna_seqcluster {
        path 'mirna_quant/seqcluster'
        enabled params.save_intermediates
    }
    mirna_edger_qc {
        path 'mirna_quant/edger_qc'
    }
    mirna_mirtop {
        path 'mirna_quant/mirtop'
    }
    mirna_ids {
        path 'mirna_quant'
    }

    // Genome quantification
    genome_quant_stats {
        path 'genome_quant/bam'
    }
    genome_quant_bam {
        path 'genome_quant/bam'
        enabled params.save_intermediates
    }

    // Novel miRNA discovery
    mirdeep2 {
        path 'mirdeep2'
    }

    // Reports
    multiqc {
        path 'multiqc'
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
