/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
// nf-core modules
include { CAT_FASTQ                        } from '../modules/nf-core/cat/fastq/main'
include { FASTQC                           } from '../modules/nf-core/fastqc/main'
include { FASTP as FASTP3                  } from '../modules/nf-core/fastp'
include { MULTIQC                          } from '../modules/nf-core/multiqc/main'
include { UMICOLLAPSE as UMICOLLAPSE_FASTQ } from '../modules/nf-core/umicollapse/main'
include { MIRTRACE_QC                      } from '../modules/nf-core/mirtrace/qc/main'
// nf-core subworkflows
include { FASTQ_FASTQC_UMITOOLS_FASTP      } from '../subworkflows/nf-core/fastq_fastqc_umitools_fastp'
include { FASTQ_FIND_MIRNA_MIRDEEP2        } from '../subworkflows/nf-core/fastq_find_mirna_mirdeep2/main'
// local subworkflows
include { CONTAMINANT_FILTER               } from '../subworkflows/local/contaminant_filter/main'
include { GENOME_QUANT                     } from '../subworkflows/local/genome_quant/main'
include { MIRNA_QUANT                      } from '../subworkflows/local/mirna_quant/main'
include { MIRDEEP2_CONSENSUS               } from '../subworkflows/local/mirdeep2_consensus/main'
include { UMI_DEDUP_REFERENCE              } from '../subworkflows/local/umi_dedup_reference/main'
include { UMI_DEDUP_FGUMI                  } from '../subworkflows/local/umi_dedup_fgumi/main'
// local modules
include { UMI_TO_SEQUENCE                  } from '../modules/local/umi_to_sequence/main'
include { UMI_FROM_SEQUENCE                } from '../modules/local/umi_from_sequence/main'
// nf-core modules
include { CHELAE_TRIM                      } from '../modules/nf-core/chelae/trim/main'
include { FASTQC as FASTQC_RAW_READS       } from '../modules/nf-core/fastqc/main'
include { mirtraceConfigLine               } from '../subworkflows/local/utils_nfcore_smrnaseq_pipeline'
include { mirtraceAdapterWarning           } from '../subworkflows/local/utils_nfcore_smrnaseq_pipeline'
include { umiSaturationWarning             } from '../subworkflows/local/utils_nfcore_smrnaseq_pipeline'
include { MIRNA_REFERENCE_VERSIONS         } from '../subworkflows/local/utils_nfcore_smrnaseq_pipeline'
// plugins
include { citationsOnTheFly                } from 'plugin/nf-core-utils'
include { collectVersions                  } from 'plugin/nf-core-utils'
include { methodsDescriptionText           } from 'plugin/nf-core-utils'
include { paramsSummaryMultiqc             } from 'plugin/nf-core-utils'
include { paramsSummaryMap                 } from 'plugin/nf-schema'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NFCORE_SMRNASEQ {

    take:
    has_fasta              // boolean
    has_mirtrace_species   // boolean
    ch_mirna_adapters      // channel: [ val(string) ]
    ch_mirtrace_species    // channel: [ val(string) ]
    ch_reference_mature    // channel: [ val(meta), path(fasta) ]
    ch_reference_hairpin   // channel: [ val(meta), path(fasta) ]
    ch_mirna_gtf           // channel: [ val(meta), path(gtf) ]
    ch_fasta               // channel: [ val(meta), path(fasta) ]
    ch_bowtie_index        // channel: [ val(meta), [ path(directory_index) ] ]
    ch_rrna                // channel: [ val(meta), path(fasta) ]
    ch_trna                // channel: [ val(meta), path(fasta) ]
    ch_cdna                // channel: [ val(meta), path(fasta) ]
    ch_ncrna               // channel: [ val(meta), path(fasta) ]
    ch_pirna               // channel: [ val(meta), path(fasta) ]
    ch_other_contamination // channel: [ val(meta), path(fasta) ]
    ch_samplesheet         // channel: sample fastqs parsed from --input
    ch_three_prime_adapter // channel: [ val(string) ]
    ch_phred_offset        // channel: [ val(string) ]

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    // Channels collecting the files to publish (see the `output` block in main.nf)
    def ch_fastp_reports      = channel.empty()
    def ch_fastp_logs         = channel.empty()
    def ch_umi_extract_logs   = channel.empty()
    def ch_umi_extract_reads  = channel.empty()
    def ch_umi_dedup          = channel.empty()
    def ch_umi_saturation     = channel.empty()
    def ch_umi_dedup_fgumi    = channel.empty()
    def ch_umi_dedup_reference = channel.empty()
    def ch_umi_dedup_versions = channel.empty()
    def ch_mirtrace           = channel.empty()
    def ch_contaminant_filter = channel.empty()
    def ch_contaminant_index  = channel.empty()
    def ch_genome_quant_stats = channel.empty()
    def ch_genome_quant_bam   = channel.empty()
    def ch_mirdeep2           = channel.empty()
    def ch_multiqc            = channel.empty()
    //
    // Create separate channels for samples that have single/multiple FastQ files to merge
    //
    ch_fastq = ch_samplesheet
        .branch {
            meta, fastqs ->
                single  : fastqs.size() == 1
                    return [ meta, fastqs.flatten() ]
                multiple: fastqs.size() > 1
                    return [ meta, fastqs.flatten() ]
        }
    //
    // MODULE: Concatenate FastQ files from same sample if required
    //
    CAT_FASTQ (
        ch_fastq.multiple
    )
    ch_cat_fastq = CAT_FASTQ.out.reads.mix(ch_fastq.single)
    // miRTrace is a QC tool for raw reads and does its own adapter, quality and length filtering,
    // so keep the untrimmed reads for it (see https://github.com/nf-core/smrnaseq/issues/544)
    ch_reads_for_mirtrace = ch_cat_fastq

    //
    // SUBWORKFLOW: Read QC, extract UMI and trim adapters & dedup UMIs if necessary / desired by the user
    //
    if ( params.skip_fastp && params.skip_fastqc ) {
        error("At least one of skip_fastp or skip_fastqc must be false")
    }

    // Experimental fgumi deduplication (--umi_dedup_method fgumi): chelae extracts the UMI by default
    // (--umi_extract_tool chelae), instead of umi_tools extract. It trims the 3' adapter, moves the UMI
    // into the read name and removes the kit sequences, all on the raw reads. The default UMICollapse
    // method always uses umi_tools extract.
    // FastQC on the raw reads runs here, because the subworkflow below then starts from the chelae reads.
    def use_chelae = params.with_umi && params.umi_dedup_method == 'fgumi' && params.umi_extract_tool == 'chelae'
    def ch_fastqc_raw_reads     = channel.empty()
    def ch_fastqc_raw_reads_zip = channel.empty()
    if (use_chelae) {
        if (!params.skip_fastqc) {
            FASTQC_RAW_READS(ch_cat_fastq)
            ch_fastqc_raw_reads     = FASTQC_RAW_READS.out.html.mix(FASTQC_RAW_READS.out.zip)
            ch_fastqc_raw_reads_zip = FASTQC_RAW_READS.out.zip
        }
        CHELAE_TRIM(ch_cat_fastq, [])
        ch_cat_fastq = CHELAE_TRIM.out.reads
    }

    if (params.with_umi) {
        ch_cat_fastq = ch_cat_fastq.map { meta, reads -> [meta, reads, []] }
    } else {
        ch_cat_fastq = ch_cat_fastq.combine(ch_mirna_adapters)
    }

    // With --with_umi, the subworkflow runs umi_tools extract on the raw reads first: the UMI moves
    // into the read name and the kit sequences around it are removed, so fastp then filters and
    // clips the inserts only (https://github.com/nf-core/smrnaseq/issues/560)
    FASTQ_FASTQC_UMITOOLS_FASTP (
        ch_cat_fastq,
        params.skip_fastqc,
        params.with_umi,
        use_chelae, // skip_umi_extract: the UMI is always extracted first, here unless chelae has done it
        0,     // umi_discard_read: only read 1 is used
        params.skip_fastp,
        params.save_trimmed_fail,
        params.save_merged,
        params.min_trimmed_reads
    )

    ch_reads_for_mirna = FASTQ_FASTQC_UMITOOLS_FASTP.out.reads

    ch_fastp_reports     = FASTQ_FASTQC_UMITOOLS_FASTP.out.trim_json.mix(FASTQ_FASTQC_UMITOOLS_FASTP.out.trim_html)
    ch_fastp_logs        = FASTQ_FASTQC_UMITOOLS_FASTP.out.trim_log
    ch_umi_extract_logs  = FASTQ_FASTQC_UMITOOLS_FASTP.out.umi_log
    ch_umi_extract_reads = FASTQ_FASTQC_UMITOOLS_FASTP.out.umi_reads
    if (use_chelae) {
        ch_umi_extract_logs  = CHELAE_TRIM.out.json.mix(CHELAE_TRIM.out.metrics)
        ch_umi_extract_reads = CHELAE_TRIM.out.reads
    }
    // With chelae, the subworkflow's first FastQC ran on the reads after chelae
    def ch_fastqc_raw_zip = use_chelae ? ch_fastqc_raw_reads_zip : FASTQ_FASTQC_UMITOOLS_FASTP.out.fastqc_raw_zip
    // Trim 3' end nucleotides after adapter is removed, otherwise they are not really trimmed
    if ((params.three_prime_clip_r1 ?: 0) > 0){
        FASTP3(
            ch_reads_for_mirna.map { meta, reads -> [meta, reads, []] },
            false,
            false,
            false
        )
        ch_reads_for_mirna  = FASTP3.out.reads
        ch_fastp_reports    = ch_fastp_reports.mix(FASTP3.out.json, FASTP3.out.html)
        ch_fastp_logs       = ch_fastp_logs.mix(FASTP3.out.log)
    }

    //
    // UMI deduplication
    //
    if (params.with_umi && params.umi_dedup_method == 'fgumi') {
        //
        // Experimental: alignment-based deduplication with fgumi. The reads (UMI in the read name) are
        // aligned to the mature miRNA windows reference, and reads with the same position, strand and
        // UMI are duplicates. Reads that do not align to this reference are passed through.
        //
        UMI_DEDUP_REFERENCE(
            ch_reference_mature,
            ch_reference_hairpin,
            ch_mirtrace_species
        )
        UMI_DEDUP_FGUMI(
            ch_reads_for_mirna,
            UMI_DEDUP_REFERENCE.out.index
        )

        ch_reads_for_mirna     = UMI_DEDUP_FGUMI.out.reads
        ch_umi_dedup           = UMI_DEDUP_FGUMI.out.reads
        ch_umi_dedup_fgumi     = UMI_DEDUP_FGUMI.out.metrics.mix(
            UMI_DEDUP_FGUMI.out.histogram,
            UMI_DEDUP_FGUMI.out.align_log
        )
        ch_umi_dedup_reference = UMI_DEDUP_REFERENCE.out.fasta.mix(UMI_DEDUP_REFERENCE.out.windows)
        ch_umi_dedup_versions  = UMI_DEDUP_REFERENCE.out.versions_tuples
        // No UMI saturation statistics here: they describe one-mismatch clustering on UMI + insert (UMICollapse)
    } else if (params.with_umi) {
        //
        // Default: UMICollapse (FastQ mode) on UMI + insert. It compares whole read sequences
        // and cannot read the UMI from the read name, so the UMI is moved to the start of the sequence
        // for deduplication and removed again afterwards
        //
        UMI_TO_SEQUENCE(ch_reads_for_mirna)
        UMICOLLAPSE_FASTQ(
            UMI_TO_SEQUENCE.out.reads.map { meta, reads -> [meta, reads, []] },
            channel.value('fastq')
        )
        UMI_FROM_SEQUENCE(UMICOLLAPSE_FASTQ.out.fastq)

        ch_reads_for_mirna = UMI_FROM_SEQUENCE.out.reads
        ch_umi_dedup       = UMI_FROM_SEQUENCE.out.reads
        ch_umi_saturation  = UMI_FROM_SEQUENCE.out.saturation

        // Warn when the most frequent insert sequence uses a large part of the UMI space: one-mismatch
        // UMI clustering then merges distinct molecules (see the UMI section of the usage docs)
        UMI_FROM_SEQUENCE.out.saturation
            .map { _meta, tsv -> umiSaturationWarning(tsv.text) }
            .filter { message -> message }
            .subscribe { message -> log.warn(message) }
    }

    //
    // MODULE: mirtrace QC
    //

    ch_mirtrace_config = ch_reads_for_mirtrace
        .transpose()
        .combine(ch_three_prime_adapter)
        .combine(ch_phred_offset)
        .collectFile { meta, _reads, adapter, phred ->
        def config_filename = "${meta.id}.data"
        // MIRTRACE_QC links the reads as <id>.fastq.gz, so its output FASTA files are named <id>.fasta
        [ config_filename, mirtraceConfigLine("${meta.id}.fastq.gz", meta.id, adapter, phred, params.mirtrace_protocol) ]
        }
        .map { config_file ->
        def base_name = config_file.getBaseName()
        [ ['id':base_name], config_file ]
    }

    ch_mirtrace_qc_inputs = ch_reads_for_mirtrace
            .map{meta, reads -> [[id: meta.id], reads]}
            .join(ch_mirtrace_config)

    // Check the species value itself: has_mirtrace_species arrives here as a channel, so an `if` on it is always true.
    // ch_mirtrace_species is built from params.mirtrace_species, so miRTrace runs exactly when it is set.
    def mirtrace_warning = mirtraceAdapterWarning(params.three_prime_adapter, params.mirtrace_species, params.mirtrace_protocol)
    if (mirtrace_warning) {
        log.warn(mirtrace_warning)
    }

    if (has_mirtrace_species){

        MIRTRACE_QC(ch_mirtrace_qc_inputs, ch_mirtrace_species)
        ch_mirtrace = MIRTRACE_QC.out.html.mix(
            MIRTRACE_QC.out.json,
            MIRTRACE_QC.out.tsv,
            MIRTRACE_QC.out.all_fa,
            MIRTRACE_QC.out.rnatype_unknown_fa
        )

    } else {
        log.warn "The parameter --mirtrace_species is absent. MIRTRACE quantification skipped."
    }

    //
    // SUBWORKFLOW: remove contaminants from reads
    //
    contamination_stats = channel.empty()
    if (params.filter_contamination){
        CONTAMINANT_FILTER (
            ch_reference_hairpin,
            ch_rrna,
            ch_trna,
            ch_cdna,
            ch_ncrna,
            ch_pirna,
            ch_other_contamination,
            ch_reads_for_mirna
        )
        contamination_stats = CONTAMINANT_FILTER.out.filter_stats
        ch_versions = ch_versions.mix(CONTAMINANT_FILTER.out.versions)
        ch_reads_for_mirna = CONTAMINANT_FILTER.out.filtered_reads
        ch_contaminant_filter = CONTAMINANT_FILTER.out.filter
        ch_contaminant_index  = CONTAMINANT_FILTER.out.index
    }

    //MIRNA_QUANT process should still run even if mirtrace_species is null, when mirgendb is true
    MIRNA_QUANT (
        ch_reference_mature,
        ch_reference_hairpin,
        ch_mirna_gtf,
        ch_reads_for_mirna,
        ch_mirtrace_species
    )
    ch_versions = ch_versions.mix(MIRNA_QUANT.out.versions)

    //
    // GENOME
    //
    genome_stats = channel.empty()
    // Check the FASTA param itself: has_fasta arrives here as a channel, so an `if` on it is always true.
    // Without a genome FASTA, a given --bowtie_index is ignored (see warnMissingGenomeFasta).
    if (params.fasta){
        GENOME_QUANT (
            ch_bowtie_index,
            ch_fasta,
            MIRNA_QUANT.out.unmapped
        )
        genome_stats = GENOME_QUANT.out.stats
        ch_genome_quant_stats = GENOME_QUANT.out.bam_stats
        ch_genome_quant_bam   = GENOME_QUANT.out.bam
        ch_versions = ch_versions.mix(GENOME_QUANT.out.versions)

        ch_hairpin_clean = MIRNA_QUANT.out.fasta_hairpin.map { it -> it[1] }
        ch_mature_clean  = MIRNA_QUANT.out.fasta_mature.map { it -> it[1] }

        ch_mature_hairpin = ch_mature_clean
                .combine(ch_hairpin_clean)
                .map { mature, hairpin ->
                    [[id: 'mature_hairpin'], mature, hairpin, []]
                }
                .first()

        if (!params.skip_mirdeep) {
                FASTQ_FIND_MIRNA_MIRDEEP2 (
                        ch_reads_for_mirna,
                        ch_fasta,
                        ch_bowtie_index,
                        ch_mature_hairpin,
                )
                ch_mirdeep2 = FASTQ_FIND_MIRNA_MIRDEEP2.out.outputs

                if (params.mirdeep2_consensus_min_samples > 0) {
                        MIRDEEP2_CONSENSUS (
                                ch_mirdeep2,
                                params.mirdeep2_consensus_min_samples,
                                params.mirdeep2_consensus_min_probability,
                        )
                        ch_mirdeep2 = ch_mirdeep2.mix(MIRDEEP2_CONSENSUS.out.bed, MIRDEEP2_CONSENSUS.out.tsv)
                }
                // Per-miRNA structure PDFs, only created when miRDeep2 runs without -d
                ch_mirdeep2 = ch_mirdeep2.mix(FASTQ_FIND_MIRNA_MIRDEEP2.out.pdfs)
        }
    }

    //
    // Collate and save software versions
    //
    // miRBase/MirGeneDB version and genome build from the miRNA GFF3 header
    // (or, without a GFF3, from the database and the mature/hairpin FASTA files)
    MIRNA_REFERENCE_VERSIONS (
        ch_mirna_gtf,
        params.mirgenedb,
        params.mirgenedb ? params.mirgenedb_mature  : params.mature,
        params.mirgenedb ? params.mirgenedb_hairpin : params.hairpin
    )

    // All versions arrive as [process, tool, version] tuples: from the `versions` topic, from the
    // aliased miRNA FASTA modules that report outside the topic (see MIRNA_QUANT), and the miRNA
    // reference database entries (MIRNA_REFERENCE). collectVersions() merges them by process and
    // adds the workflow and Nextflow versions.
    def ch_versions_list = channel.topic("versions")
        .mix(MIRNA_QUANT.out.versions_tuples, ch_umi_dedup_versions, MIRNA_REFERENCE_VERSIONS.out.versions, ch_versions)
        .toList()

    def ch_collated_versions = ch_versions_list
        .map { versions -> collectVersions(versions) }
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_'  +  'smrnaseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_report = channel.empty()
    if (!params.skip_multiqc) {
        summary_params      = paramsSummaryMap(
            workflow, parameters_schema: "nextflow_schema.json")
        ch_workflow_summary = channel.value(paramsSummaryMultiqc(summary_params))

        //
        // Methods description with citations for the tools that ran, read from the modules' meta.yml
        // `tools:` entries (assets/tool_citations.yml adds the ones the modules do not cite).
        // MultiQC runs after this collect, so it is cited explicitly.
        //
        def methods_description_template = params.multiqc_methods_description ?
            file(params.multiqc_methods_description, checkIfExists: true) :
            file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
        def citation_files = files("${projectDir}/modules/**/meta.yml").collect { meta_yml -> meta_yml.toString() } +
            [ "${projectDir}/assets/tool_citations.yml".toString() ]
        // Shell utilities and base R packages that report a version but are not cited.
        // The MIRNA_REFERENCE entries (database version, genome build, file names) are not tools either.
        def uncited_tools = ['cat', 'gawk', 'GNU coreutils', 'gzip', 'methods', 'pigz', 'untar']
        def ch_methods_description = ch_versions_list
            .map { versions ->
                def cited_versions = versions.findAll { entry -> !(entry instanceof List && (entry[1].toString() in uncited_tools || entry[0].toString() == 'MIRNA_REFERENCE')) }
                methodsDescriptionText(
                    methods_description_template.toString(),
                    citationsOnTheFly(cited_versions, citation_files, ['multiqc'])
                )
            }

        ch_multiqc_files = channel.empty()
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_workflow_summary.collectFile(name: "workflow_summary_mqc.yaml"))
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        ch_multiqc_files = ch_multiqc_files.mix(
            ch_methods_description.collectFile(
                name: "methods_description_mqc.yaml",
                sort: true
            )
        )

        ch_multiqc_files = ch_multiqc_files.mix(ch_fastqc_raw_zip.collect { item -> item[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_FASTQC_UMITOOLS_FASTP.out.fastqc_trim_zip.collect { item -> item[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(FASTQ_FASTQC_UMITOOLS_FASTP.out.trim_json.collect { item -> item[1] }.ifEmpty([]))
        if (params.with_umi && params.umi_dedup_method != 'fgumi') {
            ch_multiqc_files = ch_multiqc_files.mix(UMICOLLAPSE_FASTQ.out.log.collect { item -> item[1] }.ifEmpty([]))
        }
        ch_multiqc_files = ch_multiqc_files.mix(contamination_stats.collect().ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(genome_stats.collect { item -> item[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(MIRNA_QUANT.out.mature_stats.collect { item -> item[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(MIRNA_QUANT.out.hairpin_stats.collect { item -> item[1] }.ifEmpty([]))
        ch_multiqc_files = ch_multiqc_files.mix(MIRNA_QUANT.out.mirtop_logs.collect { item -> item[1] }.ifEmpty([]))
        if (has_mirtrace_species){
            ch_multiqc_files = ch_multiqc_files.mix(MIRTRACE_QC.out.html.collect { item -> item[1] }.ifEmpty([]))
            ch_multiqc_files = ch_multiqc_files.mix(MIRTRACE_QC.out.json.collect { item -> item[1] }.ifEmpty([]))
            ch_mirtrace_tsv_for_multiqc = MIRTRACE_QC.out.tsv
                .map { _meta, tsv_files ->
                    // A single output file arrives as a bare Path (e.g. the module stub), not a list
                    [tsv_files].flatten().findAll { tsv ->
                        def lines = tsv.text.readLines().drop(1).findAll { line -> line.trim() }
                        tsv.name == "mirtrace-stats-contamination_detailed.tsv" ? lines :
                            tsv.name == "mirtrace-stats-contamination_basic.tsv" ?
                                lines.any { line -> line.split("\t").drop(1).any { value -> value ==~ /-?\d+/ && value.toInteger() != 0 } } :
                                true
                    }
                }
                .flatten()
                .collect()
                .ifEmpty([])
            ch_multiqc_files = ch_multiqc_files.mix(ch_mirtrace_tsv_for_multiqc)
        }

        def ch_multiqc_config_files = params.multiqc_config ?
            [ file("$projectDir/assets/multiqc_config.yml", checkIfExists: true), file(params.multiqc_config, checkIfExists: true) ] :
            [ file("$projectDir/assets/multiqc_config.yml", checkIfExists: true) ]
        def ch_multiqc_logo_file = params.multiqc_logo ? file(params.multiqc_logo, checkIfExists: true) : []
        ch_multiqc_input = ch_multiqc_files.collect()
            .map { multiqc_files ->
                [ [ id: "multiqc" ], multiqc_files, ch_multiqc_config_files, ch_multiqc_logo_file, [], [] ]
            }

        MULTIQC ( ch_multiqc_input )
        ch_multiqc_report = MULTIQC.out.report
        ch_multiqc        = MULTIQC.out.report.mix(MULTIQC.out.data, MULTIQC.out.plots)

    }

    emit:
    multiqc_report = ch_multiqc_report // channel: /path/to/multiqc_report.html
    versions       = ch_versions       // channel: [ path(versions.yml) ]

    // Files to publish (see the `output` block in main.nf)
    cat_fastq             = CAT_FASTQ.out.reads
    fastqc_raw            = FASTQ_FASTQC_UMITOOLS_FASTP.out.fastqc_raw_html.mix(FASTQ_FASTQC_UMITOOLS_FASTP.out.fastqc_raw_zip, ch_fastqc_raw_reads)
    fastqc_trim           = FASTQ_FASTQC_UMITOOLS_FASTP.out.fastqc_trim_html.mix(FASTQ_FASTQC_UMITOOLS_FASTP.out.fastqc_trim_zip)
    fastp_reports         = ch_fastp_reports
    fastp_logs            = ch_fastp_logs
    fastp_reads_fail      = FASTQ_FASTQC_UMITOOLS_FASTP.out.trim_reads_fail
    fastp_reads           = params.skip_fastp ? channel.empty() : FASTQ_FASTQC_UMITOOLS_FASTP.out.reads
    umi_extract_logs      = ch_umi_extract_logs
    umi_extract_reads     = ch_umi_extract_reads
    umi_dedup             = ch_umi_dedup
    umi_saturation        = ch_umi_saturation
    umi_dedup_fgumi       = ch_umi_dedup_fgumi
    umi_dedup_reference   = ch_umi_dedup_reference
    mirtrace              = ch_mirtrace
    contaminant_filter    = ch_contaminant_filter
    contaminant_index     = ch_contaminant_index
    mirna_reference       = MIRNA_QUANT.out.reference
    mirna_index_mature    = MIRNA_QUANT.out.index_mature
    mirna_index_hairpin   = MIRNA_QUANT.out.index_hairpin
    mirna_bam_mature      = MIRNA_QUANT.out.bam_mature
    mirna_bam_hairpin     = MIRNA_QUANT.out.bam_hairpin
    mirna_bam_seqcluster  = MIRNA_QUANT.out.bam_seqcluster
    mirna_seqcluster      = MIRNA_QUANT.out.seqcluster
    mirna_edger_qc        = MIRNA_QUANT.out.edger_qc
    mirna_mirtop          = MIRNA_QUANT.out.mirtop
    mirna_ids             = MIRNA_QUANT.out.mirna_ids
    genome_quant_stats    = ch_genome_quant_stats
    genome_quant_bam      = ch_genome_quant_bam
    mirdeep2              = ch_mirdeep2
    multiqc               = ch_multiqc
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
