# nf-core/smrnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v3.0.1dev - [date]

### Changes

- [[#629]](https://github.com/nf-core/smrnaseq/pull/629) - Bump the pipeline version to 3.0.1dev after the 3.0.0 release.
- [[#632]](https://github.com/nf-core/smrnaseq/pull/632) - Cap the resources of all small test profiles at 4 CPUs, 15 GB and 1 h, as in the `test` profile, so that e.g. `test_nextflex` also runs on machines with 32 GB of memory (reported by [@bounlu](https://github.com/bounlu) in [#631](https://github.com/nf-core/smrnaseq/issues/631)).
- [[#633]](https://github.com/nf-core/smrnaseq/pull/633) - Fix [#630](https://github.com/nf-core/smrnaseq/issues/630) and [#496](https://github.com/nf-core/smrnaseq/issues/496): with a directory as `--bowtie_index`, genome mapping and miRDeep2 ran for one sample only, without an error. They now run for all samples (reported by [@ladygagaclass](https://github.com/ladygagaclass) and [@bounlu](https://github.com/bounlu)).
- [[#634]](https://github.com/nf-core/smrnaseq/pull/634) - Fix [#631](https://github.com/nf-core/smrnaseq/issues/631): miRTrace recognised almost no miRNAs in NEXTFLEX v3 and CATS libraries, because it did not remove the extra bases around the insert. Add `--mirtrace_protocol`, which sets the read structure miRTrace expects, and set it in the `nextflex` and `cats` profiles. miRTrace results and the miRTrace sections of the MultiQC report change for these libraries; the miRNA quantification does not (reported by [@bounlu](https://github.com/bounlu)).

## v3.0.0 - 2026-12-07 - Indigo Titanium Husky

### Breaking changes

This is a major release. Please check the following points before you update from 2.4.1:

- **Nextflow >= 26.10.0 is required.** The entries below mention several minimum versions (26.10.5 in #579, 26.04.0 in #596, 26.10.0 in #618), because the requirement changed during development. The final minimum version of this release is 26.10.0, which the nf-prov plugin needs. CI tests 26.10.0 and 26.10.7.
- **Unknown parameters now stop the run.** A parameter that the pipeline does not know, given on the command line or in a params file, fails the run instead of printing a warning. Values of the wrong type also fail (#596).
- **Output paths and names changed.**
  - Deduplicated UMI reads are saved to `umi_dedup/fastq_deduplicated/` instead of `umi_dedup/bam_deduplicated/` (#612).
  - The miRTrace FASTA files are named `<sample>.fasta` instead of `<sample>.fastp.fasta` (#577).
- **UMI and QIAseq counts differ from 2.4.1.**
  - With `--with_umi`, the UMI is now extracted before trimming and deduplication, so the deduplicated counts change (#612).
  - `-profile qiaseq` now sets `--mirna_forward_only`, so reads are no longer assigned to the reverse complement of a miRNA reference. `--mirna_forward_only false` restores the previous behaviour (#599).

### Changes

- [[#625]](https://github.com/nf-core/smrnaseq/pull/625) - Release review: bump the version to 3.0.0, list all contributors in `manifest.contributors` and in the RO-Crate, and update the nf-core modules and the `bam_stats_mirna_mirtop` subworkflow to their latest versions. The `mirdeep2/mirdeep2` patch for the structure PDFs is now part of the upstream module ([nf-core/modules#13866](https://github.com/nf-core/modules/pull/13866)); a small patch of the `fastq_find_mirna_mirdeep2` subworkflow emits the PDFs for publishing.
- [[#536]](https://github.com/nf-core/smrnaseq/pull/536) - Fix a missing Bowtie index in the genome preparation, and update the mirtop and seqcluster modules.
- [[#543]](https://github.com/nf-core/smrnaseq/pull/543) - Merge the outstanding nf-core template updates.
- [[#545]](https://github.com/nf-core/smrnaseq/pull/545) - Clarify in the usage docs that `--skip_fastp` skips the adapter trimming step, while UMI runs still use fastp as a length filter after `umi_tools extract` ([#528](https://github.com/nf-core/smrnaseq/issues/528)).
- [[#546]](https://github.com/nf-core/smrnaseq/pull/546), [[#551]](https://github.com/nf-core/smrnaseq/pull/551), [[#592]](https://github.com/nf-core/smrnaseq/pull/592) - Template updates for nf-core/tools v4.0.3, v4.1.0 and v4.2.2.
- [[#552]](https://github.com/nf-core/smrnaseq/pull/552) - Add the `nextflex_v4` protocol profile for the NEXTFLEX Small RNA-Seq Kit v4, and keep the `nextflex` profile for the older chemistry ([#550](https://github.com/nf-core/smrnaseq/issues/550)).
- [[#575]](https://github.com/nf-core/smrnaseq/pull/575) - Fix [#568](https://github.com/nf-core/smrnaseq/issues/568): boolean and integer parameters given on the command line were treated as strings with the Nextflow >= 26.04 strict syntax parser (e.g. `--skip_mirdeep false` was ignored).
- [[#576]](https://github.com/nf-core/smrnaseq/pull/576) - Fix [#569](https://github.com/nf-core/smrnaseq/issues/569): remove the deprecated process `when:` section from local modules.
- [[#578]](https://github.com/nf-core/smrnaseq/pull/578) - Fix [#570](https://github.com/nf-core/smrnaseq/issues/570): strict-syntax cleanup in local code (`exit` replaced by `error()`, dead `exit` closures that never stopped the run, legacy `.set {}`).
- [[#579]](https://github.com/nf-core/smrnaseq/pull/579) - Fix [#571](https://github.com/nf-core/smrnaseq/issues/571): CI requires nf-test with Nextflow 26.10.5 and a `nextflow lint` job (errors only). The minimum Nextflow version is raised from 25.10.4 to 26.10.5, and CI no longer tests 25.10.4.
- [[#554]](https://github.com/nf-core/smrnaseq/pull/554) - Improve documentation, add metromap.
- [[#559]](https://github.com/nf-core/smrnaseq/pull/559) - Fix [`MIRDEEP2_MIRDEEP2` errorStrategy](https://github.com/nf-core/smrnaseq/issues/558): exit statuses other than 255 aborted the run instead of retrying or finishing.
- [[#561]](https://github.com/nf-core/smrnaseq/pull/561) - Template update for nf-core/tools v4.2.1.
- [[#565]](https://github.com/nf-core/smrnaseq/pull/565) - Update nf-core modules and subworkflows (FastQC 0.13.0, fastp 1.4.0) and adapt pipeline code to the new module interfaces. Fix the mirtop conda environments (`ModuleNotFoundError: No module named 'six'`) via the upstream modules fix ([nf-core/modules#13679](https://github.com/nf-core/modules/pull/13679)). Fix the contamination filter statistics, which read fixed line numbers of the bowtie2 log and miscounted when bowtie2 prepended warnings. Update bowtie2/align and bowtie2/build to the upstream fix for version parsing and the stale container ([nf-core/modules#13676](https://github.com/nf-core/modules/pull/13676)). Remove the MultiQC plotly pin patch, which is no longer needed. Snapshot fastp JSON reports and the MultiQC tables derived from them by name only, because fastp 1.4.0's duplication rate is not deterministic in multi-threaded runs.
- [[#566]](https://github.com/nf-core/smrnaseq/pull/566) - Fix [#555](https://github.com/nf-core/smrnaseq/issues/555): migrate output publishing from `publishDir` to Nextflow workflow outputs (`output {}` block in `main.nf`); the output layout is unchanged.
- [[#580]](https://github.com/nf-core/smrnaseq/pull/580) - Fix two publishing rules that never matched: merged technical replicates are now saved to `cat_fastq/` with `--save_merged`, and an untarred `--bowtie_index` is only saved to `untar/` with `--save_intermediates` (previously always).
- [[#585]](https://github.com/nf-core/smrnaseq/pull/585) - Fix [#583](https://github.com/nf-core/smrnaseq/issues/583): `--save_reference` now saves the cleaned genome FASTA and the indices built by the pipeline (genome, mature and hairpin Bowtie1 indices, contaminant Bowtie2 indices) to `genome/`. With `--save_intermediates` alone, these files are still saved to `bowtie_index/`.
- [[#577]](https://github.com/nf-core/smrnaseq/pull/577) - Fix [#544](https://github.com/nf-core/smrnaseq/issues/544): run miRTrace on the raw reads instead of the fastp-trimmed reads, so it no longer trims reads a second time. The miRTrace output FASTA files are now named `<sample>.fasta` instead of `<sample>.fastp.fasta` (or `<sample>.fastp3.fastp.fasta`), since they no longer come from fastp output. The `mirtrace/qc` module is patched to stage its input reads as `<sample>.fastq.gz`.
- [[#582]](https://github.com/nf-core/smrnaseq/pull/582) - Fix [#581](https://github.com/nf-core/smrnaseq/issues/581): with `--three_prime_adapter auto-detect`, leave the adapter field of the miRTrace config empty instead of writing the literal string `auto-detect`. miRTrace cannot auto-detect adapters, so it runs without adapter trimming in this case.
- [[#594]](https://github.com/nf-core/smrnaseq/pull/594) - Fix [full-pipeline `-stub` runs](https://github.com/nf-core/smrnaseq/issues/587): handle a single miRTrace TSV in the MultiQC input, and add stubs to the local `FILTER_STATS`, `FORMAT_FASTA_MIRNA` and `PARSE_FASTA_MIRNA` modules. Add a `-stub` nf-test for `-profile test`.
- [[#539]](https://github.com/nf-core/smrnaseq/pull/539) - Add `--bowtie_align_args` to pass additional Bowtie 1 options to the genome mapping step (contributed by [@piplus2](https://github.com/piplus2)).
- [[#595]](https://github.com/nf-core/smrnaseq/pull/595) - Document that FastQC reports are only published with `--save_intermediates`, into `fastqc/raw/` and `fastqc/trimmed/`.
- [[#593]](https://github.com/nf-core/smrnaseq/pull/593) - Fix the contamination filter silently dropping all reads (or crashing with `Cannot access first() element from an empty List` once workflow outputs are used) when a cDNA, ncRNA, piRNA or other reference has no BLAT hit against the hairpins ([#586](https://github.com/nf-core/smrnaseq/issues/586)). Such a class now filters nothing from its reference and still reports its count. Also give the `other` class its own `meta.contaminant`, so its bowtie2 and stats file names no longer clash with the piRNA ones when both are set.
- [[#567]](https://github.com/nf-core/smrnaseq/pull/567) - Fix [misleading "log TPM" labels](https://github.com/nf-core/smrnaseq/issues/542): document that `*_logtpm.{txt,csv}` are log10(CPM + 0.001) without TMM or length normalisation (values and filenames unchanged), fix the edgeR `tower.yml` labels and globs, and align the `EDGER_QC` stub outputs.
- [[#596]](https://github.com/nf-core/smrnaseq/pull/596) - Fix [#572](https://github.com/nf-core/smrnaseq/issues/572): adopt typed params and typed processes. The minimum Nextflow version is now 26.04.0 (CI tests 26.04.0 and 26.10.5). Parameters are declared in a typed `params {}` block in `main.nf`, so command-line values are cast by type; this replaces the `paramAsBool()`/`paramAsInt()` helpers from #575. Unknown parameters given on the command line or in a params file now fail the run instead of producing a warning, and values of the wrong type fail with a Nextflow type error. The iGenomes defaults for `fasta` and `mirtrace_species` are now set in `nextflow.config`. All local modules are typed processes that report versions through the `versions` topic (this also adds the previously missing `EDGER_QC` versions). `listFiles()` is replaced by `listDirectory()`.
- [[#612]](https://github.com/nf-core/smrnaseq/pull/612) - Fix [#560](https://github.com/nf-core/smrnaseq/issues/560): new UMI workflow. With `--with_umi`, `umi_tools extract` now runs first, on the raw reads, then fastp filters and clips the inserts, and UMICollapse deduplicates on UMI + insert (new local modules `UMI_TO_SEQUENCE` and `UMI_FROM_SEQUENCE` move the UMI into the read sequence and back). This replaces the previous order (UMICollapse on the trimmed reads including the kit adapter, extraction afterwards) and removes the `FASTP_LENGTH_FILTER` step and its `fastp/on_umi_extracted/` output. `-profile qiaseq` now sets the QIAseq UMI pattern and works with `--with_umi`. A warning is printed when the most frequent sequence of a sample uses more than 0.5% of all possible UMIs after deduplication (statistics in `umi_dedup/saturation/`). Deduplicated reads are saved to `umi_dedup/fastq_deduplicated/` (was `umi_dedup/bam_deduplicated/`) with `--save_umi_intermeds`. `--skip_umi_extract_before_dedup` and `--umi_discard_read` are deprecated and ignored. `--with_umi` without `--umitools_bc_pattern` stops with an error. Remove the `--two-pass` option from UMICollapse, which has no effect in FastQ mode. Rewrite the UMI documentation, including a new section on choosing a UMI strategy.
- [[#600]](https://github.com/nf-core/smrnaseq/pull/600) - Document how to run genome quantification and miRDeep2 (triggered by `--fasta` or `--genome`), what they do and which outputs they produce, and warn at start-up when no genome FASTA is available, so these steps are skipped, with a specific message when `--bowtie_index` is given without a FASTA. Fix genome quantification and miRDeep2 being started when `--bowtie_index` is given without a FASTA (the `has_fasta` check was always true) ([#355](https://github.com/nf-core/smrnaseq/issues/355)).
- [[#613]](https://github.com/nf-core/smrnaseq/pull/613) - Fix [#174](https://github.com/nf-core/smrnaseq/issues/174): `mirtop/mirna.tsv` dropped counts of isomiRs reported in several rows for the same miRNA (split by sample), and gave isomiRs shared by several miRNAs to whichever miRNA came first. Shared isomiRs are now split between their candidate miRNAs in proportion to each candidate's unambiguous counts in that sample, or equally if none has any, and counts are rounded to integers so that each sample total is preserved. Document these rules in `docs/output.md`. Sample names in the `mirna.tsv` header are no longer altered by R (e.g. `2-treated` was written as `X2.treated`).
- [[#599]](https://github.com/nf-core/smrnaseq/pull/599) - Fix [#598](https://github.com/nf-core/smrnaseq/issues/598): add `--mirna_forward_only`, which adds Bowtie 1 `--norc` to the mature, hairpin and seqcluster alignments so that reads are not assigned to the reverse complement of a miRNA reference, and enable it in the `qiaseq` profile. It can also be used with the other built-in protocols, which are all sense-stranded. QIAseq counts can change; `--mirna_forward_only false` restores the previous behaviour (contributed by [karmaout](https://github.com/karmaout)).
- [[#604]](https://github.com/nf-core/smrnaseq/pull/604) - Fix mirtop `Database not found in --mirna <species>.gff3` when the miRBase GFF3 is downloaded automatically: use the plain-text `https://mirbase.org/download/<species>.gff3` endpoint instead of `download/CURRENT/genomes/`, which wraps the file in HTML. Document the GFF3 header requirement and the `--database` workaround for custom GFF3 files ([#284](https://github.com/nf-core/smrnaseq/issues/284)).
- [[#611]](https://github.com/nf-core/smrnaseq/pull/611) - Add the miRBase/MirGeneDB version and genome build, read from the miRNA GFF3 header, to the software versions YAML and MultiQC report ([#266](https://github.com/nf-core/smrnaseq/issues/266)). Stop the run with a clear error if the miRNA GFF is an HTML page (as served by `https://mirbase.org/download/CURRENT/genomes/<species>.gff3`), and warn if it does not start with `##gff-version`. Without a miRNA GFF (e.g. when mirtop is skipped), report the database and the mature/hairpin FASTA file names instead.
- [[#609]](https://github.com/nf-core/smrnaseq/pull/609) - Add `--skip_mirtop` and a clear error when miRBase has no GFF3 file for `--mirtrace_species`, so species such as sheep (`oar`) can be run without a GFF3 file; document how to run species without a miRBase GFF3 ([#533](https://github.com/nf-core/smrnaseq/issues/533)).
- [[#601]](https://github.com/nf-core/smrnaseq/pull/601) - Document in the usage docs that `--umitools_method` sets the UMICollapse deduplication algorithm (`dir`, `adj` or `cc`), describe the three algorithms and how to set other UMICollapse options, and add a pipeline test for `--umitools_method` ([#531](https://github.com/nf-core/smrnaseq/issues/531)).
- [[#607]](https://github.com/nf-core/smrnaseq/pull/607) - Add `mirna_quant/mirna_ids.tsv`, which maps the miRNA names used in the edgeR and mirtop outputs to miRBase accessions (`MIMAT`/`MI`) and precursors, for miRBase and MirGeneDB ([#357](https://github.com/nf-core/smrnaseq/issues/357)). Names that are not in the GFF, or all names when no GFF is used, are taken from the FASTA files, with the accession from the miRBase FASTA headers (`source` column). Add the optional `--mirgenedb_star` parameter, so that MirGeneDB star arms (`*`), which mirtop always reports, are also counted in the edgeR mature tables under the same names. The `test_mirgenedb` profile now uses it (data from [nf-core/test-datasets#2393](https://github.com/nf-core/test-datasets/pull/2393)). Document which identifiers each output uses.
- [[#608]](https://github.com/nf-core/smrnaseq/pull/608) - Accept `-M <int>` in `--bowtie_align_args` (one random best alignment for reads with more alignments; not combinable with `-m`) and reject `-m 0`, which Bowtie does not accept, and document how to quantify other small RNAs genome-wide from the genome alignment, including the Bowtie 1 multi-mapping (`NH` tag) pitfall for featureCounts ([#409](https://github.com/nf-core/smrnaseq/issues/409)).
- [[#614]](https://github.com/nf-core/smrnaseq/pull/614) - Add `--mirna_species` to filter the miRBase references by one or more comma-separated species or `all`, independently of `--mirtrace_species`, and accept a comma-separated list or `all` in `--mirgenedb_species`. With a single `--mirna_species`, the miRBase GFF3 of that species is downloaded; with several species or `all`, `--mirna_gtf` is required unless `--skip_mirtop` is set ([#549](https://github.com/nf-core/smrnaseq/issues/549)).
- [[#615]](https://github.com/nf-core/smrnaseq/pull/615) - Add `--mirdeep2_consensus_min_samples` to write a cross-sample consensus of the miRDeep2 miRNAs found in at least N samples (opt-in): `mirdeep2/mirdeep2_consensus.bed`, a standard six-column BED file, and `mirdeep2/mirdeep2_consensus.tsv` with the samples, miRDeep2 score, probability and per-sample IDs of each locus. Loci are merged across samples when they overlap by at least one base on the same strand. Add `--mirdeep2_consensus_min_probability` to use only miRNAs with a minimum estimated true-positive probability (entries without an estimate are then removed). Adds the nf-core modules `bedtools/sort` and `bedtools/merge` ([#176](https://github.com/nf-core/smrnaseq/issues/176)).
- [[#605]](https://github.com/nf-core/smrnaseq/pull/605) - Document miRDeep2 novel miRNA detection: genome FASTA requirement, inputs, `ext.args` options and how to read the CSV, BED and HTML results ([#32](https://github.com/nf-core/smrnaseq/issues/32)). miRDeep2 now runs with `-d` by default, so it no longer draws per-miRNA structure PDFs: they were never published and cost run time. If you turn them back on via `ext.args`, they are published to `mirdeep2/pdfs_<sample>/` and the links in the HTML report work (patch of the `mirdeep2/mirdeep2` module). Pass `-P` to miRDeep2 with miRBase references, whose mature IDs use `-5p`/`-3p`; it is not passed with `--mirgenedb`.
- [[#602]](https://github.com/nf-core/smrnaseq/pull/602) - Document how to change Bowtie options, such as the allowed mismatches, for the mature miRNA, hairpin and seqcluster alignments with `ext.args`, and that `--bowtie_align_args` only affects genome mapping ([#356](https://github.com/nf-core/smrnaseq/issues/356)).
- [[#603]](https://github.com/nf-core/smrnaseq/pull/603) - Document what the pipeline offers for small RNA biotypes other than miRNAs (contamination filter totals, miRTrace RNA types, genome alignments) and how to count them per feature ([#548](https://github.com/nf-core/smrnaseq/issues/548)).
- [[#606]](https://github.com/nf-core/smrnaseq/pull/606) - Document that samplesheets with a single sample are supported and add a single-sample pipeline test; the miRTrace `Cannot cast object ... TaskPath ... to class 'java.util.List'` error only affected v2.3.1 and earlier ([#249](https://github.com/nf-core/smrnaseq/issues/249)).
- [[#610]](https://github.com/nf-core/smrnaseq/pull/610) - Document why UMI deduplication with UMICollapse needs a lot of memory for deep samples and how to raise it, and the trade-offs of sequence-based and alignment-based UMI deduplication, with a workaround for alignment-based deduplication ([#530](https://github.com/nf-core/smrnaseq/issues/530)).
- [[#620]](https://github.com/nf-core/smrnaseq/pull/620) - Remove the `invalid input values: --modules_testdata_base_path` warning from nf-test runs by ignoring this test-only parameter in the validation of `tests/nextflow.config`.
- [[#618]](https://github.com/nf-core/smrnaseq/pull/618) - Add the nf-co2footprint (energy use and CO₂e report) and nf-prov (BioCompute Object) plugins, with reports in `pipeline_info/`, and replace the vendored nf-core utils subworkflows with the nf-core-utils plugin. The MultiQC report now has a methods description that cites the tools that ran. The minimum Nextflow version is now 26.10.0 (required by nf-prov 1.8.0). The AWS tests use `seqeralabs/action-seqera-launch` with the v2 syntax parser. New hidden parameter `--force_completion_email` to send the completion email for Seqera Platform launches.
- [[#617]](https://github.com/nf-core/smrnaseq/pull/617) - Add `--umi_dedup_method` (`umicollapse`, the default and unchanged workflow, or `fgumi`). `--umi_dedup_method fgumi` is an **experimental**, opt-in UMI deduplication after alignment ([#535](https://github.com/nf-core/smrnaseq/issues/535), [#530](https://github.com/nf-core/smrnaseq/issues/530)): after UMI extraction (with chelae by default, see the next entry) and fastp, the reads are aligned with Bowtie 1 (`-k 1 --best`) to a reference of mature miRNA sequences with 5 nt flanks from the hairpin, and [fgumi](https://github.com/fulcrumgenomics/fgumi) 0.9.0 removes reads with the same position, strand and identical UMI. Reads that do not align to this reference are kept without deduplication. The deduplicated reads are used for all later steps; metrics are saved to `umi_dedup/fgumi/` and the reference to `umi_dedup/reference/`. `--umitools_method` and the UMI saturation statistics only apply to the default method.
- [[#617]](https://github.com/nf-core/smrnaseq/pull/617) - For the experimental fgumi deduplication, add `--umi_dedup_strategy` (`identity`, the default, `adjacency` or `edit`) and `--umi_extract_tool` (`chelae`, the default, or `umitools`) with `--chelae_read_structure` (set by `-profile qiaseq`): with `--umi_dedup_method fgumi`, [chelae](https://github.com/fulcrumgenomics/chelae) extracts the UMI by default, as a much faster, position-based alternative to `umi_tools extract`. `--umi_extract_tool umitools` uses `umi_tools extract` instead. The default UMICollapse method always uses `umi_tools extract`. Update the metro map.
- [[#617]](https://github.com/nf-core/smrnaseq/pull/617) - Follow-up to the review of [#618](https://github.com/nf-core/smrnaseq/pull/618): a remote `--multiqc_methods_description` (`s3://`, `https://`, ...) now stops the pipeline at start-up with a clear message instead of failing just before MultiQC, and the usage docs note that the `co2footprint_*` reports are not written to a remote `--outdir`.
- [[#617]](https://github.com/nf-core/smrnaseq/pull/617) - Update the `chelae/trim` module to chelae 0.3.0 ([nf-core/modules#13994](https://github.com/nf-core/modules/pull/13994)), `fgumi/sort` and `mirtrace/qc`. The local patch of `mirtrace/qc` is removed, because the module now names the FASTA files `<sample>.fasta` itself ([nf-core/modules#14002](https://github.com/nf-core/modules/pull/14002)); this also fixes its `nf-core modules lint` failure.

## v2.4.1 - 2026-01-08 - Red Zinc Spaniel

- [[#479]](https://github.com/nf-core/smrnaseq/pull/479) - Fix igenomes_base in nextflow_schema.
- [[#481]](https://github.com/nf-core/smrnaseq/pull/481) - Fix [MIRTOP_STATS IndexError](https://github.com/nf-core/smrnaseq/issues/477) - Fix mirtop process execution when mirgenedb is used.
- [[#482]](https://github.com/nf-core/smrnaseq/pull/482) - Update documentation regarding MirgeneDB input files.
- [[#486]](https://github.com/nf-core/smrnaseq/pull/486) - Replace `CSVTK_JOIN` to improve processing in large amount of files.
- [[#493]](https://github.com/nf-core/smrnaseq/pull/493) - Fix [[#488]](https://github.com/nf-core/smrnaseq/issues/488) - Fix runtime error that can occur when params.genome is set.
- [[#494]](https://github.com/nf-core/smrnaseq/pull/494) - Update [help text](https://github.com/nf-core/smrnaseq/issues/491) for `--fasta` parameter.
- [[#498]](https://github.com/nf-core/smrnaseq/pull/498) - Fix [bowtie_index channel](https://github.com/nf-core/smrnaseq/issues/496) when in dir format.
- [[#502]](https://github.com/nf-core/smrnaseq/pull/502) - Update BLAT.
- [[#507]](https://github.com/nf-core/smrnaseq/pull/507) - Fix mirgeneDB error in mirtop when the GFF used don't contain this keyword. Fix [slack comments](https://nfcore.slack.com/archives/CL66GAJBF/p1744225727593939?thread_ts=1737474621.740539&cid=CL66GAJBF).
- [[#509]](https://github.com/nf-core/smrnaseq/pull/509) - Add codeowners.
- [[#513]](https://github.com/nf-core/smrnaseq/pull/513) - Update miRTop.
- [[#515]](https://github.com/nf-core/smrnaseq/pull/515) - Template update for nf-core/tools v3.3.1
- [[#518]](https://github.com/nf-core/smrnaseq/pull/518) - Template update for nf-core/tools v3.5.1
- [[#520]](https://github.com/nf-core/smrnaseq/pull/520) - Updated JSON schemas.
- [[#521]](https://github.com/nf-core/smrnaseq/pull/521) - Update nf-core modules and subworkflows.
- [[#522]](https://github.com/nf-core/smrnaseq/pull/522) - Refactor and simplify pipeline test suite.
- [[#525]](https://github.com/nf-core/smrnaseq/pull/525) - Fix conda tests.
- [[#526]](https://github.com/nf-core/smrnaseq/pull/526) - Update UMI trimming docs to reflect that [fastp trims the qiaseq adapter before UMI extract](https://github.com/nf-core/smrnaseq/issues/503).

## v2.4.0 - 2024-10-14 - Navy Iron Boxer

- [[#349]](https://github.com/nf-core/smrnaseq/pull/349) - Fix [MIRTOP_QUANT conda issue](https://github.com/nf-core/smrnaseq/issues/347) - change conda-base to conda-forge channel.
- [[#350]](https://github.com/nf-core/smrnaseq/pull/350) - Fix [MIRTOP_QUANT conda issue](https://github.com/nf-core/smrnaseq/issues/347) - set python version to 3.7 to fix pysam issue.
- [[#361]](https://github.com/nf-core/smrnaseq/pull/361) - Fix [[#332]](https://github.com/nf-core/smrnaseq/issues/332) - Fix documentation to use only single-end.
- [[#364]](https://github.com/nf-core/smrnaseq/pull/364) - Fix [Protocol inheritance issue](https://github.com/nf-core/smrnaseq/issues/351) - fixing protocol inheritance from subworkflow with move to config profile(s) for different protocols.
- [[#372]](https://github.com/nf-core/smrnaseq/pull/372) - Fix [Plain test profile](https://github.com/nf-core/smrnaseq/issues/371) - Updated default protocol value to "custom".
- [[#374]](https://github.com/nf-core/smrnaseq/pull/374) - Fix [default tests](https://github.com/nf-core/smrnaseq/issues/375) so that they do not require additional profiles in CI. Change GitHub CI fail-fast strategy to false.
- [[#375]](https://github.com/nf-core/smrnaseq/pull/375) - Test [technical repeats](https://github.com/nf-core/smrnaseq/issues/212) - Test merging of technical repeats.
- [[#377]](https://github.com/nf-core/smrnaseq/pull/377) - Fix [Linting](https://github.com/nf-core/smrnaseq/issues/369) - Fixed linting warnings and updated modules & subworkflows.
- [[#378]](https://github.com/nf-core/smrnaseq/pull/378) - Fix [`--mirtrace_species` bug](<(https://github.com/nf-core/smrnaseq/issues/348)>) - Make `MIRTRACE` process conditional. Add mirgenedb test.
- [[#380]](https://github.com/nf-core/smrnaseq/pull/380) - Fix [edgeR_mirBase.R](https://github.com/nf-core/smrnaseq/issues/187) - Fix checking number of samples which causes error in plotMDS. Add nf-tests for local modules using custom R scripts.
- [[#381]](https://github.com/nf-core/smrnaseq/pull/381) - Update [Convert tests to nf-tests](https://github.com/nf-core/smrnaseq/issues/379) - CI tests to nf-tests.
- [[#382]](https://github.com/nf-core/smrnaseq/pull/382) - Add [collapse_mirtop.R](https://github.com/nf-core/smrnaseq/issues/174) - Add nf-tests for local modules using custom R scripts.
- [[#383]](https://github.com/nf-core/smrnaseq/pull/383) - Fix [parameter `--skip_fastp` throws an error](https://github.com/nf-core/smrnaseq/issues/263) - Fix parameter --skip_fastp.
- [[#384]](https://github.com/nf-core/smrnaseq/pull/384) - Fix [filter status bug fix](https://github.com/nf-core/smrnaseq/issues/360) - Fix filter stats module and add filter contaminants test profile.
- [[#386]](https://github.com/nf-core/smrnaseq/pull/386) - Fix [Nextflex trimming support](https://github.com/nf-core/smrnaseq/issues/365) - Fix Nextflex trimming support.
- [[#387]](https://github.com/nf-core/smrnaseq/pull/387) - Add [contaminant filter failure because the Docker image for BLAT cannot be pulled](https://github.com/nf-core/smrnaseq/issues/354) - Add nf-test to local module `blat_mirna` and fixes . Adds a small test profile to test contaminant filter results.
- [[#388]](https://github.com/nf-core/smrnaseq/pull/388) - Fix [igenomes fix](https://github.com/nf-core/smrnaseq/issues/360) - Fix workflow scripts so that they can use igenome parameters.
- [[#391]](https://github.com/nf-core/smrnaseq/pull/391) - Fix [error because of large chromosomes](https://github.com/nf-core/smrnaseq/issues/132) - Change `.bai` index for `.csi` index in `samtools_index` to fix .
- [[#392]](https://github.com/nf-core/smrnaseq/pull/392) - Update [Reduce tests](https://github.com/nf-core/smrnaseq/issues/389) - Combine and optimize tests, and reduce samplesheets sizes.
- [[#397]](https://github.com/nf-core/smrnaseq/pull/397) - Fix [contaminant filter failure because of the Docker image for BLAT](https://github.com/nf-core/smrnaseq/issues/354) - Improvements to contaminant filter subworkflow and replacement for nf-core modules.
- [[#398]](https://github.com/nf-core/smrnaseq/pull/398) - Update [Input channels](https://github.com/nf-core/smrnaseq/issues/390) - Updated channel and params handling through workflows.
- [[#405]](https://github.com/nf-core/smrnaseq/pull/405) - Fix [Umicollapse algo wrong set](https://github.com/nf-core/smrnaseq/issues/404) - Fix potential bug in Umicollapse (not effective as we do not allow PE data in smrnaseq - but for consistency)
- [[#420]](https://github.com/nf-core/smrnaseq/pull/420) - Fix [mirTrace produces an error in test nextflex](https://github.com/nf-core/smrnaseq/issues/419) - Allow config mode to be used in mirtrace/qc
- [[#425]](https://github.com/nf-core/smrnaseq/pull/425) - Raise [minimum required NXF version for pipeline](https://github.com/nf-core/smrnaseq/issues/424) - usage of `arity` in some modules now requires this
- [[#426]](https://github.com/nf-core/smrnaseq/pull/426) - Add [nf-core mirtop](https://github.com/nf-core/smrnaseq/issues/426) - replace local for nf-core `mirtop`
- [[#427]](https://github.com/nf-core/smrnaseq/pull/427) - Add [nf-core pigz uncompress](https://github.com/nf-core/smrnaseq/issues/422) - replace local `mirdeep_pigz`
- [[#429]](https://github.com/nf-core/smrnaseq/pull/429) - Make [saving of intermediate files optional](https://github.com/nf-core/smrnaseq/issues/424) - Allows user to choose whether to save intermediate files or not. Replaces several params that referred to the same such as `params.save_aligned` and `params.save_aligned_mirna_quant`.
- [[#430]](https://github.com/nf-core/smrnaseq/pull/430) - Emit a [warning if paired-end end data is used](https://github.com/nf-core/smrnaseq/issues/423) - pipeline handles SE data
- [[#432]](https://github.com/nf-core/smrnaseq/pull/432) - Update [MultiQC and all modules to latest version](https://github.com/nf-core/smrnaseq/issues/428) - Include UMIcollapse module in MultiQC.
- [[#435]](https://github.com/nf-core/smrnaseq/pull/435) - Replace local instances of bowtie for nf-core [`bowtie2`](https://github.com/nf-core/smrnaseq/issues/434) and [`bowtie1`](https://github.com/nf-core/smrnaseq/issues/433) - Additionally adds a `bioawk` module that cleans fasta files.
- [[#438]](https://github.com/nf-core/smrnaseq/pull/438) - Update [Mirtop to latest version](https://github.com/nf-core/smrnaseq/issues/437) - Process samples separately and join results with `CSVTK_JOIN`.
- [[#439]](https://github.com/nf-core/smrnaseq/pull/439) - Fix [Fix paired end samples processing](https://github.com/nf-core/smrnaseq/issues/415) - Fix paired end sample handling and add test profile.
- [[#441]](https://github.com/nf-core/smrnaseq/pull/441) - Migrate [local contaminant bowtie to nf-core](https://github.com/nf-core/smrnaseq/issues/436) - Replace local processes with `BOWTIE2_ALIGN`.
- [[#443]](https://github.com/nf-core/smrnaseq/pull/443) - Migrate [mirna and genome_quant bowtie to nf-core](https://github.com/nf-core/smrnaseq/issues/436) - Replace local processes with `BOWTIE_ALIGN`.
- [[#447]](https://github.com/nf-core/smrnaseq/pull/447) - Fix [Minor fixes and general pipeline cleanup](https://github.com/nf-core/smrnaseq/issues/400) - Update variable and processes names, update channel comments, remove unused modules and params.
- [[#448]](https://github.com/nf-core/smrnaseq/pull/448) - Migrate local mirdeep to [nf-core mirdeep2 modules and subworkflow](https://github.com/nf-core/smrnaseq/issues/443) and generate [test profile for mirdeep2](https://github.com/nf-core/smrnaseq/issues/399).
- [[#452]](https://github.com/nf-core/smrnaseq/pull/452) - Fix [Fix ch_bowtie_index channel structure](https://github.com/nf-core/smrnaseq/issues/451) and replace untarfiles with untar [replace untarfiles with untar](https://github.com/nf-core/smrnaseq/issues/449).
- [[#457]](https://github.com/nf-core/smrnaseq/pull/457) - QC all input [fasta files and clean them](https://github.com/nf-core/smrnaseq/issues/455).
- [[#459]](https://github.com/nf-core/smrnaseq/pull/459) - Update modules and subworkflows [and fix linting](https://github.com/nf-core/smrnaseq/issues/458).
- [[#462]](https://github.com/nf-core/smrnaseq/pull/462) - Remove automatic wrapping of fasta files by `seqkit replace`. Minor documentation updates.
- [[#464]](https://github.com/nf-core/smrnaseq/pull/464) - Added [proper licences and authorship information to scripts in `bin` folder](https://github.com/nf-core/smrnaseq/issues/465)

### Software dependencies

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| `bioawk`   | -           | 1.0         |
| `bowtie`   | 1.3.1       | 1.3.0       |
| `bowtie2`  | 2.4.5       | 2.5.2       |
| `csvtk`    | -           | 0.30        |
| `gawk`     | -           | 5.3.0       |
| `mirtop`   | 0.4.25      | 0.4.28      |
| `multiqc`  | 1.21        | 1.25.1      |
| `samtools` | 1.19.2      | 1.21        |
| `seqkit`   | 2.6.1       | 2.8.1       |

## v2.3.1 - 2024-04-18 - Gray Zinc Dalmation Patch

- [[#328]](https://github.com/nf-core/smrnaseq/pull/328) - Fix [casting issue](https://github.com/nf-core/smrnaseq/issues/327) in mirtrace module
- [[#334]](https://github.com/nf-core/smrnaseq/pull/334) - Fix [input channel cardinality](https://github.com/nf-core/smrnaseq/issues/331) in `MIRDEEP2_RUN` module
- [[#334]](https://github.com/nf-core/smrnaseq/pull/334) - Fix [bowtie conda version](https://github.com/nf-core/smrnaseq/issues/333) in `BOWTIE_MAP_SEQ` module
- [[#335]](https://github.com/nf-core/smrnaseq/pull/335) - Final fix for [casting issue](https://github.com/nf-core/smrnaseq/issues/327) in mirtrace module
- [[#337]](https://github.com/nf-core/smrnaseq/pull/337) - Fix [three_prime_adapter issue](https://github.com/nf-core/smrnaseq/issues/326), allow `auto-detect` as value
- [[#342]](https://github.com/nf-core/smrnaseq/pull/342) - Fix [phred offset issue](https://github.com/nf-core/smrnaseq/issues/341), allow specifying phred offset for FASTQ files
- [[#343]](https://github.com/nf-core/smrnaseq/pull/343) - Fix [mirdeep2 output missing](https://github.com/nf-core/smrnaseq/issues/330), fix mirdeep2 outputs missing in outdir

### Software dependencies

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| `multiqc`  | 1.20        | 1.21        |

## v2.3.0 - 2024-02-23 - Gray Zinc Dalmatian

- [[#307]](https://github.com/nf-core/smrnaseq/pull/307) - Clean up config file and improve output folder structure
- [[#299]](https://github.com/nf-core/smrnaseq/issues/299) - Bugfix for missing inputs in BAM stats (`genome_quant.r`)
- [[#164]](https://github.com/nf-core/smrnaseq/pull/164) - UMI Handling Feature implemented in the pipeline
- [[#302]](https://github.com/nf-core/smrnaseq/pull/302) - Merged in nf-core template v2.11.1
- [[#294]](https://github.com/nf-core/smrnaseq/pull/294) - Fixed contamination screening issues
- [[#309]](https://github.com/nf-core/smrnaseq/pull/309) - Merged in nf-core template v2.12.0
- [[#310]](https://github.com/nf-core/smrnaseq/pull/310) - Removed unnecessarily separate mirtrace subworkflow, now using module instead
- [[#311]](https://github.com/nf-core/smrnaseq/pull/311) - Fix use of FASTP, set `three_prime_adapter` per default
- [[#314]](https://github.com/nf-core/smrnaseq/pull/314) - Add parameters to control publishing of intermediate results
- [[#317]](https://github.com/nf-core/smrnaseq/pull/317) - Fixed issue with bowtie indices directly supplied
- [[#318]](https://github.com/nf-core/smrnaseq/pull/318) - Merged in nf-core template v2.13.0 and pinned nf-validator

### Parameters

| Old parameter | New parameter                |
| ------------- | ---------------------------- |
|               | `--with_umi`                 |
|               | `--umitools_extract_method`  |
|               | `--umitools_method`          |
|               | `--skip_umi_extract`         |
|               | `--umitools_bc_pattern`      |
|               | `--umi_discard_read`         |
|               | `--save_umi_intermeds`       |
|               | `--save_aligned`             |
|               | `--save_aligned_mirna_quant` |
|               | `--save_merged`              |

### Software dependencies

| Dependency    | Old version | New version |
| ------------- | ----------- | ----------- |
| `multiqc`     | 1.15        | 1.20        |
| `edgeR`       | 3.36.0      | 4.0.2       |
| `limma`       | 3.50.0      | 3.58.1      |
| `bioconvert`  | 0.4.3       | 1.1.1       |
| `mirdeep`     | 2.0.1       | 2.0.1.3     |
| `seqkit`      | 2.3.1       | 2.6.1       |
| `fastqc`      | 0.11.4      | 0.12.1      |
| `samtools`    | 1.17        | 1.19.2      |
| `umitools`    | <none>      | 1.1.5       |
| `umicollapse` | <none>      | 1.0.0       |

## [v2.2.4](https://github.com/nf-core/smrnaseq/releases/tag/2.2.4) - 2023-11-03

- Update template to 2.10
- [[#289]](https://github.com/nf-core/smrnaseq/issues/289) - Bugfix for issue with mirdeep2 channels ()
- [[#288]](https://github.com/nf-core/smrnaseq/issues/288) - Bugfix for issue with handling malformed GFF3 from mirbase
- Updated dependencies, including FASTQC, MultiQC 1.17, fastP and samtools to latest versions

### Parameters

| Old parameter | New parameter            |
| ------------- | ------------------------ |
|               | `--mirgenedb`            |
|               | `--mirgenedb_species`    |
|               | `--mirgenedb_gff`        |
|               | `--mirgenedb_mature`     |
|               | `--mirgenedb_hairpin`    |
|               | `--contamination_filter` |
|               | `--rrna`                 |
|               | `--trna`                 |
|               | `--cdna`                 |
|               | `--ncrna`                |
|               | `--pirna`                |
|               | `--other_contamination`  |

## [v2.2.3](https://github.com/nf-core/smrnaseq/releases/tag/2.2.3) - 2023-09-06

- [[#271]](https://github.com/nf-core/smrnaseq/issues/271) - Bugfix for parsing hairpin and mature fasta files

## [v2.2.2](https://github.com/nf-core/smrnaseq/releases/tag/2.2.2) - 2023-09-04

- [[#253]](https://github.com/nf-core/smrnaseq/pull/253) - Remove globs from process alias when using ECR containers
- [[#237]](https://github.com/nf-core/smrnaseq/issues/237) - Fix illumina protocol clip parameters to default
- Remove public_aws_ecr profile
- [[#269]](https://github.com/nf-core/smrnaseq/pull/269) - Updated miRBase URLs with new location (old ones were broken)

### Software dependencies

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| `multiqc`  | 1.13        | 1.15        |
| `fastp`    | 0.23.2      | 0.23.4      |

## [v2.2.1](https://github.com/nf-core/smrnaseq/releases/tag/2.2.1) - 2023-05-12

### Enhancements & fixes

- [[#238](https://github.com/nf-core/smrnaseq/issues/238)] - Restored the missing mirtop outputs
- [[#242](https://github.com/nf-core/smrnaseq/issues/242)] - Fixed mirtrace using wrong input fastq files (untrimmed)

## [v2.2.0](https://github.com/nf-core/smrnaseq/releases/tag/2.2.0) - 2023-04-26

- [[#220](https://github.com/nf-core/smrnaseq/issues/220)] - Fixed an issue where miRTrace reports fastq basename instead of sample ID
- [[#208](https://github.com/nf-core/smrnaseq/issues/208)] - Fixed usability of `--skip_qc` parameter
- Updated FASTP module to allow direct addition of adapter_fasta file to it
- [[#205](https://github.com/nf-core/smrnaseq/issues/205)] - Fix mirTrace Report to be a single report again instead of per sample reports
- [[#206](https://github.com/nf-core/smrnaseq/issues/206)] - Use % as separator in sed commands to enable conda working properly on OSX and Linux
- [[#207](https://github.com/nf-core/smrnaseq/issues/224)] - Fix Samplesheet print error
- Group samples by adapter sequence before running mirtrace
- Remove `--skip_qc` parameter

## [v2.1.0](https://github.com/nf-core/smrnaseq/releases/tag/2.1.0) - 2022-10-20 Maroon Tin Dalmatian

### Enhancements & fixes

- [[#12](https://github.com/nf-core/smrnaseq/issues/12)] - Enabled the use of `MirGeneDB` as an alternative database insted of `miRBase`
- [[#113](https://github.com/nf-core/smrnaseq/issues/113)] - Added a optional contamination filtering step, including MultiQC plot
- [[#137](https://github.com/nf-core/smrnaseq/issues/137)] - Fixed issue with mirTop and MultiQC by upgrading to MultiQC V1.13dev
- [[#159](https://github.com/nf-core/smrnaseq/issues/159)] - Index files were not collected when `bowtie_index` was used and thus mapping was failing
- [[#161](https://github.com/nf-core/smrnaseq/issues/161)] - Trimmed output was not as documented and not correctly published
- [[#168](https://github.com/nf-core/smrnaseq/issues/168)] - Removed `mirtrace_protocol` as the parameter was redundant and `params.protocol` is entirely sufficient
- Updated pipeline template to [nf-core/tools 2.6.0](https://github.com/nf-core/tools/releases/tag/2.6.0)
- [[#188](https://github.com/nf-core/smrnaseq/pull/188)] - Dropped TrimGalore in favor of fastp QC and adapter trimming, improved handling of adapters and trimming parameters
- [[#194](https://github.com/nf-core/smrnaseq/issues/194)] - Added default adapters file for FastP improved miRNA adapter trimming

## [v2.0.0](https://github.com/nf-core/smrnaseq/releases/tag/2.0.0) - 2022-05-31 Aqua Zinc Chihuahua

### Major enhancements

- Updated pipeline template to [nf-core/tools 2.4.1](https://github.com/nf-core/tools/releases/tag/2.4.1)
- [[#137](https://github.com/nf-core/smrnaseq/issues/137)] - Update mirtop container to version `0.4.25` to fix multiqc error
- Port pipeline to the updated Nextflow DSL2 syntax adopted on nf-core/modules
- Bump minimum Nextflow version from `20.04.0` -> `21.10.3`
- Point to the proper test data branch
- Software version(s) will now be reported for every module imported during a given pipeline execution
- Updated `nextflow_schema.json` should now display correctly on Nextflow Tower
- Added mirtop logs to multiqc
- Allow a gene to be associated to a non null number of reads in all samples (in `edgeR_miRBase.r` script)

### Other enhancements & fixes

- [#134](https://github.com/nf-core/smrnaseq/issues/134) - Fixed colSum of zero issues for edgeR_miRBase.R script
- [#49](https://github.com/nf-core/smrnaseq/issues/49) - Integrated the existing umitools modules into the pipeline and extend the deduplication step.
- [#55](https://github.com/lpantano/seqcluster/pull/55) - update seqcluster to fix UMI-detecting bug

### Software dependencies

Note, since the pipeline is now using Nextflow DSL2, each process will be run with its own [Biocontainer](https://biocontainers.pro/#/registry). This means that on occasion it is entirely possible for the pipeline to be using different versions of the same tool. However, the overall software dependency changes compared to the last release have been listed below for reference.

| Dependency           | Old version | New version |
| -------------------- | ----------- | ----------- |
| `bioconductor-edger` | 3.26.5      | 3.36.0      |
| `bioconductor-limma` | 3.40.2      | 3.50.0      |
| `mirdeep2`           | 2.0.1.2     | 2.0.1.3     |
| `mirtop`             | 0.4.23      | 0.4.25      |
| `multiqc`            | 1.10.1      | 1.12.0      |
| `python`             | 3.7.3       | 3.8.3       |
| `r-base`             | 3.6.3       | 4.0.3       |
| `r-data.table`       | 1.12.4      | 1.14.2      |
| `r-gplots`           | 3.0.1.1     | 3.1.1       |
| `r-statmod`          | 1.4.32      | 1.4.36      |
| `samtools`           | 1.12        | 1.13        |
| `seqcluster`         | 1.2.7       | 1.2.9       |
| `seqkit`             | 0.16.0      | 2.0.0       |
| `trim-galore`        | 0.6.6       | 0.6.7       |
| `bioconvert`         | -           | 0.4.3       |
| `htseq`              | -           | -           |
| `markdown`           | -           | -           |
| `pymdown-extensions` | -           | -           |
| `pygments`           | -           | -           |
| `r-r.methodss3`      | -           | -           |
| `bowtie2`            | -           | 2.4.5       |
| `blat`               | -           | 36          |

### Parameters

| Old parameter        | New parameter    |
| -------------------- | ---------------- |
| `--conda`            | `--enable_conda` |
| `--clusterOptions`   |                  |
| `--publish_dir_mode` |                  |

> **NB:** Parameter has been **updated** if both old and new parameter information is present.
> **NB:** Parameter has been **added** if just the new parameter information is present.
> **NB:** Parameter has been **removed** if parameter information isn't present.

## [v1.1.0](https://github.com/nf-core/smrnaseq/releases/tag/1.1.0) - 2021-06-15

### Major changes

**:warning: Breaking changes!**

This release contains several major (potentially breaking) changes:

- The main input parameter has been changed from `--reads` to `--input` to standardize the pipeline with other nf-core pipelines
- All parameter documentation has moved into a new `nextflow_schema.json` file
- A `lib` folder with groovy helper classes has been added to the pipeline. This includes validation of input parameters using the schema defined in the `nextflow_schema.json` file

### General improvements

- remove spaces in genome headers and replace special nt by N in hairpin file for mirdeep2 to work. [[#69]](https://github.com/nf-core/smrnaseq/pull/79)
- Accept custom genome and remove non-canonical letters in the genome. Thanks to @sdjebali. Follow up from [[#63]](https://github.com/nf-core/smrnaseq/pull/63)
- Fix error when only one sample is in the input [[#31]](https://github.com/nf-core/smrnaseq/issues/31)
- Made `CamelCase` pipeline parameters `snake_case` and lower case
  - `clip_R1` -> `clip_r1`
  - `three_prime_clip_R1` -> `three_prime_clip_r1`
  - `saveReference` -> `save_reference`
  - `skipQC` -> `skip_qc`
  - `skipFastqc` -> `skip_fastqc`
  - `skipMultiqc` -> `skip_multiqc`
- Update with the latest `TEMPLATE` version for nf-core `1.12.1`
- Update conda environment with new packages and updates
- Added `--protocol custom` to allow custom adapter trimming modes [[#41]](https://github.com/nf-core/smrnaseq/issues/41)]
- Fix error when UMI is on the reads header: [[#35](https://github.com/nf-core/smrnaseq/issues/35)]
- Updated `params.mirtrace_species` to be properly initialised when using `--genome`, for all iGenomes species
- Made `params.mature` and `params.hairpin` default to miRBase FTP URL so that the file is automatically downloaded if not provided
- Allow `.fa` or `.fa.gz` files for mature and hairpin FASTA files.
- Add full-size benchmark / test dataset to run on AWS for each release (see `test_full.config`)
- Add `-f` flag to `gunzip` commands to deal with soft-links
- Add `--mirtrace_protocol` parameter to allow for more flexible selection of this parameter
- Added `--trim_galore_max_length` option [[#77](https://github.com/nf-core/smrnaseq/issues/77)]
- Solved memory usage issue for mirtrace in the main process and in the `get_software_versions` process [[#68](https://github.com/nf-core/smrnaseq/issues/68)]
- Removed logging of `single_end` parameter and added missing parameters to schema and config files
- Added "custom" as option for `--protocol` in the `nextflow_schema.json`

### Packaged software updates

- `fastqc=0.11.8` -> `0.11.9`
- `trim-galore=0.6.3` -> `0.6.5`
- `bowtie=1.2.2` -> `1.2.3`
- `multiqc=1.7` -> `1.9`
- `mirtop=0.4.22` -> `0.4.23`
- `seqcluster=1.2.5` -> `1.2.7`
- `htseq=0.11.2` -> `0.11.3`
- `fastx_toolkit=0.0.14` -> `0.0.14`
- `seqkit=0.10.1` -> `0.12.0`
- `mirtrace=1.0.0` -> `1.0.1`
- Added `conda-forge::python=3.7.3`
- Added `conda-forge::markdown=3.1.1`
- Added `conda-forge::pymdown-extensions=6.0`
- Added `conda-forge::pygments=2.5.2`
- Removed `conda-forge::r-markdown=1.0`

## [v1.0.0](https://github.com/nf-core/smrnaseq/releases/tag/1.0.0) - 2019-09-19

### Added

- Figures to output documentation
- Samtools stats for genome alignments
- Seqkit and remove razers
- Mirtop and razers tools
- Adapt code and docs to [nf-core](http://nf-co.re/) template
- Update tools and Dockerfile/Singularity to match current template

### Packaged software updates

- openjdk 8.0.144 -> 11.0.1
- fastqc 0.11.7 -> 0.11.8
- trim-galore 0.5.0 -> 0.6.2
- bioconductor-edger 3.20.7 -> 3.26.0
- bioconductor-limma 3.34.9 -> 3.40.0
- conda-forge::r-data.table 1.11.4 -> 1.12.2
- conda-forge::r-gplots 3.0.1 -> 3.0.1.1
- conda-forge::r-r.methodss3 1.7.1 -> 1.7.1
- htseq 0.9.1 -> 0.11.2
- r-markdown 0.9
- Added mirtop 0.4.18a
- Removed razers3 3.5.3
- Added seqkit 0.10.1-1
- Added seqcluster 1.2.5
- conda-forge::r-base=3.5.1 -> 3.6.1
- conda-forge::r-statmod=1.4.30 -> 1.4.32
- conda-forge::r-markdown=0.9 -> 1.0
- trim-galore=0.6.2 -> 0.6.3
- mirtop=0.4.18a -> 0.4.22
- bioconductor-edger=3.26.0 -> 3.26.5
- bioconductor-limma=3.40.0 -> 3.40.2

## 2019-01-10

### Added

- "protocol" with pre-defined settings
- miRTrace in the pipeline.

### Software updates

- multiqc 1.6 -> 1.7.

## 2018-08-06

### Added

- Port original pipeline [SciLifeLab/NGI-smRNAseq](https://github.com/SciLifeLab/NGI-smRNAseq) to [nf-core/smrnaseq](https://github.com/nf-core/smrnaseq).
- Use Bowtie 1 instead of Bowtie 2 for the alignment to host reference genome.
- Option for sequencing centre in BAM file.

### Software updates

- trim-galore 0.4.5 -> 0.5.0
- samtools 1.8 -> 1.9
- multiqc 1.5 -> 1.6
