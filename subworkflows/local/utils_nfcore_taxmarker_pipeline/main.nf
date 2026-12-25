//
// Subworkflow with functionality specific to the nf-core/taxmarker pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    taxonomy          //  string: Path to taxonomy file
    sequences         //  string: Path to sequences file, aligned or not
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/taxmarker ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/taxmarker/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --taxonomy taxonomy.tsv --sequences sequences.alnfna --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        true
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    // '' stands in for an absent taxonomy: a bare [] emitted by a channel is
    // flattened away by .combine(). workflows/taxmarker.nf turns it back into [] at
    // PREPAREINPUT's input tuple.
    ch_taxonomy  = taxonomy ? channel.fromPath(taxonomy) : channel.value('')
    ch_sequences = channel.fromPath(sequences)

    emit:
    taxonomy  = ch_taxonomy
    sequences = ch_sequences
    versions  = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Generate methods description for MultiQC
//
// Every tool a run can use, in the order the pipeline runs them, with its in-text
// citation and its bibliography entry (the references of CITATIONS.md). The workflow
// says which tools ran; only those are cited. Data sources such as GTDB are not tools
// and have no entry here, with one exception: the Catalogue of Life, which the pipeline
// downloads by itself, so users may not know they used it, and whose licence
// (CC BY 4.0) asks for credit.
def toolReferences() {
    return [
        seqkit: [
            'SeqKit (Shen et al. 2016)',
            '<li>Shen, W., Le, S., Li, Y., & Hu, F. (2016). SeqKit: a cross-platform and ultrafast toolkit for FASTA/Q file manipulation. PLoS One, 11(10), e0163962. doi: <a href="https://doi.org/10.1371/journal.pone.0163962">10.1371/journal.pone.0163962</a></li>'
        ],
        biopython: [
            'Biopython (Cock et al. 2009)',
            '<li>Cock, P. J., Antao, T., Chang, J. T., Chapman, B. A., Cox, C. J., Dalke, A., Friedberg, I., Hamelryck, T., Kauff, F., Wilczynski, B., & de Hoon, M. J. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. Bioinformatics, 25(11), 1422-1423. doi: <a href="https://doi.org/10.1093/bioinformatics/btp163">10.1093/bioinformatics/btp163</a></li>'
        ],
        gnparser: [
            'gnparser (Mozzherin et al. 2017)',
            '<li>Mozzherin, D. Y., Myltsev, A. A., & Patterson, D. J. (2017). "gnparser": a powerful parser for scientific names based on Parsing Expression Grammar. BMC Bioinformatics, 18(1), 279. doi: <a href="https://doi.org/10.1186/s12859-017-1663-3">10.1186/s12859-017-1663-3</a></li>'
        ],
        col: [
            'the Catalogue of Life (Bánki et al. 2026)',
            '<li>Bánki, O., Roskov, Y., Hernández Robles, D. R., Plata Corredor, C. A., et al. (2026). Catalogue of Life (COL26 Base, 2026-12-04). Catalogue of Life, Amsterdam, Netherlands. ISSN 2405-8858. doi: <a href="https://doi.org/10.48580/dgzzv">10.48580/dgzzv</a></li>'
        ],
        vsearch: [
            'VSEARCH (Rognes et al. 2016)',
            '<li>Rognes, T., Flouri, T., Nichols, B., Quince, C., & Mahé, F. (2016). VSEARCH: a versatile open source tool for metagenomics. PeerJ, 4, e2584. doi: <a href="https://doi.org/10.7717/peerj.2584">10.7717/peerj.2584</a></li>'
        ],
        raxtax: [
            'raxtax (Wahl et al. 2025)',
            '<li>Wahl, N. A., Koutsovoulos, G., Bettisworth, B., & Stamatakis, A. (2025). raxtax: a k-mer-based non-Bayesian taxonomic classifier. Bioinformatics, 41(12), btaf620. doi: <a href="https://doi.org/10.1093/bioinformatics/btaf620">10.1093/bioinformatics/btaf620</a></li>'
        ],
        mafft: [
            'MAFFT (Katoh and Standley 2013)',
            '<li>Katoh, K., & Standley, D. M. (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. Molecular Biology and Evolution, 30(4), 772-780. doi: <a href="https://doi.org/10.1093/molbev/mst010">10.1093/molbev/mst010</a></li>'
        ],
        hmmer: [
            'HMMER (Eddy 2011)',
            '<li>Eddy, S. R. (2011). Accelerated profile HMM searches. PLoS Computational Biology, 7(10), e1002195. doi: <a href="https://doi.org/10.1371/journal.pcbi.1002195">10.1371/journal.pcbi.1002195</a></li>'
        ],
        raxmlng: [
            'RAxML-NG (Kozlov et al. 2019)',
            '<li>Kozlov, A. M., Darriba, D., Flouri, T., Morel, B., & Stamatakis, A. (2019). RAxML-NG: a fast, scalable and user-friendly tool for maximum likelihood phylogenetic inference. Bioinformatics, 35(21), 4453-4455. doi: <a href="https://doi.org/10.1093/bioinformatics/btz305">10.1093/bioinformatics/btz305</a></li>'
        ],
        epang: [
            'EPA-ng (Barbera et al. 2019)',
            '<li>Barbera, P., Kozlov, A. M., Czech, L., Morel, B., Darriba, D., Flouri, T., & Stamatakis, A. (2019). EPA-ng: massively parallel evolutionary placement of genetic sequences. Systematic Biology, 68(2), 365-369. doi: <a href="https://doi.org/10.1093/sysbio/syy054">10.1093/sysbio/syy054</a></li>'
        ],
        sativa: [
            'SATIVA (Kozlov et al. 2016)',
            '<li>Kozlov, A. M., Zhang, J., Yilmaz, P., Glöckner, F. O., & Stamatakis, A. (2016). Phylogeny-aware identification and correction of taxonomically mislabeled sequences. Nucleic Acids Research, 44(11), 5022-5033. doi: <a href="https://doi.org/10.1093/nar/gkw396">10.1093/nar/gkw396</a></li>'
        ],
        sativaepang: [
            'sativa-epang (https://github.com/Aaramis/sativa-epang)',
            '<li>sativa-epang: leave-one-out placement and scoring with RAxML-NG and EPA-ng. <a href="https://github.com/Aaramis/sativa-epang">https://github.com/Aaramis/sativa-epang</a></li>'
        ],
        multiqc: [
            'MultiQC (Ewels et al. 2016)',
            '<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics, 32(19), 3047-3048. doi: <a href="https://doi.org/10.1093/bioinformatics/btw354">10.1093/bioinformatics/btw354</a></li>'
        ],
    ]
}

// The references of the tools that ran, in pipeline order.
def usedToolReferences(tools_used) {
    return toolReferences().findAll { tool, _reference -> tool in tools_used }.values()
}

def toolCitationText(tools_used) {
    return 'Tools used in the workflow included: ' + usedToolReferences(tools_used).collect { reference -> reference[0] }.join(', ') + '.'
}

def toolBibliographyText(tools_used) {
    return usedToolReferences(tools_used).collect { reference -> reference[1] }.join(' ')
}

def methodsDescriptionText(mqc_methods_yaml, tools_used) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = toolCitationText(tools_used)
    meta["tool_bibliography"] = toolBibliographyText(tools_used)


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
