process DIFFERENTIAL_ABUNDANCE {
    // tag "${taxtable},${database}"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'

    input:
    path(ancom_diff_folders)              // Path to ancombc_formula differentials folder
    path(rel_abundance_tables)            // Path to relative abundance tables folder
    path(metadata)
    val condition
    val lfc
    val qval

    output:
    path("all_daa_results.rds")         , emit: daa_rds
    path "DAA*"                         , emit: daa_files
    path "versions.yml"                 , emit: versions // version of tools used for multiqc

    when:
    task.ext.when == null || task.ext.when  // should be here

    script:
    def args = task.ext.args ?: '' // arguments passing to script
    
    """
    DAA_ancombc.R $args "${ancom_diff_folders}" "${rel_abundance_tables}" "${metadata}" "${condition}" "${lfc}" "${qval}" 

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        EnhancedVolcano: \$(Rscript -e "library(EnhancedVolcano); cat(as.character(packageVersion('EnhancedVolcano')))")
        openxlsx: \$(Rscript -e "library(openxlsx); cat(as.character(packageVersion('openxlsx')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        gplots: \$(Rscript -e "library(gplots); cat(as.character(packageVersion('gplots')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
    END_VERSIONS
    """

    stub:
    """
    touch LFC_Heatmap.png
    touch LFC_Heatmap.pdf
    touch DAA_results.csv
    touch volcano.png
    touch volcano.pdf
    touch heatmap.png
    touch heatmap.pdf
    touch DAA_summary.txt
    touch all_daa_results.rds


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
       r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        EnhancedVolcano: \$(Rscript -e "library(EnhancedVolcano); cat(as.character(packageVersion('EnhancedVolcano')))")
        openxlsx: \$(Rscript -e "library(openxlsx); cat(as.character(packageVersion('openxlsx')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        gplots: \$(Rscript -e "library(gplots); cat(as.character(packageVersion('gplots')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
    END_VERSIONS
    """
}
