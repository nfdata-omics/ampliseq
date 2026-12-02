process CLADOGRAM {
    // tag "${taxtable},${database}"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'

    input:
    path(ancom_diff_folders)              // Path to ancombc_formula differentials folder
    val contrast
    val lfc
    val qval

    output:
    path "cladograms*"      , emit: cladograms
    path "versions.yml"     , emit: versions 

    when:
    task.ext.when == null || task.ext.when  

    script:
    def args = task.ext.args ?: '' 
    
    """
    ancombc_cladogram.R $args "${ancom_diff_folders}" "${contrast}" ${lfc} ${qval}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        data.tree: \$(Rscript -e "library(data.tree); cat(as.character(packageVersion('data.tree')))")
        ggtree: \$(Rscript -e "library(ggtree); cat(as.character(packageVersion('ggtree')))")
        ggplot2: \$(Rscript -e "library(ggplot2); cat(as.character(packageVersion('ggplot2')))")
        ape: \$(Rscript -e "library(ape); cat(as.character(packageVersion('ape')))")
        dplyr: \$(Rscript -e "library(dplyr); cat(as.character(packageVersion('dplyr')))")
        tidyr: \$(Rscript -e "library(tidyr); cat(as.character(packageVersion('tidyr')))")
        stringr: \$(Rscript -e "library(stringr); cat(as.character(packageVersion('stringr')))")
        readr: \$(Rscript -e "library(readr); cat(as.character(packageVersion('readr')))")
        purrr: \$(Rscript -e "library(purrr); cat(as.character(packageVersion('purrr')))")
    END_VERSIONS
    """

    stub: // same folder as phylogenetic trees?
    """
    mkdir nfdata/trees 
    touch trees/cladogram_full.png
    touch trees/cladogram_full.pdf
    touch trees/cladogram_sig.png
    touch trees/cladogram_sig.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        data.tree: \$(Rscript -e "library(data.tree); cat(as.character(packageVersion('data.tree')))")
        ggtree: \$(Rscript -e "library(ggtree); cat(as.character(packageVersion('ggtree')))")
        ggplot2: \$(Rscript -e "library(ggplot2); cat(as.character(packageVersion('ggplot2')))")
        ape: \$(Rscript -e "library(ape); cat(as.character(packageVersion('ape')))")
        dplyr: \$(Rscript -e "library(dplyr); cat(as.character(packageVersion('dplyr')))")
        tidyr: \$(Rscript -e "library(tidyr); cat(as.character(packageVersion('tidyr')))")
        stringr: \$(Rscript -e "library(stringr); cat(as.character(packageVersion('stringr')))")
        readr: \$(Rscript -e "library(readr); cat(as.character(packageVersion('readr')))")
        purrr: \$(Rscript -e "library(purrr); cat(as.character(packageVersion('purrr')))")
        END_VERSIONS
    """
}