process PHYLOGENETIC_TREES {
    //tag "$meta.id"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'

    input:
    path(asv_tax)
    path(feature_table) // caution: differs from asv_tax_species used in script 01
    path(tree)
    path(metadata) 
    val condition
    val contrast

    output:
    path("*.{png,pdf}")     , emit: phylo_trees_res
    path("*.html")          , emit: phylo_trees_html
    path "versions.yml"     , emit: versions 

    when:
    task.ext.when == null || task.ext.when  

    script:
    def args = task.ext.args ?: ''
    
    """
    phylogenetic_trees.R $args "${asv_tax}" "${feature_table}" "${tree}" "${metadata}" "${condition}" "${contrast}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        readr: \$(Rscript -e "suppressMessages(library(readr)); cat(as.character(packageVersion('readr')))")
        dplyr: \$(Rscript -e "suppressMessages(library(dplyr)); cat(as.character(packageVersion('dplyr')))")
        tidyr: \$(Rscript -e "suppressMessages(library(tidyr)); cat(as.character(packageVersion('tidyr')))")
        stringr: \$(Rscript -e "suppressMessages(library(stringr)); cat(as.character(packageVersion('stringr')))")
        tibble: \$(Rscript -e "suppressMessages(library(tibble)); cat(as.character(packageVersion('tibble')))")
        data.table: \$(Rscript -e "suppressMessages(library(data.table)); cat(as.character(packageVersion('data.table')))")
        ggplot2: \$(Rscript -e "suppressMessages(library(ggplot2)); cat(as.character(packageVersion('ggplot2')))")
        ggtree: \$(Rscript -e "suppressMessages(library(ggtree)); cat(as.character(packageVersion('ggtree')))")
        ape: \$(Rscript -e "suppressMessages(library(ape)); cat(as.character(packageVersion('ape')))")
        optparse: \$(Rscript -e "suppressMessages(library(optparse)); cat(as.character(packageVersion('optparse')))")
        htmlwidgets: \$(Rscript -e "suppressMessages(library(htmlwidgets)); cat(as.character(packageVersion('htmlwidgets')))")
        Hmisc: \$(Rscript -e "suppressMessages(library(Hmisc)); cat(as.character(packageVersion('Hmisc')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir nfdata/phylogenetic_trees
    touch phylogenetic_trees/tree_phylo.png
    touch phylogenetic_trees/tree_phylo.pdf
    touch phylogenetic_trees/tree_abundance.html
    touch phylogenetic_trees/tree_abundance.png
    touch phylogenetic_trees/tree_abundance.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        readr: \$(Rscript -e "suppressMessages(library(readr)); cat(as.character(packageVersion('readr')))")
        dplyr: \$(Rscript -e "suppressMessages(library(dplyr)); cat(as.character(packageVersion('dplyr')))")
        tidyr: \$(Rscript -e "suppressMessages(library(tidyr)); cat(as.character(packageVersion('tidyr')))")
        stringr: \$(Rscript -e "suppressMessages(library(stringr)); cat(as.character(packageVersion('stringr')))")
        tibble: \$(Rscript -e "suppressMessages(library(tibble)); cat(as.character(packageVersion('tibble')))")
        data.table: \$(Rscript -e "suppressMessages(library(data.table)); cat(as.character(packageVersion('data.table')))")
        ggplot2: \$(Rscript -e "suppressMessages(library(ggplot2)); cat(as.character(packageVersion('ggplot2')))")
        ggtree: \$(Rscript -e "suppressMessages(library(ggtree)); cat(as.character(packageVersion('ggtree')))")
        ape: \$(Rscript -e "suppressMessages(library(ape)); cat(as.character(packageVersion('ape')))")
        optparse: \$(Rscript -e "suppressMessages(library(optparse)); cat(as.character(packageVersion('optparse')))")
        htmlwidgets: \$(Rscript -e "suppressMessages(library(htmlwidgets)); cat(as.character(packageVersion('htmlwidgets')))")
        Hmisc: \$(Rscript -e "suppressMessages(library(Hmisc)); cat(as.character(packageVersion('Hmisc')))")
    END_VERSIONS
    """
}