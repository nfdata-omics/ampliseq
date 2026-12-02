process RAREFACTION {
    // tag "${taxtable},${database}"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'

    input:
    path(phyloseq_rds)
    val condition

    output:
    path("rarefied_physeq.RDS")             , emit: rarefied_phyloseq_rds
    path("*.{png,pdf}")                     , emit: rarefaction_plots
    path("*.csv")                           , emit: rarefaction_csv
    path "versions.yml"                     , emit: versions 

    when:
    task.ext.when == null || task.ext.when  

    script:
    def args = task.ext.args ?: ''
    
    """
    rarefaction.R $args "${phyloseq_rds}" "${condition}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        phyloseq: \$(Rscript -e "library(phyloseq); cat(as.character(packageVersion('phyloseq')))")
        microbiome: \$(Rscript -e "library(microbiome); cat(as.character(packageVersion('microbiome')))")
        microbiomeutilities: \$(Rscript -e "library(microbiomeutilities); cat(as.character(packageVersion('microbiomeutilities')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir nfdata/rarefaction
    touch rarefaction/alpha_pre_post_rarefaction.csv
    touch rarefaction/rarefaction.png
    touch rarefaction/rarefaction.pdf
    touch rarefaction/richness_comparison_boxplot.png
    touch rarefaction/richness_comparison_boxplot.pdf
    touch rarefaction/rarefied_physeq.RDS

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        phyloseq: \$(Rscript -e "library(phyloseq); cat(as.character(packageVersion('phyloseq')))")
        microbiome: \$(Rscript -e "library(microbiome); cat(as.character(packageVersion('microbiome')))")
        microbiomeutilities: \$(Rscript -e "library(microbiomeutilities); cat(as.character(packageVersion('microbiomeutilities')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
    END_VERSIONS
    """
}