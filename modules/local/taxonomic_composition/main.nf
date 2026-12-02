process TAXONOMIC_COMPOSITION {
    tag "TAXONOMIC_COMPOSITION"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'

    input:
    path(asv_table)
    path(asv_tax_species)
    path(metadata)
    val condition
    path(tree)

    output:
    path("phyloseq.RDS")                        , emit: phyloseq_rds
    path("relative_abundance/**/*.csv")         , emit: csv_files
    path("relative_abundance/**/*.{png,pdf}")   , emit: plots
    path("prevalence/**/*.{png,pdf}")           , emit: prevalence_plots
    path("*.{png,pdf}")                         , emit: tax_comp_plots
    path "versions.yml"                         , emit: versions // version of tools used for multiqc

    when:
    task.ext.when == null || task.ext.when  // should be here

    script:
    def args = task.ext.args ?: '' // arguments passing to script
    
    """
    taxonomic_composition.R $args "${asv_table}" "${asv_tax_species}" "${metadata}" "${condition}" "${tree}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        phyloseq: \$(Rscript -e "library(phyloseq); cat(as.character(packageVersion('phyloseq')))")
        microbiomeutilities: \$(Rscript -e "library(microbiomeutilities); cat(as.character(packageVersion('microbiomeutilities')))")
        microbiome: \$(Rscript -e "library(microbiome); cat(as.character(packageVersion('microbiome')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        MicrobiotaProcess: \$(Rscript -e "library(MicrobiotaProcess); cat(as.character(packageVersion('MicrobiotaProcess')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
        ape: \$(Rscript -e "library(ape); cat(as.character(packageVersion('ape')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir taxonomic_composition
    touch taxonomic_composition/reads_distrib_plot.png
    touch taxonomic_composition/reads_distrib_plot.pdf
    touch taxonomic_composition/tax_boxplot.png
    touch taxonomic_composition/tax_boxplot.pdf
    touch taxonomic_composition/tax.png
    touch taxonomic_composition/tax.pdf
    touch taxonomic_composition/prevalence.png
    touch taxonomic_composition/prevalence.pdf
    touch taxonomic_composition/Relative_abundance.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        phyloseq: \$(Rscript -e "library(phyloseq); cat(as.character(packageVersion('phyloseq')))")
        microbiomeutilities: \$(Rscript -e "library(microbiomeutilities); cat(as.character(packageVersion('microbiomeutilities')))")
        microbiome: \$(Rscript -e "library(microbiome); cat(as.character(packageVersion('microbiome')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        MicrobiotaProcess: \$(Rscript -e "library(MicrobiotaProcess); cat(as.character(packageVersion('MicrobiotaProcess')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
        ape: \$(Rscript -e "library(ape); cat(as.character(packageVersion('ape')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
    END_VERSIONS
    """
}