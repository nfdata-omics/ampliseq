process DIVERSITY {
    // tag "${taxtable},${database}"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'
    
    input:
    path(phyloseq_rds)
    val condition

    output:
    path("beta_diversity*")            , emit: beta_res
    //path("beta_diversity/*.txt")     , emit: score_tables
    path("alpha_diversity")            , emit: alpha_res
    path "versions.yml"                , emit: versions 

    when:
    task.ext.when == null || task.ext.when  

    script:
    def args = task.ext.args ?: '' 
    
    """
    alpha_beta_div.R $args "${phyloseq_rds}" "${condition}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        phyloseq: \$(Rscript -e "library(phyloseq); cat(as.character(packageVersion('phyloseq')))")
        microbiomeutilities: \$(Rscript -e "library(microbiomeutilities); cat(as.character(packageVersion('microbiomeutilities')))")
        microbiome: \$(Rscript -e "library(microbiome); cat(as.character(packageVersion('microbiome')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        patchwork: \$(Rscript -e "library(patchwork); cat(as.character(packageVersion('patchwork')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        MicrobiotaProcess: \$(Rscript -e "library(MicrobiotaProcess); cat(as.character(packageVersion('MicrobiotaProcess')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
        vegan: \$(Rscript -e "library(vegan); cat(as.character(packageVersion('vegan')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
        pairwiseAdonis: \$(Rscript -e "library(pairwiseAdonis); cat(as.character(packageVersion('pairwiseAdonis')))")
        ggpubr: \$(Rscript -e "library(ggpubr); cat(as.character(packageVersion('ggpubr')))")
        rlang: \$(Rscript -e "library(rlang); cat(as.character(packageVersion('rlang')))")
    END_VERSIONS
    """

    stub:
    """
    mkdir nfdata/diversity
    touch diversity/alpha_diversity/alpha_diversity.csv
    touch diversity/alpha_diversity/alpha_diversity_indices_errorbar.png
    touch diversity/alpha_diversity/alpha_diversity_indices_errorbar.pdf
    touch diversity/alpha_diversity/alpha_diversity_indices.png
    touch diversity/alpha_diversity/alpha_diversity_indices.pdf
    touch diversity/alpha_diversity/alpha_diversity_stats_global.csv
    touch diversity/alpha_diversity/alpha_diversity_pairwise_stats.csv
    touch diversity/alpha_diversity/alpha_shapiro_test_per_group.txt
    touch diversity/alpha_diversity/alpha_diversity_merged.png
    touch diversity/alpha_diversity/alpha_diversity_merged.pdf

    touch diversity/beta_diversity/pcoa/pcoa_all_methods.png
    touch diversity/beta_diversity/pcoa/pcoa_all_methods.pdf
    touch diversity/beta_diversity/pcoa/pcoa.png
    touch diversity/beta_diversity/pcoa/pcoa.pdf

    touch diversity/beta_diversity/nmds/nmds_all_methods.png
    touch diversity/beta_diversity/nmds/nmds_all_methods.pdf
    touch diversity/beta_diversity/ordination/nmds.txt

    touch diversity/beta_diversity/permanova/permanova.txt
    touch diversity/beta_diversity/permanova/permanova_pairwise.txt

    touch diversity/beta_diversity/betadispersion/betadispersion_boxplot.png
    touch diversity/beta_diversity/betadispersion/betadispersion_boxplot.pdf
    touch diversity/beta_diversity/betadispersion/betadispersion_anova.txt
    touch diversity/beta_diversity/betadispersion/beta_dispersion_all_methods.png
    touch diversity/beta_diversity/betadispersion/beta_dispersion_all_methods.pdf


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        phyloseq: \$(Rscript -e "library(phyloseq); cat(as.character(packageVersion('phyloseq')))")
        microbiomeutilities: \$(Rscript -e "library(microbiomeutilities); cat(as.character(packageVersion('microbiomeutilities')))")
        microbiome: \$(Rscript -e "library(microbiome); cat(as.character(packageVersion('microbiome')))")
        viridis: \$(Rscript -e "library(viridis); cat(as.character(packageVersion('viridis')))")
        patchwork: \$(Rscript -e "library(patchwork); cat(as.character(packageVersion('patchwork')))")
        tidyverse: \$(Rscript -e "library(tidyverse); cat(as.character(packageVersion('tidyverse')))")
        MicrobiotaProcess: \$(Rscript -e "library(MicrobiotaProcess); cat(as.character(packageVersion('MicrobiotaProcess')))")
        optparse: \$(Rscript -e "library(optparse); cat(as.character(packageVersion('optparse')))")
        vegan: \$(Rscript -e "library(vegan); cat(as.character(packageVersion('vegan')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
        pairwiseAdonis: \$(Rscript -e "library(pairwiseAdonis); cat(as.character(packageVersion('pairwiseAdonis')))")
        ggpubr: \$(Rscript -e "library(ggpubr); cat(as.character(packageVersion('ggpubr')))")
        rlang: \$(Rscript -e "library(rlang); cat(as.character(packageVersion('rlang')))")
    END_VERSIONS
    """
}