process PICRUST_HEATMAPS {
    // tag "${taxtable},${database}"
    label 'process_high'

    container 'docker.io/nfdata/ampliseq-r:v1.1.1'

    input:
    path(ko_pred)
    path(ec_pred)
    path(metadata)
    val condition
    path kegg_rds
    path ec_rds

    output:
    path "heatmap_*.pdf", emit: pdf
    path "heatmap_*.png", emit: png
    path "versions.yml" , emit: versions
    // path("*.R")                                 , emit: app_r
    // path("ht_kegg.rds")                         , emit: ht_kegg_rds
    // path("ht_ec.rds")                           , emit: ht_ec_rds
    // path("temp_kegg_categories_mapping.rds")    , emit: temp_kegg_rds
    // path("temp_ec_class_mapping.rds")           , emit: temp_ec_rds

    when:
    task.ext.when == null || task.ext.when 

    script:
    def args = task.ext.args ?: ''

    """
    picrust_heatmaps.R $args "${ko_pred}" "${ec_pred}" "${metadata}" "${condition}" "${kegg_rds}" "${ec_rds}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        KEGGREST: \$(Rscript -e "library(KEGGREST); cat(as.character(packageVersion('KEGGREST')))")
        ComplexHeatmap: \$(Rscript -e "library(ComplexHeatmap); cat(as.character(packageVersion('ComplexHeatmap')))")
        InteractiveComplexHeatmap: \$(Rscript -e "library(InteractiveComplexHeatmap); cat(as.character(packageVersion('InteractiveComplexHeatmap')))")
        circlize: \$(Rscript -e "library(circlize); cat(as.character(packageVersion('circlize')))")
        dendextend: \$(Rscript -e "library(dendextend); cat(as.character(packageVersion('dendextend')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
        shiny: \$(Rscript -e "library(shiny); cat(as.character(packageVersion('shiny')))")
        shinyjs: \$(Rscript -e "library(shinyjs); cat(as.character(packageVersion('shinyjs')))")
        shinyWidgets: \$(Rscript -e "library(shinyWidgets); cat(as.character(packageVersion('shinyWidgets')))")
    END_VERSIONS

    """

    stub:
    """
    mkdir picrust 
    touch picrust/app.R

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        KEGGREST: \$(Rscript -e "library(KEGGREST); cat(as.character(packageVersion('KEGGREST')))")
        ComplexHeatmap: \$(Rscript -e "library(ComplexHeatmap); cat(as.character(packageVersion('ComplexHeatmap')))")
        InteractiveComplexHeatmap: \$(Rscript -e "library(InteractiveComplexHeatmap); cat(as.character(packageVersion('InteractiveComplexHeatmap')))")
        circlize: \$(Rscript -e "library(circlize); cat(as.character(packageVersion('circlize')))")
        dendextend: \$(Rscript -e "library(dendextend); cat(as.character(packageVersion('dendextend')))")
        RColorBrewer: \$(Rscript -e "library(RColorBrewer); cat(as.character(packageVersion('RColorBrewer')))")
        shiny: \$(Rscript -e "library(shiny); cat(as.character(packageVersion('shiny')))")
        shinyjs: \$(Rscript -e "library(shinyjs); cat(as.character(packageVersion('shinyjs')))")
        shinyWidgets: \$(Rscript -e "library(shinyWidgets); cat(as.character(packageVersion('shinyWidgets')))")
    END_VERSIONS
    """
}
