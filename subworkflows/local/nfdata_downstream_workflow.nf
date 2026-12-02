/*
 * NF- DATA DOWNSTREAM WORKFLOW
 * This workflow is designed to process and analyze data using Nextflow.
 * It includes various modules for rarefaction, alpha and beta diversity, picrust, phylogenetic trees and DAA.
 */

include { TAXONOMIC_COMPOSITION  } from '../../modules/local/taxonomic_composition/main'
include { DIVERSITY              } from '../../modules/local/diversity/main'
include { PHYLOGENETIC_TREES     } from '../../modules/local/phylogenetic_trees/main'
include { RAREFACTION            } from '../../modules/local/rarefaction/main'
include { CLADOGRAM              } from '../../modules/local/ancombc_cladogram/main'
include { DIFFERENTIAL_ABUNDANCE } from '../../modules/local/differential_abundance/main'
include { PICRUST_HEATMAPS       } from '../../modules/local/picrust_heatmaps/main'
include { PICRUST_BOXPLOTS       } from '../../modules/local/picrust_boxplots/main'

workflow NFDATA_DOWNSTREAM_WORKFLOW {

    take:
    ch_metadata
    feature_ch
    ko_pred_ch
    ec_pred_ch
    ancom_diff_ch                 
    rel_abund_ch      
    ch_dada2_asv
    ch_dada2_tax
    tax_species
    tree_nwk
    
    // asv_table                = ch_dada2_asv
    // asv_tax_ch               = tax
    // asv_tax_species_ch       = tax_species
    // tree_ch                  = tree_nwk

    // Picrust inputs
    // ko_pred_ch               = params.ITS ? Channel.empty() : Channel.of(file(params.ko_pred, checkIfExists: true))
    // ec_pred_ch               = params.ITS ? Channel.empty() : Channel.of(file(params.ec_pred, checkIfExists: true))

    main:
    // Define channels
    ch_versions              = Channel.empty()
    condition_ch             = Channel.of(params.condition)
    lfc_ch                   = params.lfc ? Channel.of(params.lfc) : Channel.empty()
    qval_ch                  = params.qval ? Channel.of(params.qval) : Channel.empty()
    
    // Main workflow
    TAXONOMIC_COMPOSITION(
        ch_dada2_asv, 
        tax_species,
        ch_metadata, 
        condition_ch, 
        tree_nwk
    )
    ps_rds_ch           = TAXONOMIC_COMPOSITION.out.phyloseq_rds
    ch_versions         = ch_versions.mix(TAXONOMIC_COMPOSITION.out.versions)

    DIVERSITY(
        ps_rds_ch, 
        condition_ch
    )
    ch_versions = ch_versions.mix(DIVERSITY.out.versions)

    PHYLOGENETIC_TREES(
        ch_dada2_tax,
        feature_ch,
        tree_nwk, 
        ch_metadata, 
        condition_ch,
        params.contrast
    )
    ch_versions = ch_versions.mix(PHYLOGENETIC_TREES.out.versions)

    RAREFACTION(
        ps_rds_ch, 
        condition_ch
    )
    ch_versions = ch_versions.mix(RAREFACTION.out.versions)

    CLADOGRAM(
        ancom_diff_ch,
        params.contrast,
        lfc_ch, 
        qval_ch
    )
    ch_versions = ch_versions.mix(CLADOGRAM.out.versions)

    DIFFERENTIAL_ABUNDANCE(
        ancom_diff_ch,
        rel_abund_ch,
        ch_metadata,
        condition_ch,
        lfc_ch, 
        qval_ch
    )
    ch_versions = ch_versions.mix(DIFFERENTIAL_ABUNDANCE.out.versions)

    //
    // MODULE: Predict functional potential of a bacterial community from marker genes with Picrust2
    //
    if ( !params.ITS ) {
            PICRUST_HEATMAPS(
            ko_pred_ch, 
            ec_pred_ch, 
            ch_metadata, 
            condition_ch, 
            params.kegg_rds, 
            params.ec_rds
        )
        ch_versions = ch_versions.mix(PICRUST_HEATMAPS.out.versions)

            PICRUST_BOXPLOTS(
            ko_pred_ch, 
            ec_pred_ch,
            params.kegg_pkl, 
            params.ec_pkl, 
            params.ec_sub_pkl,  
            ch_metadata, 
            condition_ch
        )
    ch_versions = ch_versions.mix(PICRUST_BOXPLOTS.out.versions)
        } else {
            log.info "Skipping PICRUST plots as --ITS is set to true"
    }

    emit:

    versions        = ch_versions
    phyloseq_rds    = ps_rds_ch
}