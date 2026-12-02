process SIDLE_PICRUSTPREP {
    label 'process_single'

    conda "conda-forge::sed=4.7"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://containers.biocontainers.pro/s3/SingImgsRepo/biocontainers/v1.2.0_cv1/biocontainers_v1.2.0_cv1.img' :
        'docker.io/biocontainers/biocontainers:v1.2.0_cv1' }"

    input:
    path(table)
    path(db_seq)

    output:
    path("features.fna")   , emit: fasta
    path("table.tsv")      , emit: table
    path("feature_map.tsv"), emit: map
    path "versions.yml"    , emit: versions_sidle_picrustprep, topic: versions

    script:
    """
    sidle_picrust_prep.sh $table $db_seq

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        sed: \$(sed --version 2>&1 | sed -n 1p | sed 's/sed (GNU sed) //')
    END_VERSIONS
    """
}
