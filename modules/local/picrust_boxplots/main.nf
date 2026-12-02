process PICRUST_BOXPLOTS {
    // tag "${taxtable},${database}"
    label 'process_single'

    container 'docker.io/nfdata/ampliseq-python:v1.0'
    
    input:
    path(ko_pred)       // Path to KEGG functional orthologs file
    path(ec_pred)       // Path to Enzyme Commission file
    path kegg_pkl       
    path ec_pkl         
    path ec_sub_pkl     
    path(metadata)
    val condition

    output:
    path("*.pdf")       , emit: picrust_boxplots
    path "versions.yml" , emit: versions 

    when:
    task.ext.when == null || task.ext.when 

    script:
    def args = task.ext.args ?: ''
    
    """
    picrust_plots.py $args --kegg "${ko_pred}" --ec "${ec_pred}" --kegg_pkl "${kegg_pkl}" --ec_pkl "${ec_pkl}" --ec_sub_pkl "${ec_sub_pkl}" --meta "${metadata}" --condition_col "${condition}"


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python -c "import platform; print(platform.python_version())")
        matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
        seaborn: \$(python -c "import seaborn; print(seaborn.__version__)")
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        numpy: \$(python -c "import numpy; print(numpy.__version__)")
        argparse: \$(python -c "import argparse; print(argparse.__version__)")
        re: \$(python -c "import re; print(re.__version__)")
    END_VERSIONS
    """

    stub:
    """
    mkdir nfdata/picrust 
    touch picrust/picrust_kegg.png
    touch picrust/picrust_kegg.pdf
    touch picrust/picrust_ec.png
    touch picrust/picrust_ec.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python -c "import platform; print(platform.python_version())")
        matplotlib: \$(python -c "import matplotlib; print(matplotlib.__version__)")
        seaborn: \$(python -c "import seaborn; print(seaborn.__version__)")
        pandas: \$(python -c "import pandas; print(pandas.__version__)")
        numpy: \$(python -c "import numpy; print(numpy.__version__)")
        argparse: \$(python -c "import argparse; print(argparse.__version__)")
        re: \$(python -c "import re; print(re.__version__)")
    END_VERSIONS
    """
}