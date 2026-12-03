process ASSEMBLY_QC {
    tag "${meta.id}"
    label 'process_single'
    conda "conda-forge::python=3.12"
    container "quay.io/biocontainers/python:3.12.12"

    input:
    tuple val(meta), path(kleborate_txt), val(coverage), val(polish_status), path(fastp_json, stageAs: 'fastp/*')
    val genome_bp
    val min_genome_bp
    val max_genome_bp

    output:
    tuple val(meta), path("${meta.id}_assembly_qc.json"), emit: json
    path "versions.yml", emit: versions

    script:
    def args = []
    if (meta.platform == 'ont') {
        args << "--coverage ${coverage}" << "--min_coverage ${params.min_nanopore_coverage}"
        args << "--polishing ${polish_status}" << "--polishing_tool medaka" << "--polishing_model ${params.medaka_model}"
    } else if (meta.platform == 'illumina') {
        args << "--fastp_json ${fastp_json}" << "--genome_size_bp ${genome_bp}"
        args << "--min_coverage ${params.min_illumina_coverage}" << "--polishing polished" << "--polishing_tool pilon"
    }
    """
    assembly_qc.py \\
        --sample_id '${meta.id}' \\
        --platform ${meta.platform} \\
        --kleborate ${kleborate_txt} \\
        --min_genome_size ${min_genome_bp} \\
        --max_genome_size ${max_genome_bp} \\
        --max_contigs ${params.qc_max_contigs} \\
        ${args.join(' ')} \\
        --output ${meta.id}_assembly_qc.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"sample_id": "${meta.id}", "platform": "${meta.platform}", "status": "PASS", "warnings": []}' > ${meta.id}_assembly_qc.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
