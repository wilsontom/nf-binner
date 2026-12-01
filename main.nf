process RUN_BINNER {
    tag "${dataset}"
    label 'binner'
    cpus { params.cpus as int }

    input:
    tuple val(dataset), path(spectra, stageAs: 'spectra/*'), path(sample_info, stageAs: 'metadata/*')
    path processor
    env 'BINNER_SCAN_RANGE'
    env 'BINNER_INFUSION_THRESHOLD'
    env 'BINNER_DECIMAL_PLACES'
    env 'BINNER_CLASS_COLUMN'

    output:
    tuple val(dataset), path('binned_intensities.csv'), path('binanalysis.rds'), emit: results

    script:
    """
    Rscript "${processor}" "${task.cpus}"
    """
}

workflow {
    main:
    if (!params.input) {
        error 'Set --input to one or more comma-separated directories of centroided FIE-MS files.'
    }
    if (!(params.cpus.toString() ==~ /[1-9][0-9]*/) || !params.cpus.toString().isInteger()) {
        error '--cpus must be a positive integer.'
    }
    if (params.memory != null) {
        def memory
        try {
            memory = nextflow.util.MemoryUnit.of("${params.memory} GB".toString())
        } catch (IllegalArgumentException ignored) {
            error '--memory must be a positive number in GB, for example 32.'
        }
        if (memory.toBytes() <= 0) {
            error '--memory must be a positive number in GB, for example 32.'
        }
    }
    if (workflow.profile.tokenize(',').contains('hpc') && !params.apptainer_image) {
        error 'Set --apptainer_image to an image containing R and binneR when using -profile hpc.'
    }

    def targets = params.input.toString().split(',', -1).collect { it.trim() }
    if (targets.any { !it }) {
        error '--input contains an empty directory path.'
    }
    def directories = targets.collect { file(it, glob: false, checkIfExists: true) }
    def names = directories.collect { it.fileName?.toString() }
    if (names.any { !it || it in ['.', '..'] } || names.unique(false).size() != names.size()) {
        error 'Input directories must have distinct dataset names.'
    }
    if (params.sample_info && directories.size() != 1) {
        error '--sample_info requires a single input directory.'
    }

    def metadata = []
    if (params.sample_info) {
        def sheet = file(params.sample_info, glob: false, checkIfExists: true)
        if (!java.nio.file.Files.isRegularFile(sheet)) {
            error "--sample_info must be a CSV file: ${sheet}"
        }
        metadata = [sheet]
    }

    def datasets = directories.collect { directory ->
        if (!java.nio.file.Files.isDirectory(directory)) {
            error "Input is not a directory: ${directory}"
        }
        def spectra = java.nio.file.Files.list(directory).withCloseable { entries ->
            entries.filter { path ->
                java.nio.file.Files.isRegularFile(path) && path.fileName.toString() ==~ /(?i).+\.(mzml|mzxml)(\.gz)?/
            }.sorted().toList()
        }
        if (!spectra) {
            error "No mzML or mzXML files found in ${directory}."
        }
        tuple(directory.fileName.toString(), spectra, metadata)
    }

    RUN_BINNER(
        channel.fromList(datasets),
        file("${projectDir}/scripts/process_fie_ms.R", checkIfExists: true),
        params.scans == null ? 'auto' : params.scans.toString(),
        params.infusion_threshold.toString(),
        params.bin_dp.toString(),
        params.class_column == null ? 'none' : params.class_column.toString()
    )

    publish:
    processed = RUN_BINNER.out.results
}

output {
    processed {
        path { result -> "${result[0]}/" }
    }
}
