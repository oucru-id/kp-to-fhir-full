include { CHOPPER       } from '../../modules/local/chopper'
include { NANOPLOT      } from '../../modules/local/nanoplot'
include { FLYE          } from '../../modules/local/flye'
include { MEDAKA_POLISH } from '../../modules/local/medaka_polish'
include { asNumber      } from './utils_params'

workflow ASSEMBLY_NANOPORE {
    take:
    reads
    genome_bp

    main:
    def min_coverage = asNumber(params.min_nanopore_coverage)
    CHOPPER(reads)
    NANOPLOT(CHOPPER.out.reads, genome_bp)
    FLYE(CHOPPER.out.reads)
    MEDAKA_POLISH(FLYE.out.assembly.join(CHOPPER.out.reads, failOnMismatch: true))

    MEDAKA_POLISH.out.polish_status
        .filter { _meta, status -> status != 'polished' }
        .subscribe { meta, _status ->
            log.warn "${meta.id}: medaka polishing failed, so the unpolished Flye assembly is used"
        }
    NANOPLOT.out.coverage
        .filter { _meta, coverage -> coverage == 'NA' || coverage.toString().toBigDecimal() < min_coverage }
        .subscribe { meta, coverage ->
            log.warn "${meta.id}: estimated Nanopore coverage after trimming is ${coverage}x " +
                     "(minimum ${params.min_nanopore_coverage}x); assembly, MLST/cgMLST and resistance " +
                     "calls for this sample may be unreliable"
        }

    emit:
    assembly    = MEDAKA_POLISH.out.assembly
    coverage      = NANOPLOT.out.coverage
    polish_status = MEDAKA_POLISH.out.polish_status
    qc          = NANOPLOT.out.qc.map { meta, stats, coverage_table -> [meta, [stats, coverage_table]] }
    versions    = CHOPPER.out.versions.mix(NANOPLOT.out.versions, FLYE.out.versions, MEDAKA_POLISH.out.versions)
}
