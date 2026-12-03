#!/usr/bin/env python3

import argparse
import csv
import json

KPSC_SPECIES = ('Klebsiella pneumoniae', 'Klebsiella quasipneumoniae', 'Klebsiella variicola', 'Klebsiella africana',
                'Klebsiella quasivariicola')
MISSING = ('', '-', 'NA', 'unknown', 'Unknown')


def kleborate_row(path):
    if not path:
        return None
    with open(path, newline='', encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    return rows[0] if rows else {}


def column(row, module, name):
    value = row.get(f'{module}__{name}', row.get(name, ''))
    value = (value or '').strip()
    return None if value in MISSING else value


def as_int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def fastp_bases(path):
    with open(path, encoding='utf-8') as handle:
        data = json.load(handle)
    return data.get('summary', {}).get('after_filtering', {}).get('total_bases')


def read_coverage(args):
    if args.platform == 'illumina' and args.fastp_json and args.genome_size_bp:
        bases = fastp_bases(args.fastp_json)
        return round(bases / args.genome_size_bp, 1) if bases else None
    try:
        return round(float(args.coverage), 1)
    except (TypeError, ValueError):
        return None


def assembly_checks(row, args, failures, warnings):
    stats = {
        'total_size': as_int(column(row, 'general__contig_stats', 'total_size')),
        'contig_count': as_int(column(row, 'general__contig_stats', 'contig_count')),
        'n50': as_int(column(row, 'general__contig_stats', 'N50')),
        'largest_contig': as_int(column(row, 'general__contig_stats', 'largest_contig')),
    }
    total, contigs = stats['total_size'], stats['contig_count']
    if total is None:
        warnings.append('assembly length could not be measured')
    elif total < args.min_genome_size:
        failures.append(f'assembly length {total / 1e6:.2f} Mb is below {args.min_genome_size / 1e6:g} Mb')
    elif total > args.max_genome_size:
        failures.append(f'assembly length {total / 1e6:.2f} Mb is above {args.max_genome_size / 1e6:g} Mb '
                        '(possible contamination or mixed culture)')
    if contigs is not None and contigs > args.max_contigs:
        failures.append(f'{contigs} contigs (more than {args.max_contigs})')

    species = column(row, 'enterobacterales__species', 'species')
    match = column(row, 'enterobacterales__species', 'species_match')
    if species is None:
        warnings.append('species could not be determined')
    elif not species.startswith('Klebsiella pneumoniae'):
        if species.startswith(KPSC_SPECIES):
            warnings.append(f'species is {species}, in the K. pneumoniae species complex but not K. pneumoniae')
        else:
            failures.append(f'species is {species}, not K. pneumoniae')
    if species is not None and match is not None and match.lower() == 'weak':
        warnings.append(f'weak species match ({species})')
    return stats, species, match


def main():
    parser = argparse.ArgumentParser(description='Write the per-sample assembly QC record used by the FHIR and text reports')
    parser.add_argument('--sample_id', required=True)
    parser.add_argument('--platform', required=True, choices=['illumina', 'ont', 'fasta'])
    parser.add_argument('--kleborate', help='Kleborate results table with the species and contig_stats modules')
    parser.add_argument('--coverage', default='NA', help='Estimated read coverage (Nanopore), or NA')
    parser.add_argument('--fastp_json', help='fastp JSON report (Illumina), for the read coverage')
    parser.add_argument('--genome_size_bp', type=int, help='Expected genome size, for the Illumina read coverage')
    parser.add_argument('--min_coverage', type=float, default=30)
    parser.add_argument('--polishing', choices=['polished', 'failed'], help='Polishing result, if the assembly was polished')
    parser.add_argument('--polishing_tool', default='medaka')
    parser.add_argument('--polishing_model', default='')
    parser.add_argument('--min_genome_size', type=int, default=4_900_000)
    parser.add_argument('--max_genome_size', type=int, default=6_400_000)
    parser.add_argument('--max_contigs', type=int, default=1000)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()

    failures, warnings = [], []

    coverage = None
    if args.platform == 'fasta':
        coverage_status = 'NOT APPLICABLE'
    else:
        coverage = read_coverage(args)
        if coverage is None:
            coverage_status = 'UNKNOWN'
            warnings.append('read coverage could not be estimated')
        elif coverage < args.min_coverage:
            coverage_status = 'LOW'
            warnings.append(f'low read coverage ({coverage:g}x; minimum {args.min_coverage:g}x)')
        else:
            coverage_status = 'PASS'

    if args.polishing == 'failed':
        failures.append(f'{args.polishing_tool} polishing failed, so the unpolished assembly was used')

    stats, species, match = {}, None, None
    row = kleborate_row(args.kleborate)
    if row is not None:
        stats, species, match = assembly_checks(row, args, failures, warnings)

    qc = {
        'sample_id': args.sample_id,
        'platform': args.platform,
        'estimated_coverage': coverage,
        'min_coverage': None if args.platform == 'fasta' else args.min_coverage,
        'coverage_status': coverage_status,
        'polishing': args.polishing,
        'polishing_tool': args.polishing_tool if args.polishing else None,
        'polishing_model': (args.polishing_model or None) if args.polishing else None,
        'assembly': stats,
        'species': species,
        'species_match': match,
        'status': 'FAIL' if failures else 'WARNING' if warnings else 'PASS',
        'warnings': failures + warnings,
    }
    with open(args.output, 'w') as f:
        json.dump(qc, f, indent=2)


if __name__ == '__main__':
    main()
