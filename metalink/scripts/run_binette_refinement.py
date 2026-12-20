#!/usr/bin/env python3

import argparse
import csv
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

CHECKM2_FIELDS = [
    'Name', 'Completeness', 'Contamination', 'Completeness_Model_Used',
    'Translation_Table_Used', 'Coding_Density', 'Contig_N50',
    'Average_Gene_Length', 'Genome_Size', 'GC_Content',
    'Total_Coding_Sequences', 'Total_Contigs', 'Max_Contig_Length',
    'Additional_Notes',
]


def fasta_files(path):
    path = Path(path)
    if not path.is_dir():
        return []
    return sorted(
        item for item in path.iterdir()
        if item.is_file() and item.suffix in ('.fa', '.fasta', '.fna')
        and 'unbinned' not in item.name.lower()
    )


def write_empty_report(path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', newline='') as handle:
        csv.DictWriter(handle, fieldnames=CHECKM2_FIELDS, delimiter='\t', lineterminator='\n').writeheader()


def final_bin_name(native_name):
    match = re.fullmatch(r'binette_bin(\d+)', native_name)
    if not match:
        raise ValueError('Unexpected Binette final bin name: {}'.format(native_name))
    return 'bin.{}'.format(match.group(1))


def convert_report(report_path, bins_dir, output_path):
    with open(report_path, newline='') as handle:
        rows = {row['name']: row for row in csv.DictReader(handle, delimiter='\t')}
    with open(output_path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=CHECKM2_FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for fasta in fasta_files(bins_dir):
            native_name = fasta.stem
            if native_name not in rows:
                raise ValueError('Binette report is missing final bin: {}'.format(native_name))
            row = rows[native_name]
            writer.writerow({
                'Name': final_bin_name(native_name),
                'Completeness': row['completeness'],
                'Contamination': row['contamination'],
                'Completeness_Model_Used': row.get('checkm2_model', ''),
                'Translation_Table_Used': '',
                'Coding_Density': row.get('coding_density', ''),
                'Contig_N50': row['N50'],
                'Average_Gene_Length': '',
                'Genome_Size': row['size'],
                'GC_Content': '',
                'Total_Coding_Sequences': '',
                'Total_Contigs': row.get('contig_count', ''),
                'Max_Contig_Length': '',
                'Additional_Notes': 'Binette origin={}; score={}; original_name={}'.format(
                    row.get('origin', ''), row.get('score', ''), row.get('original_name', '')
                ),
            })


def main():
    parser = argparse.ArgumentParser(description='Run Binette and adapt its output to Metalink')
    parser.add_argument('--labels', nargs='+', required=True)
    parser.add_argument('--bin-dirs', nargs='+', required=True)
    parser.add_argument('--contigs', required=True)
    parser.add_argument('--proteins', required=True)
    parser.add_argument('--work-dir', required=True)
    parser.add_argument('--final-bins', required=True)
    parser.add_argument('--quality-report', required=True)
    parser.add_argument('--checkm2-db', required=True)
    parser.add_argument('--threads', type=int, default=8)
    parser.add_argument('--min-completeness', type=float, default=50)
    parser.add_argument('--max-contamination', type=float, default=10)
    parser.add_argument('--min-length', type=int, default=200000)
    parser.add_argument('--max-length', type=int, default=50000000)
    parser.add_argument('--contamination-weight', type=float, default=5.0)
    parser.add_argument('--extra-args', default='')
    args = parser.parse_args()
    if len(args.labels) != len(args.bin_dirs):
        raise ValueError('Each Binette input directory must have one label')
    if len(set(args.labels)) != len(args.labels):
        raise ValueError('Binette input labels must be unique')

    work = Path(args.work_dir)
    if work.exists():
        shutil.rmtree(work)
    staging = work / 'input_bins'
    staging.mkdir(parents=True)
    selected_dirs = []
    for label, source in zip(args.labels, args.bin_dirs):
        files = fasta_files(source)
        if not files:
            print('Skipping empty binning configuration: {}'.format(label))
            continue
        destination = staging / label
        destination.mkdir()
        for fasta in files:
            os.symlink(str(fasta.resolve()), str(destination / fasta.name))
        selected_dirs.append(str(destination))

    final_bins = Path(args.final_bins)
    if final_bins.exists():
        shutil.rmtree(final_bins)
    if not selected_dirs:
        final_bins.mkdir(parents=True)
        write_empty_report(args.quality_report)
        print('No non-empty binning configurations; skipping Binette')
        return

    command = [
        'binette', '--bin_dirs', *selected_dirs,
        '--contigs', args.contigs,
        '--proteins', args.proteins,
        '--outdir', str(work / 'binette'),
        '--prefix', 'binette',
        '--threads', str(args.threads),
        '--checkm2_db', args.checkm2_db,
        '--min_completeness', str(int(args.min_completeness)),
        '--max_contamination', str(int(args.max_contamination)),
        '--min_length', str(args.min_length),
        '--max_length', str(args.max_length),
        '--contamination_weight', str(args.contamination_weight),
        '--no-progress', '--force',
        *shlex.split(args.extra_args),
    ]
    print('[BINETTE CMD] ' + shlex.join(command), flush=True)
    subprocess.run(command, check=True)

    native_bins = work / 'binette' / 'final_bins'
    native_report = work / 'binette' / 'final_bins_quality_reports.tsv'
    if not native_report.is_file():
        raise FileNotFoundError('Binette quality report not found: {}'.format(native_report))
    final_bins.mkdir(parents=True)
    for fasta in fasta_files(native_bins):
        output_name = final_bin_name(fasta.stem) + fasta.suffix
        os.symlink(str(fasta.resolve()), str(final_bins / output_name))
    convert_report(native_report, native_bins, args.quality_report)
    print('Binette refinement completed: {} final bins'.format(len(fasta_files(native_bins))))


if __name__ == '__main__':
    main()
