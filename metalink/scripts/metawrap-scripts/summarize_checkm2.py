#!/usr/bin/env python
# SPDX-FileCopyrightText: 2026 Liuyang Li
# SPDX-License-Identifier: MIT
from __future__ import print_function

import csv
import sys


def read_source(path):
    source = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if fields and fields[0] != 'bin' and len(fields) >= 8:
                source[fields[0]] = fields[7]
    return source


def main():
    if len(sys.argv) not in (2, 3, 4):
        raise SystemExit(
            'Usage: summarize_checkm2.py quality_report.tsv [binner | manual previous.stats]'
        )

    mode = sys.argv[2] if len(sys.argv) >= 3 else None
    source = read_source(sys.argv[3]) if len(sys.argv) == 4 else {}
    with open(sys.argv[1]) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        required = {
            'Name', 'Completeness', 'Contamination', 'Completeness_Model_Used',
            'Contig_N50', 'Genome_Size', 'GC_Content'
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit('Missing CheckM2 columns: {}'.format(','.join(sorted(missing))))

        header = ['bin', 'completeness', 'contamination', 'GC', 'model', 'N50', 'size']
        if mode:
            header.append('binner')
        print('\t'.join(header))
        for row in reader:
            name = row['Name']
            binner = source.get(name, mode) if mode == 'manual' else mode
            values = [
                name,
                row['Completeness'],
                row['Contamination'],
                '{:.2f}'.format(float(row['GC_Content']) * 100),
                row['Completeness_Model_Used'],
                row['Contig_N50'],
                row['Genome_Size'],
            ]
            if mode:
                values.append(binner or 'NA')
            print('\t'.join(values))


if __name__ == '__main__':
    main()
