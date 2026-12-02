#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2022 Zhichao Zhou
# SPDX-License-Identifier: GPL-3.0-or-later
# Based on ViWrap: https://github.com/AnantharamanLab/ViWrap
# Metalink modifications (2026):
# - Made output-directory creation idempotent and stopped discarding iPHoP stdout.

try:
    import warnings
    import sys
    import os
    warnings.filterwarnings("ignore")
except Exception as e:
    sys.stderr.write(str(e) + "\n\n")
    exit(1)


def run_iphop(all_vRhyme_fasta_Nlinked, iphop_outdir, iphop_db_dir, threads):
    run_cmd = f'iphop predict --fa_file {all_vRhyme_fasta_Nlinked} --out_dir {iphop_outdir} -t {threads} --db_dir {iphop_db_dir} --no_qc'
    os.makedirs(iphop_outdir, exist_ok=True)
    os.system(run_cmd)


all_vRhyme_fasta_Nlinked, iphop_outdir, iphop_db_dir, threads = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
run_iphop(all_vRhyme_fasta_Nlinked, iphop_outdir, iphop_db_dir, threads)
