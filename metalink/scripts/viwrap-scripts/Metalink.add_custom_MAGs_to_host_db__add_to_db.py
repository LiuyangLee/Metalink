#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2022 Zhichao Zhou
# SPDX-License-Identifier: GPL-3.0-or-later
# Based on ViWrap: https://github.com/AnantharamanLab/ViWrap
# Metalink modifications (2026):
# - Passed the GTDB-Tk result directory directly to iPHoP add_to_db and logged the command.

try:
    import warnings
    import sys
    import os
    from glob import glob
    warnings.filterwarnings("ignore")
except Exception as e:
    sys.stderr.write(str(e) + "\n\n")
    exit(1)

def add_custom_MAGs_to_host_db__add_to_db(viwrap_outdir, custom_MAGs_dir, iphop_db_dir, iphop_db_custom_dir):

    if custom_MAGs_dir[-1] == '/':
        custom_MAGs_dir = custom_MAGs_dir[:-1]

    iphop_add_to_db_cmd = f'iphop add_to_db --fna_dir {custom_MAGs_dir} --gtdb_dir {viwrap_outdir} --out_dir {iphop_db_custom_dir} --db_dir {iphop_db_dir}'
    print(iphop_add_to_db_cmd)
    os.system(iphop_add_to_db_cmd)

viwrap_outdir, custom_MAGs_dir, iphop_db_dir, iphop_db_custom_dir = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
add_custom_MAGs_to_host_db__add_to_db(viwrap_outdir, custom_MAGs_dir, iphop_db_dir, iphop_db_custom_dir)
