import os
from setuptools import setup, find_packages


# read the contents of your README file
this_directory = os.path.abspath(os.path.dirname(__file__))
with open(os.path.join(this_directory, 'README_DETAIL.md')) as f:
    long_description = f.read()


setup(
    name='metalink',
    version='0.5.0',
    url='https://github.com/LiuyangLee/Metalink',
    license='MIT AND GPL-3.0-or-later AND AGPL-3.0-or-later',
    license_files=['LICENSE', 'LICENSES/*'],
    author='Liuyang Li',
    author_email='cyanobacteria@yeah.net',
    description=('Metalink: Joint taxonomic and functional profiling of metagenomes and metatranscriptomes across resolution scales.'),
    long_description=long_description,
    long_description_content_type='text/markdown',
    packages=['metalink'],
    include_package_data=True,  # include all files in MANIFEST.in
    data_files=[],
    zip_safe=False,
    install_requires=[
        'click>=8.0,<9.0',  # uses ctx.get_parameter_source / click.core.ParameterSource
        'rich-click>=1.9,<2.0',
        'ruamel.yaml',       # used for config loading/dumping
        'setproctitle',      # display the CLI and Snakemake processes as metalink_cli and metalink_smk
        'snakemake>=7.32.4',
    ],
    # Note: most heavy bioinformatics dependencies are installed via conda.
    # The click pin also protects the use of click.core.ParameterSource and
    # __click_params__ internals in metalink.py.
    entry_points={
          'console_scripts': [
              'metalink = metalink.metalink:cli'
          ]
    },
    classifiers=["Topic :: Scientific/Engineering :: Bio-Informatics"],
)
