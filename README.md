
## Dependencies

Most deps are installed via pixi.

See lockfile for version details.

Important stuff (infrastructural, for actually running the workflow) are as follows: 

- pixi v0.59.0 (deps below are managed via pixi)
- snakemake
- snakemake-executor-plugin-slurm (if running on slurm system)

Some other dependencies must be installed outside of pixi.

- apptainer/singularity


## pixi setup

```
# first time developing the project
pixi init
pixi project channel add conda-forge
pixi project channel add bioconda
pixi config set --local run-post-link-scripts insecure
pixi add snakemake snakemake-executor-plugin-slurm merqury quast kmer-jellyfish perl-bit-vector=7.4 perl-carp-clan=6.08 perl-perlio-gzip=0.20

# manually add compleasm env to pixi.toml

# subsequent use
pixi install
pixi shell
```

## run

```
pixi shell

snakemake --executor slurm --default-resources slurm_partition=main --jobs 100 --retries 1 --latency-wait 22 -kpn
```
