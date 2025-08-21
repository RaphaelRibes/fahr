# Filtre les variants et Analyse l'Hétérozygotie Résiduelle (FAHR)

Filter variants and analyze residual heterozygosity in VCF files.
Takes the final vcf of each pops, calculate the residual heterozygotie after some filtering steps.

## Building

To build the project, run the following command from the root directory:

```sh
make
```

This will compile the Rust program in release mode and move the binary to the `scripts/` directory. The final executable will be located at `scripts/RHetA`.

## Usage

After building, you can run the program like this for one population:

```sh
./scripts/FARH
```

## Running Snakemake

This project uses Snakemake for workflow management, run within a `pixi` environment.

To execute the Snakemake pipeline, use the following make command (you can pass any Snakemake arguments via the `ARGS` variable):

```sh
make snakemake ARGS="[snakemake_options]"
```

For example, to perform a dry run of the pipeline:

```sh
make snakemake ARGS="-n"
```

Or just to run the pipeline:

```sh
make snakemake
```

## Cleaning

To remove the build artifacts and the binary from the `scripts` directory, run:

```sh
make clean
```
