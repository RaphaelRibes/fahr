# RHetA

Takes the final vcf of each pops, calculate the residual heterozygotie after some filtering steps.

## Building

To build the project, run the following command from the root directory:

```sh
make
```

This will compile the Rust program in release mode and move the binary to the `scripts/` directory. The final executable will be located at `scripts/RHetA`.

## Usage

After building, you can run the program like this:

```sh
./scripts/RHetA
```

## Running Snakemake

This project uses Snakemake for workflow management, run within a `pixi` environment.

To execute the Snakemake pipeline, use the provided script. First, make it executable:

```sh
chmod +x scripts/*
```

Then, run the pipeline, passing any Snakemake arguments to the script:

```sh
./scripts/run_snakemake.sh [snakemake_options]
```

For example, to perform a dry run of the pipeline:

```sh
./scripts/run_snakemake.sh -n
```

## Cleaning

To remove the build artifacts and the binary from the `scripts` directory, run:

```sh
make clean
```
