#!/bin/bash

# This script runs snakemake using the pixi environment.
# It passes all command-line arguments directly to snakemake.

set -euo pipefail

pixi run snakemake "$@"

