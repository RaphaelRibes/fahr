# The name of your binary.
# You might need to change this if your crate name in Cargo.toml is different.
BINARY_NAME=RHetA

# The directory to move the binary to.
SCRIPTS_DIR=scripts

.PHONY: all build clean snakemake

all: build

build:
	@echo "Building release binary..."
	cargo build --release
	@echo "Moving binary to $(SCRIPTS_DIR)/"
	mkdir -p $(SCRIPTS_DIR)
	mv target/release/$(BINARY_NAME) $(SCRIPTS_DIR)/
	@echo "Done. Binary is at $(SCRIPTS_DIR)/$(BINARY_NAME)"

snakemake: $(SCRIPTS_DIR)/$(BINARY_NAME)
	chmod +x $(SCRIPTS_DIR)/*
	@echo "Running Snakemake pipeline in pixi environment..."
	pixi run run-slurm $(ARGS)

$(SCRIPTS_DIR)/$(BINARY_NAME):
	$(MAKE) build

clean:
	@echo "Cleaning up..."
	cargo clean
	rm -f $(SCRIPTS_DIR)/$(BINARY_NAME)
	@echo "Done."
