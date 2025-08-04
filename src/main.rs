use std::fs::File;
use std::io::{self, Write};
use std::process::exit;
use std::fs;
use std::path::{Path, PathBuf};

use clap::Parser;
use noodles_vcf as vcf;
use noodles_vcf::variant::record::samples::series::Value;

/// A fast VCF genotype counter
#[derive(Parser, Debug)]
#[command(author, version, about, long_about = None)]
struct Args {
    /// Input VCF.gz file
    #[arg(short, long)]
    input: PathBuf,

    /// Output file for the TSV data
    #[arg(short, long)]
    output: PathBuf,
}


fn main() {
    let args = Args::parse();
    if let Err(e) = run(&args.input, &args.output) {
        eprintln!("Error: {}", e);
        exit(1);
    }
}

fn run(input_path: &Path, output_path: &Path) -> io::Result<()> {
    if let Some(parent) = output_path.parent() {
        fs::create_dir_all(parent)?;
    }

    println!("Processing {} -> {}", input_path.display(), output_path.display());
    if let Err(e) = process_vcf(input_path, output_path) {
        eprintln!("Could not process {}: {}", input_path.display(), e);
    }

    Ok(())
}

fn process_vcf(vcf_path: &Path, tsv_path: &Path) -> io::Result<()> {
    // Open the VCF file.
    let mut reader = vcf::io::reader::Builder::default().build_from_path(vcf_path)?;

    // --- Read header and prepare data structures ---
    let header = reader.read_header()?;
    let sample_names = header.sample_names().clone();
    // Genotype counts: [0/0, 0/1, 1/0, 1/1, other]
    let mut genotypes: Vec<[usize; 4]> = vec![[0; 4]; sample_names.len()];

    // Iterate over the records in the file.
    for result in reader.records() {
        let record = result?;

        for (i, sample) in record.samples().iter().enumerate() {
            for value in sample.iter(&header) {
                match value {
                    Ok((k, v)) => {
                        if k != "GT" {
                            continue;
                        }
                        match v {
                            Some(Value::Genotype(gt)) => {
                                match gt.iter().map(|g| g.unwrap().0.unwrap_or(usize::MAX)).collect::<Vec<_>>()[..] {
                                    [0, 0] => {
                                        genotypes[i][0] += 1;
                                    }
                                    [0, 1] => {
                                        genotypes[i][1] += 1;
                                    }
                                    [1, 1] => {
                                        genotypes[i][2] += 1;
                                    }
                                    _ => {
                                        genotypes[i][3] += 1;
                                    }
                                }
                            }
                            _ => {
                                println!("Value: {:?}", v);
                            }
                        }
                    }
                    Err(e) => eprintln!("Error reading sample value: {}", e),
                }
            }
        }
    }

    // Write genotypes to TSV file
    let mut tsv = File::create(tsv_path)?;
    writeln!(
        tsv,
        "Sample\t0/0\t0/1\t1/1\t./."
    )?;
    for (i, sample) in sample_names.iter().enumerate() {
        writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}",
            sample,
            genotypes[i][0],
            genotypes[i][1],
            genotypes[i][2],
            genotypes[i][3],
        )?;
    }

    Ok(())
}