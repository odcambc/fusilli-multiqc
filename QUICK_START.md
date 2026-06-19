# Quick Start: Testing fusilli-multiqc Locally

## The Problem

Snakemake creates conda environments in temporary directories, making it hard to test locally. This guide shows you how to test the plugin using the same environment file that Snakemake will use.

## Solution: Use the Same Environment File

The `envs/multiqc.yaml` file works for both:
- **Local testing** (on your machine)
- **Snakemake** (when it creates the conda environment)

## Step-by-Step

### 1. Create Local Test Environment

```bash
# From the fusilli-multiqc directory
conda env create -n fusilli-multiqc-test -f envs/multiqc.yaml
```

This creates a conda environment with:
- MultiQC and dependencies
- fusilli-multiqc installed in editable mode (`-e .`)

### 2. Activate and Test

```bash
conda activate fusilli-multiqc-test

# Verify installation
python test_installation.py

# Test with MultiQC (if you have test data)
multiqc /path/to/test/data/
```

### 3. Use in Your Snakemake Pipeline

1. **Copy the environment file to your Snakemake pipeline:**
   ```bash
   cp envs/multiqc.yaml /path/to/your/snakemake/pipeline/envs/
   ```

2. **Edit the path in the YAML file** (if fusilli-multiqc is not in the same directory):
   ```yaml
   dependencies:
     - pip:
       # Adjust path relative to where you run 'snakemake'
       - -e ../fusilli-multiqc
   ```

3. **Use in your Snakefile:**
   ```python
   rule multiqc:
       input:
           # your input files
       output:
           "multiqc_report.html"
       conda:
           "envs/multiqc.yaml"
       shell:
           "multiqc {input}"
   ```

## Key Points

- **Editable install (`-e`)**: Changes to code are immediately available
- **Same environment file**: Test locally with the exact same setup Snakemake will use
- **Path resolution**:
  - Locally: `-e .` installs from current directory
  - In Snakemake: Paths are relative to where you run `snakemake`

## Troubleshooting

**Module not found?**
- Check the path in `envs/multiqc.yaml` is correct relative to where you run `snakemake`
- Use absolute paths if unsure: `-e /absolute/path/to/fusilli-multiqc`

**Changes not showing up?**
- Make sure you're using editable install (`-e`)
- Recreate the environment: `conda env remove -n <name>` then recreate

**Want more details?**
- See [LOCAL_TESTING.md](LOCAL_TESTING.md) for comprehensive guide
- See [TESTING.md](TESTING.md) for testing strategies
