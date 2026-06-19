# Testing FUSILLI MultiQC Plugin

This document describes how to test the `fusilli-multiqc` plugin in a conda environment, including integration with Snakemake pipelines.

## Local Testing (In Situ)

### Option 1: Editable Install in Existing Conda Environment

If you have access to the conda environment created by Snakemake, you can install this package in editable mode:

```bash
# Activate the conda environment
conda activate <your-snakemake-env>

# Install in editable mode from this directory
cd /path/to/fusilli-multiqc
pip install -e .
```

This allows you to make changes to the code and test them immediately without reinstalling.

### Option 2: Test Installation Verification

After installation, verify that the entry points are registered:

```python
import pkg_resources
entry_points = list(pkg_resources.iter_entry_points('multiqc.modules.v1'))
fusilli_modules = [ep.name for ep in entry_points if 'fusilli' in ep.name]
print(f"Found FUSILLI modules: {fusilli_modules}")
# Should print: ['fusilli_detection', 'fusilli_diversity', 'fusilli_preprocessing', 'fusilli_partners']
```

### Option 3: Test with MultiQC

Run MultiQC on test data to verify the modules are discovered:

```bash
multiqc <test_results_directory>
```

The FUSILLI modules should appear in the MultiQC report if the expected input files are present.

## Snakemake Integration

### Option 1: Install via Conda Environment YAML

Add this package to your Snakemake conda environment definition (e.g., `envs/multiqc.yaml`):

```yaml
channels:
  - conda-forge
  - bioconda
  - defaults

dependencies:
  - python>=3.8
  - pip
  - multiqc>=1.0
  - pandas>=1.0
  - numpy>=1.0
  - pip:
    # Install from local path (relative to Snakemake working directory)
    - -e ../fusilli-multiqc
    # OR if in a different location:
    # - -e /absolute/path/to/fusilli-multiqc
    # OR if in a git repository:
    # - git+https://github.com/user/fusilli-multiqc.git@main
```

Then in your Snakemake rule:

```python
rule multiqc:
    input:
        # Your input files
    output:
        "multiqc_report.html"
    conda:
        "envs/multiqc.yaml"
    shell:
        "multiqc {input}"
```

### Option 2: Install via Pip in Snakemake Rule

Install the package directly in the rule using pip:

```python
rule multiqc:
    input:
        # Your input files
    output:
        "multiqc_report.html"
    conda:
        "envs/multiqc-base.yaml"  # Contains multiqc, pandas, numpy but not this package
    shell:
        """
        pip install -e /path/to/fusilli-multiqc
        multiqc {input}
        """
```

### Option 3: Use Relative Path from Snakemake Working Directory

If your Snakemake pipeline and this package are in related directories:

```
project/
├── snakemake_pipeline/
│   ├── Snakefile
│   └── envs/
│       └── multiqc.yaml
└── fusilli-multiqc/
    ├── setup.py
    └── ...
```

In `envs/multiqc.yaml`:

```yaml
dependencies:
  - pip:
    - -e ../../fusilli-multiqc
```

### Option 4: Install from Git Repository

If this package is in a git repository, you can install it directly:

```yaml
dependencies:
  - pip:
    - git+https://github.com/user/fusilli-multiqc.git@main
    # Or for a specific branch/tag:
    # - git+https://github.com/user/fusilli-multiqc.git@v1.0.0
```

## Testing Checklist

- [ ] Package installs without errors
- [ ] Entry points are registered correctly
- [ ] MultiQC discovers the modules
- [ ] Modules parse input files correctly
- [ ] Plots are generated as expected
- [ ] Summary tables appear in general stats

## Troubleshooting

### Module Not Found

If MultiQC doesn't find the modules:
1. Verify installation: `pip list | grep fusilli-multiqc`
2. Check entry points: Use the Python verification script above
3. Ensure MultiQC version is >= 1.0 (supports v1 entry points)

### Import Errors

If you see import errors:
1. Ensure all dependencies are installed: `multiqc>=1.0`, `pandas>=1.0`, `numpy>=1.0`
2. Check Python version: `python --version` (should be >= 3.8)
3. Verify package structure is correct

### Path Issues in Snakemake

If using relative paths in conda environment YAML:
- Paths are relative to the Snakemake working directory (where you run `snakemake`)
- Use absolute paths if the relative path is unclear
- Consider using environment variables or Snakemake config for flexibility
