# Igbo-Levant Ancestry Analysis Pipeline Makefile
# Usage: make [target]

.PHONY: all validate normalize qc merge pca admixture ancient fstats qpadm haplogroups report clean status help

# Default target
all:
	@./pipeline.sh all

# Individual pipeline steps
validate:
	@./pipeline.sh validate

normalize:
	@./pipeline.sh normalize

qc:
	@./pipeline.sh qc

merge:
	@./pipeline.sh merge

pca:
	@./pipeline.sh pca

admixture:
	@./pipeline.sh admixture

ancient:
	@./pipeline.sh ancient

fstats:
	@./pipeline.sh fstats

qpadm: fstats
	@echo "qpAdm is included in fstats step"

haplogroups:
	@./pipeline.sh haplogroups

report:
	@./pipeline.sh report

# Utility targets
clean:
	@./pipeline.sh clean

status:
	@./pipeline.sh status

help:
	@./pipeline.sh help

# Environment setup
setup-conda:
	@echo "Setting up conda environment..."
	@conda create -n ancestry python=3.11 -y || true
	@echo "Activate with: conda activate ancestry"
	@echo "Then install dependencies with: make install-deps"

install-deps:
	@echo "Installing bioinformatics dependencies..."
	@conda install -c bioconda plink=1.90b6.21 bcftools=1.18 htslib=1.18 admixture=1.3.0 eigensoft=7.2.1 king=2.2.5 -y
	@conda install -c conda-forge r-base=4.3 r-essentials r-data.table r-tidyverse r-optparse -y
	@pip install pandas numpy matplotlib jinja2 pyyaml seaborn plotly

# Quick analysis targets
quick-pca: validate normalize qc merge pca
	@echo "Quick PCA analysis completed"

quick-admixture: validate normalize qc merge admixture
	@echo "Quick ADMIXTURE analysis completed"

# Development targets
test-scripts:
	@echo "Testing all Python scripts syntax..."
	@python -m py_compile scripts/*.py

lint:
	@echo "Linting Python scripts..."
	@python -m flake8 scripts/ --max-line-length=100 || echo "flake8 not installed, skipping"

# Documentation
docs:
	@echo "Generating documentation..."
	@echo "See README.md for usage instructions"

.DEFAULT_GOAL := help

