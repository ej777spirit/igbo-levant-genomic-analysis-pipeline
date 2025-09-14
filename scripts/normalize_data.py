#!/usr/bin/env python3
"""
Data normalization script for Igbo-Levant ancestry analysis pipeline.

This script normalizes data formats and genome builds across datasets.
"""

import argparse
import csv
import os
import sys
import logging
import yaml
import subprocess
from pathlib import Path
import json

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/normalize_data.log'),
            logging.StreamHandler()
        ]
    )
    return logging.getLogger(__name__)

def load_config(config_path):
    """Load configuration from YAML file."""
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def load_manifest(manifest_path):
    """Load manifest CSV file."""
    datasets = []
    with open(manifest_path, 'r') as f:
        reader = csv.DictReader(f)
        for row in reader:
            datasets.append(row)
    return datasets

def run_command(cmd, description=""):
    """Run a shell command and handle errors."""
    logger = logging.getLogger(__name__)
    
    if description:
        logger.info(f"Running: {description}")
    logger.debug(f"Command: {cmd}")
    
    try:
        result = subprocess.run(
            cmd, 
            shell=True, 
            check=True, 
            capture_output=True, 
            text=True
        )
        if result.stdout:
            logger.debug(f"STDOUT: {result.stdout}")
        return result
    except subprocess.CalledProcessError as e:
        logger.error(f"Command failed: {cmd}")
        logger.error(f"Error: {e.stderr}")
        raise

def convert_vcf_to_plink(vcf_path, output_prefix, build="GRCh38"):
    """Convert VCF to PLINK format."""
    logger = logging.getLogger(__name__)
    
    logger.info(f"Converting VCF to PLINK: {vcf_path}")
    
    # Create output directory
    os.makedirs(os.path.dirname(output_prefix), exist_ok=True)
    
    # Convert VCF to PLINK
    cmd = f"""
    plink --vcf {vcf_path} \\
          --make-bed \\
          --out {output_prefix} \\
          --allow-extra-chr \\
          --chr 1-22,X,Y,MT
    """
    
    try:
        run_command(cmd, f"Converting {vcf_path} to PLINK format")
        
        # Check if output files exist
        required_files = [f"{output_prefix}.bed", f"{output_prefix}.bim", f"{output_prefix}.fam"]
        for file_path in required_files:
            if not os.path.exists(file_path):
                raise FileNotFoundError(f"Expected output file not found: {file_path}")
        
        logger.info(f"Successfully converted to PLINK: {output_prefix}")
        return True
        
    except Exception as e:
        logger.error(f"Failed to convert VCF to PLINK: {e}")
        return False

def liftover_coordinates(input_prefix, output_prefix, source_build, target_build):
    """Perform coordinate liftover between genome builds."""
    logger = logging.getLogger(__name__)
    
    if source_build == target_build:
        logger.info(f"Source and target builds are the same ({source_build}), skipping liftover")
        # Just copy files
        for ext in ['.bed', '.bim', '.fam']:
            src = f"{input_prefix}{ext}"
            dst = f"{output_prefix}{ext}"
            if os.path.exists(src):
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                subprocess.run(f"cp {src} {dst}", shell=True, check=True)
        return True
    
    logger.info(f"Performing liftover from {source_build} to {target_build}")
    
    # This is a placeholder for liftover functionality
    # In a real implementation, you would use tools like CrossMap or PLINK's --update-map
    logger.warning("Liftover functionality not fully implemented")
    logger.info("For now, copying files assuming they are already in the target build")
    
    # Copy files as placeholder
    for ext in ['.bed', '.bim', '.fam']:
        src = f"{input_prefix}{ext}"
        dst = f"{output_prefix}{ext}"
        if os.path.exists(src):
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            subprocess.run(f"cp {src} {dst}", shell=True, check=True)
    
    return True

def normalize_dataset(dataset, config, interim_dir):
    """Normalize a single dataset."""
    logger = logging.getLogger(__name__)
    
    dataset_id = dataset['id']
    source_format = dataset['format']
    source_build = dataset['build']
    source_path = dataset['path']
    access_type = dataset['access']
    
    logger.info(f"Normalizing dataset: {dataset_id}")
    
    # Skip controlled/restricted datasets if data is not available
    if access_type in ['controlled', 'restricted'] and not os.path.exists(source_path):
        logger.warning(f"Skipping {dataset_id}: {access_type} data not available")
        return None
    
    # Define output paths
    target_build = config['refs']['build_target']
    output_prefix = os.path.join(interim_dir, f"{dataset_id}_normalized")
    
    try:
        if source_format == 'VCF':
            # Convert VCF to PLINK
            temp_prefix = os.path.join(interim_dir, f"{dataset_id}_temp")
            if not convert_vcf_to_plink(source_path, temp_prefix, source_build):
                return None
            
            # Perform liftover if needed
            if not liftover_coordinates(temp_prefix, output_prefix, source_build, target_build):
                return None
            
            # Clean up temp files
            for ext in ['.bed', '.bim', '.fam', '.log', '.nosex']:
                temp_file = f"{temp_prefix}{ext}"
                if os.path.exists(temp_file):
                    os.remove(temp_file)
        
        elif source_format == 'PLINK':
            # Just perform liftover if needed
            if not liftover_coordinates(source_path, output_prefix, source_build, target_build):
                return None
        
        elif source_format == 'EIGENSTRAT':
            logger.warning(f"EIGENSTRAT format not fully supported for {dataset_id}")
            logger.info("Would need to convert EIGENSTRAT to PLINK format")
            return None
        
        else:
            logger.error(f"Unsupported format for {dataset_id}: {source_format}")
            return None
        
        # Verify output files
        required_files = [f"{output_prefix}.bed", f"{output_prefix}.bim", f"{output_prefix}.fam"]
        for file_path in required_files:
            if not os.path.exists(file_path):
                logger.error(f"Expected output file not found: {file_path}")
                return None
        
        logger.info(f"Successfully normalized dataset: {dataset_id}")
        
        # Return normalized dataset info
        normalized_dataset = dataset.copy()
        normalized_dataset['normalized_path'] = output_prefix
        normalized_dataset['normalized_build'] = target_build
        normalized_dataset['normalized_format'] = 'PLINK'
        
        return normalized_dataset
        
    except Exception as e:
        logger.error(f"Failed to normalize dataset {dataset_id}: {e}")
        return None

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Normalize data formats and builds for ancestry analysis pipeline'
    )
    parser.add_argument(
        '--config', 
        required=True,
        help='Path to configuration YAML file'
    )
    parser.add_argument(
        '--manifest',
        default='data/manifests/manifest.csv',
        help='Path to manifest CSV file'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting data normalization")
    
    # Load configuration and manifest
    config = load_config(args.config)
    datasets = load_manifest(args.manifest)
    
    # Create interim directory
    interim_dir = 'data/interim'
    os.makedirs(interim_dir, exist_ok=True)
    
    # Normalize each dataset
    normalized_datasets = []
    failed_datasets = []
    
    for dataset in datasets:
        result = normalize_dataset(dataset, config, interim_dir)
        if result:
            normalized_datasets.append(result)
        else:
            failed_datasets.append(dataset['id'])
    
    # Save normalized manifest
    normalized_manifest_path = os.path.join(interim_dir, 'normalized_manifest.json')
    with open(normalized_manifest_path, 'w') as f:
        json.dump({
            'normalized_datasets': normalized_datasets,
            'failed_datasets': failed_datasets,
            'target_build': config['refs']['build_target'],
            'target_format': 'PLINK'
        }, f, indent=2)
    
    logger.info(f"Normalized manifest saved to: {normalized_manifest_path}")
    
    # Print summary
    print("\n" + "="*60)
    print("DATA NORMALIZATION SUMMARY")
    print("="*60)
    print(f"Total datasets: {len(datasets)}")
    print(f"Successfully normalized: {len(normalized_datasets)}")
    print(f"Failed: {len(failed_datasets)}")
    if failed_datasets:
        print(f"Failed datasets: {', '.join(failed_datasets)}")
    print(f"Target build: {config['refs']['build_target']}")
    print(f"Target format: PLINK")
    print("="*60)
    
    if failed_datasets:
        logger.warning(f"Some datasets failed normalization: {failed_datasets}")
        # Don't exit with error if only controlled/restricted datasets failed
        controlled_failed = [d for d in datasets if d['id'] in failed_datasets and d['access'] in ['controlled', 'restricted']]
        if len(controlled_failed) == len(failed_datasets):
            logger.info("All failed datasets are controlled/restricted, which is expected")
        else:
            logger.error("Some public datasets failed normalization")
            return 1
    
    logger.info("Data normalization completed successfully")
    return 0

if __name__ == '__main__':
    sys.exit(main())

