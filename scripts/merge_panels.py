#!/usr/bin/env python3
"""
Dataset merging script for Igbo-Levant ancestry analysis pipeline.

This script merges QC'd datasets and intersects SNPs.
"""

import argparse
import os
import sys
import logging
import yaml
import subprocess
import json
from pathlib import Path
import tempfile

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/merge_panels.log'),
            logging.StreamHandler()
        ]
    )
    return logging.getLogger(__name__)

def load_config(config_path):
    """Load configuration from YAML file."""
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def load_qc_manifest(manifest_path):
    """Load QC manifest JSON file."""
    with open(manifest_path, 'r') as f:
        return json.load(f)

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

def get_dataset_stats(plink_prefix):
    """Get basic statistics for a PLINK dataset."""
    logger = logging.getLogger(__name__)
    
    try:
        # Get sample count
        fam_file = f"{plink_prefix}.fam"
        with open(fam_file, 'r') as f:
            sample_count = sum(1 for line in f)
        
        # Get variant count
        bim_file = f"{plink_prefix}.bim"
        with open(bim_file, 'r') as f:
            variant_count = sum(1 for line in f)
        
        return {
            'samples': sample_count,
            'variants': variant_count
        }
    except Exception as e:
        logger.error(f"Failed to get dataset stats: {e}")
        return None

def create_merge_list(datasets, merge_dir):
    """Create a merge list file for PLINK."""
    logger = logging.getLogger(__name__)
    
    merge_list_file = os.path.join(merge_dir, 'merge_list.txt')
    
    # Filter datasets that have QC data available
    available_datasets = []
    for dataset in datasets:
        qc_path = dataset.get('qc_path')
        if qc_path and os.path.exists(f"{qc_path}.bed"):
            available_datasets.append(dataset)
        else:
            logger.warning(f"Skipping {dataset['id']}: QC data not available")
    
    if len(available_datasets) < 2:
        logger.error("Need at least 2 datasets to merge")
        return None, []
    
    # Write merge list (all datasets except the first one)
    with open(merge_list_file, 'w') as f:
        for dataset in available_datasets[1:]:  # Skip first dataset
            f.write(f"{dataset['qc_path']}\n")
    
    logger.info(f"Created merge list with {len(available_datasets)} datasets")
    return merge_list_file, available_datasets

def intersect_snps(datasets, output_dir):
    """Find intersection of SNPs across all datasets."""
    logger = logging.getLogger(__name__)
    
    logger.info("Finding SNP intersection across datasets")
    
    # Get SNP lists from each dataset
    snp_sets = []
    for dataset in datasets:
        bim_file = f"{dataset['qc_path']}.bim"
        if os.path.exists(bim_file):
            snps = set()
            with open(bim_file, 'r') as f:
                for line in f:
                    fields = line.strip().split()
                    if len(fields) >= 2:
                        snps.add(fields[1])  # SNP ID
            snp_sets.append(snps)
            logger.info(f"{dataset['id']}: {len(snps)} SNPs")
    
    if not snp_sets:
        logger.error("No SNP sets found")
        return None
    
    # Find intersection
    common_snps = snp_sets[0]
    for snp_set in snp_sets[1:]:
        common_snps = common_snps.intersection(snp_set)
    
    logger.info(f"Common SNPs across all datasets: {len(common_snps)}")
    
    # Save common SNPs list
    common_snps_file = os.path.join(output_dir, 'common_snps.txt')
    with open(common_snps_file, 'w') as f:
        for snp in sorted(common_snps):
            f.write(f"{snp}\n")
    
    logger.info(f"Common SNPs saved to: {common_snps_file}")
    return common_snps_file

def filter_datasets_to_common_snps(datasets, common_snps_file, output_dir):
    """Filter each dataset to common SNPs."""
    logger = logging.getLogger(__name__)
    
    logger.info("Filtering datasets to common SNPs")
    
    filtered_datasets = []
    
    for dataset in datasets:
        dataset_id = dataset['id']
        input_prefix = dataset['qc_path']
        output_prefix = os.path.join(output_dir, f"{dataset_id}_filtered")
        
        logger.info(f"Filtering {dataset_id} to common SNPs")
        
        try:
            cmd = f"""
            plink --bfile {input_prefix} \\
                  --extract {common_snps_file} \\
                  --make-bed \\
                  --out {output_prefix}
            """
            
            run_command(cmd, f"Filtering {dataset_id} to common SNPs")
            
            # Verify output
            if os.path.exists(f"{output_prefix}.bed"):
                stats = get_dataset_stats(output_prefix)
                if stats:
                    logger.info(f"{dataset_id} after filtering: {stats['samples']} samples, {stats['variants']} variants")
                
                filtered_dataset = dataset.copy()
                filtered_dataset['filtered_path'] = output_prefix
                filtered_dataset['filtered_stats'] = stats
                filtered_datasets.append(filtered_dataset)
            else:
                logger.error(f"Failed to create filtered dataset for {dataset_id}")
        
        except Exception as e:
            logger.error(f"Failed to filter {dataset_id}: {e}")
    
    return filtered_datasets

def merge_datasets(datasets, output_prefix):
    """Merge filtered datasets using PLINK."""
    logger = logging.getLogger(__name__)
    
    if len(datasets) < 2:
        logger.error("Need at least 2 datasets to merge")
        return False
    
    logger.info(f"Merging {len(datasets)} datasets")
    
    # Create temporary merge list
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', delete=False) as f:
        merge_list_file = f.name
        for dataset in datasets[1:]:  # Skip first dataset
            f.write(f"{dataset['filtered_path']}\n")
    
    try:
        # First attempt: simple merge
        cmd = f"""
        plink --bfile {datasets[0]['filtered_path']} \\
              --merge-list {merge_list_file} \\
              --make-bed \\
              --out {output_prefix}
        """
        
        try:
            run_command(cmd, "Merging datasets")
            logger.info("Datasets merged successfully")
            return True
            
        except subprocess.CalledProcessError as e:
            # Check if merge failed due to strand issues
            if "strand" in str(e.stderr).lower() or "missnp" in str(e.stderr).lower():
                logger.warning("Merge failed due to strand issues, attempting to resolve")
                
                # Try to flip strands and merge again
                missnp_file = f"{output_prefix}-merge.missnp"
                if os.path.exists(missnp_file):
                    logger.info("Flipping problematic SNPs and retrying merge")
                    
                    # Flip SNPs in the first dataset
                    flipped_prefix = f"{output_prefix}_flipped"
                    cmd_flip = f"""
                    plink --bfile {datasets[0]['filtered_path']} \\
                          --flip {missnp_file} \\
                          --make-bed \\
                          --out {flipped_prefix}
                    """
                    
                    run_command(cmd_flip, "Flipping problematic SNPs")
                    
                    # Retry merge with flipped dataset
                    cmd_retry = f"""
                    plink --bfile {flipped_prefix} \\
                          --merge-list {merge_list_file} \\
                          --make-bed \\
                          --out {output_prefix}
                    """
                    
                    run_command(cmd_retry, "Retrying merge with flipped SNPs")
                    logger.info("Datasets merged successfully after strand flipping")
                    
                    # Clean up flipped files
                    for ext in ['.bed', '.bim', '.fam', '.log']:
                        flipped_file = f"{flipped_prefix}{ext}"
                        if os.path.exists(flipped_file):
                            os.remove(flipped_file)
                    
                    return True
                else:
                    logger.error("No missnp file found, cannot resolve strand issues")
                    raise
            else:
                raise
    
    except Exception as e:
        logger.error(f"Failed to merge datasets: {e}")
        return False
    
    finally:
        # Clean up temporary merge list
        if os.path.exists(merge_list_file):
            os.remove(merge_list_file)

def update_sample_labels(merged_prefix, datasets, output_prefix):
    """Update sample labels to include population information."""
    logger = logging.getLogger(__name__)
    
    logger.info("Updating sample labels with population information")
    
    # Read original FAM file
    fam_file = f"{merged_prefix}.fam"
    updated_fam_file = f"{output_prefix}.fam"
    
    # Create mapping of sample IDs to populations
    sample_to_pop = {}
    for dataset in datasets:
        pop_label = dataset['label']
        fam_path = f"{dataset['filtered_path']}.fam"
        
        if os.path.exists(fam_path):
            with open(fam_path, 'r') as f:
                for line in f:
                    fields = line.strip().split()
                    if len(fields) >= 2:
                        sample_id = f"{fields[0]}_{fields[1]}"  # FID_IID
                        sample_to_pop[sample_id] = pop_label
    
    # Update FAM file with population labels
    try:
        with open(fam_file, 'r') as f_in, open(updated_fam_file, 'w') as f_out:
            for line in f_in:
                fields = line.strip().split()
                if len(fields) >= 6:
                    sample_id = f"{fields[0]}_{fields[1]}"
                    pop_label = sample_to_pop.get(sample_id, "UNKNOWN")
                    
                    # Update family ID to include population
                    fields[0] = pop_label
                    f_out.write('\t'.join(fields) + '\n')
        
        # Copy other files
        for ext in ['.bed', '.bim']:
            src = f"{merged_prefix}{ext}"
            dst = f"{output_prefix}{ext}"
            if os.path.exists(src):
                subprocess.run(f"cp {src} {dst}", shell=True, check=True)
        
        logger.info("Sample labels updated successfully")
        return True
        
    except Exception as e:
        logger.error(f"Failed to update sample labels: {e}")
        return False

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Merge QC\'d datasets and intersect SNPs'
    )
    parser.add_argument(
        '--config', 
        required=True,
        help='Path to configuration YAML file'
    )
    parser.add_argument(
        '--manifest',
        default='data/interim/qc_manifest.json',
        help='Path to QC manifest JSON file'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting dataset merging")
    
    # Load configuration and manifest
    config = load_config(args.config)
    manifest_data = load_qc_manifest(args.manifest)
    datasets = manifest_data['qc_datasets']
    
    # Create merge directory
    merge_dir = 'data/interim/merged'
    os.makedirs(merge_dir, exist_ok=True)
    
    # Filter to modern datasets only for initial merge
    modern_datasets = [d for d in datasets if d['era'] == 'modern']
    
    if len(modern_datasets) < 2:
        logger.error("Need at least 2 modern datasets to merge")
        return 1
    
    logger.info(f"Found {len(modern_datasets)} modern datasets to merge")
    
    try:
        # Step 1: Find common SNPs
        common_snps_file = intersect_snps(modern_datasets, merge_dir)
        if not common_snps_file:
            return 1
        
        # Step 2: Filter each dataset to common SNPs
        filtered_datasets = filter_datasets_to_common_snps(modern_datasets, common_snps_file, merge_dir)
        if not filtered_datasets:
            return 1
        
        # Step 3: Merge datasets
        merged_prefix = os.path.join(merge_dir, 'merged_raw')
        if not merge_datasets(filtered_datasets, merged_prefix):
            return 1
        
        # Step 4: Update sample labels
        final_prefix = os.path.join(merge_dir, 'merged_modern')
        if not update_sample_labels(merged_prefix, filtered_datasets, final_prefix):
            return 1
        
        # Get final stats
        final_stats = get_dataset_stats(final_prefix)
        
        # Save merge manifest
        merge_manifest = {
            'merged_datasets': filtered_datasets,
            'merged_path': final_prefix,
            'merged_stats': final_stats,
            'common_snps_file': common_snps_file,
            'merge_parameters': {
                'datasets_included': [d['id'] for d in filtered_datasets],
                'era_filter': 'modern'
            }
        }
        
        merge_manifest_path = os.path.join('data/interim', 'merge_manifest.json')
        with open(merge_manifest_path, 'w') as f:
            json.dump(merge_manifest, f, indent=2)
        
        logger.info(f"Merge manifest saved to: {merge_manifest_path}")
        
        # Clean up intermediate files
        for ext in ['.bed', '.bim', '.fam', '.log']:
            temp_file = f"{merged_prefix}{ext}"
            if os.path.exists(temp_file):
                os.remove(temp_file)
        
        # Print summary
        print("\n" + "="*60)
        print("DATASET MERGING SUMMARY")
        print("="*60)
        print(f"Datasets merged: {len(filtered_datasets)}")
        if final_stats:
            print(f"Final dataset: {final_stats['samples']} samples, {final_stats['variants']} variants")
        print(f"Merged dataset: {final_prefix}")
        print("\nDatasets included:")
        for dataset in filtered_datasets:
            print(f"  - {dataset['id']} ({dataset['label']})")
        print("="*60)
        
        logger.info("Dataset merging completed successfully")
        return 0
        
    except Exception as e:
        logger.error(f"Dataset merging failed: {e}")
        return 1

if __name__ == '__main__':
    sys.exit(main())

