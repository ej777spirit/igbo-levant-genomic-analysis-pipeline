#!/usr/bin/env python3
"""
Quality control script for Igbo-Levant ancestry analysis pipeline.

This script performs QC filtering on normalized datasets.
"""

import argparse
import os
import sys
import logging
import yaml
import subprocess
import json
from pathlib import Path

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/qc_data.log'),
            logging.StreamHandler()
        ]
    )
    return logging.getLogger(__name__)

def load_config(config_path):
    """Load configuration from YAML file."""
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def load_normalized_manifest(manifest_path):
    """Load normalized manifest JSON file."""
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

def perform_basic_qc(input_prefix, output_prefix, config):
    """Perform basic QC filtering."""
    logger = logging.getLogger(__name__)
    
    qc_params = config['refs']
    
    logger.info(f"Performing basic QC on: {input_prefix}")
    
    # Get initial stats
    initial_stats = get_dataset_stats(input_prefix)
    if initial_stats:
        logger.info(f"Initial: {initial_stats['samples']} samples, {initial_stats['variants']} variants")
    
    # Create output directory
    os.makedirs(os.path.dirname(output_prefix), exist_ok=True)
    
    # Basic QC filtering
    cmd = f"""
    plink --bfile {input_prefix} \\
          --mind {qc_params['mind']} \\
          --geno {qc_params['geno']} \\
          --maf {qc_params['maf']} \\
          --hwe {qc_params['hwe']} \\
          --autosome \\
          --make-bed \\
          --out {output_prefix}
    """
    
    try:
        run_command(cmd, "Basic QC filtering")
        
        # Get final stats
        final_stats = get_dataset_stats(output_prefix)
        if final_stats:
            logger.info(f"After QC: {final_stats['samples']} samples, {final_stats['variants']} variants")
            
            if initial_stats:
                samples_removed = initial_stats['samples'] - final_stats['samples']
                variants_removed = initial_stats['variants'] - final_stats['variants']
                logger.info(f"Removed: {samples_removed} samples, {variants_removed} variants")
        
        return True
        
    except Exception as e:
        logger.error(f"Basic QC failed: {e}")
        return False

def check_sex_concordance(input_prefix, output_prefix, config):
    """Check sex concordance if enabled."""
    logger = logging.getLogger(__name__)
    
    if not config['refs'].get('sexcheck', False):
        logger.info("Sex check disabled, skipping")
        return True
    
    logger.info("Performing sex concordance check")
    
    try:
        # Run sex check
        cmd = f"""
        plink --bfile {input_prefix} \\
              --check-sex \\
              --out {output_prefix}_sexcheck
        """
        
        run_command(cmd, "Sex concordance check")
        
        # Parse results
        sexcheck_file = f"{output_prefix}_sexcheck.sexcheck"
        if os.path.exists(sexcheck_file):
            problems = []
            with open(sexcheck_file, 'r') as f:
                header = f.readline()  # Skip header
                for line in f:
                    fields = line.strip().split()
                    if len(fields) >= 5 and fields[4] == 'PROBLEM':
                        problems.append(fields[0] + "_" + fields[1])  # FID_IID
            
            if problems:
                logger.warning(f"Found {len(problems)} samples with sex discordance")
                logger.info("Consider removing these samples in downstream analysis")
                
                # Save problem samples list
                problem_file = f"{output_prefix}_sex_problems.txt"
                with open(problem_file, 'w') as f:
                    for sample in problems:
                        f.write(f"{sample}\n")
                logger.info(f"Problem samples saved to: {problem_file}")
            else:
                logger.info("No sex discordance found")
        
        return True
        
    except Exception as e:
        logger.error(f"Sex check failed: {e}")
        return False

def check_relatedness(input_prefix, output_prefix, config):
    """Check for related individuals using KING."""
    logger = logging.getLogger(__name__)
    
    logger.info("Checking for related individuals")
    
    try:
        # Run KING for relatedness
        cmd = f"""
        king -b {input_prefix}.bed \\
             --kinship \\
             --prefix {output_prefix}_king
        """
        
        run_command(cmd, "KING relatedness check")
        
        # Parse KING output
        king_file = f"{output_prefix}_king.kin0"
        if os.path.exists(king_file):
            related_pairs = []
            with open(king_file, 'r') as f:
                header = f.readline()  # Skip header
                for line in f:
                    fields = line.strip().split()
                    if len(fields) >= 8:
                        kinship = float(fields[7])
                        if kinship > 0.0884:  # 2nd degree relatives or closer
                            related_pairs.append({
                                'id1': f"{fields[0]}_{fields[1]}",
                                'id2': f"{fields[2]}_{fields[3]}",
                                'kinship': kinship
                            })
            
            if related_pairs:
                logger.warning(f"Found {len(related_pairs)} related pairs (kinship > 0.0884)")
                
                # Save related pairs
                related_file = f"{output_prefix}_related_pairs.json"
                with open(related_file, 'w') as f:
                    json.dump(related_pairs, f, indent=2)
                logger.info(f"Related pairs saved to: {related_file}")
                
                # Create removal list (remove one from each pair)
                to_remove = set()
                for pair in related_pairs:
                    # Simple strategy: remove the second individual in each pair
                    to_remove.add(pair['id2'])
                
                if to_remove:
                    removal_file = f"{output_prefix}_remove_related.txt"
                    with open(removal_file, 'w') as f:
                        for sample in to_remove:
                            fid, iid = sample.split('_', 1)
                            f.write(f"{fid}\t{iid}\n")
                    logger.info(f"Samples to remove saved to: {removal_file}")
                    logger.info(f"Will remove {len(to_remove)} related individuals")
            else:
                logger.info("No closely related individuals found")
        
        return True
        
    except Exception as e:
        logger.warning(f"KING relatedness check failed (this is optional): {e}")
        return True  # Don't fail the pipeline if KING is not available

def remove_related_individuals(input_prefix, output_prefix, removal_file):
    """Remove related individuals from dataset."""
    logger = logging.getLogger(__name__)
    
    if not os.path.exists(removal_file):
        logger.info("No related individuals to remove")
        # Just copy the files
        for ext in ['.bed', '.bim', '.fam']:
            src = f"{input_prefix}{ext}"
            dst = f"{output_prefix}{ext}"
            if os.path.exists(src):
                subprocess.run(f"cp {src} {dst}", shell=True, check=True)
        return True
    
    logger.info(f"Removing related individuals using: {removal_file}")
    
    try:
        cmd = f"""
        plink --bfile {input_prefix} \\
              --remove {removal_file} \\
              --make-bed \\
              --out {output_prefix}
        """
        
        run_command(cmd, "Removing related individuals")
        return True
        
    except Exception as e:
        logger.error(f"Failed to remove related individuals: {e}")
        return False

def qc_dataset(dataset, config, qc_dir):
    """Perform QC on a single dataset."""
    logger = logging.getLogger(__name__)
    
    dataset_id = dataset['id']
    input_prefix = dataset['normalized_path']
    
    logger.info(f"Performing QC on dataset: {dataset_id}")
    
    # Skip if input doesn't exist
    if not os.path.exists(f"{input_prefix}.bed"):
        logger.warning(f"Skipping {dataset_id}: normalized data not found")
        return None
    
    # Define output paths
    qc_prefix = os.path.join(qc_dir, f"{dataset_id}_qc")
    temp_prefix = os.path.join(qc_dir, f"{dataset_id}_temp")
    
    try:
        # Step 1: Basic QC
        if not perform_basic_qc(input_prefix, temp_prefix, config):
            return None
        
        # Step 2: Sex check (optional)
        if not check_sex_concordance(temp_prefix, temp_prefix, config):
            logger.warning("Sex check failed, continuing anyway")
        
        # Step 3: Relatedness check
        if not check_relatedness(temp_prefix, temp_prefix, config):
            logger.warning("Relatedness check failed, continuing anyway")
        
        # Step 4: Remove related individuals
        removal_file = f"{temp_prefix}_remove_related.txt"
        if not remove_related_individuals(temp_prefix, qc_prefix, removal_file):
            return None
        
        # Get final stats
        final_stats = get_dataset_stats(qc_prefix)
        
        # Clean up temp files
        for ext in ['.bed', '.bim', '.fam', '.log', '.nosex']:
            temp_file = f"{temp_prefix}{ext}"
            if os.path.exists(temp_file):
                os.remove(temp_file)
        
        logger.info(f"Successfully completed QC for dataset: {dataset_id}")
        
        # Return QC'd dataset info
        qc_dataset = dataset.copy()
        qc_dataset['qc_path'] = qc_prefix
        qc_dataset['qc_stats'] = final_stats
        
        return qc_dataset
        
    except Exception as e:
        logger.error(f"QC failed for dataset {dataset_id}: {e}")
        return None

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Perform quality control on normalized datasets'
    )
    parser.add_argument(
        '--config', 
        required=True,
        help='Path to configuration YAML file'
    )
    parser.add_argument(
        '--manifest',
        default='data/interim/normalized_manifest.json',
        help='Path to normalized manifest JSON file'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting quality control")
    
    # Load configuration and manifest
    config = load_config(args.config)
    manifest_data = load_normalized_manifest(args.manifest)
    datasets = manifest_data['normalized_datasets']
    
    # Create QC directory
    qc_dir = 'data/interim/qc'
    os.makedirs(qc_dir, exist_ok=True)
    
    # QC each dataset
    qc_datasets = []
    failed_datasets = []
    
    for dataset in datasets:
        result = qc_dataset(dataset, config, qc_dir)
        if result:
            qc_datasets.append(result)
        else:
            failed_datasets.append(dataset['id'])
    
    # Save QC manifest
    qc_manifest_path = os.path.join('data/interim', 'qc_manifest.json')
    with open(qc_manifest_path, 'w') as f:
        json.dump({
            'qc_datasets': qc_datasets,
            'failed_datasets': failed_datasets,
            'qc_parameters': config['refs']
        }, f, indent=2)
    
    logger.info(f"QC manifest saved to: {qc_manifest_path}")
    
    # Print summary
    print("\n" + "="*60)
    print("QUALITY CONTROL SUMMARY")
    print("="*60)
    print(f"Total datasets: {len(datasets)}")
    print(f"Successfully QC'd: {len(qc_datasets)}")
    print(f"Failed: {len(failed_datasets)}")
    if failed_datasets:
        print(f"Failed datasets: {', '.join(failed_datasets)}")
    
    # Print QC stats
    if qc_datasets:
        print("\nQC Statistics:")
        for dataset in qc_datasets:
            if 'qc_stats' in dataset and dataset['qc_stats']:
                stats = dataset['qc_stats']
                print(f"  {dataset['id']}: {stats['samples']} samples, {stats['variants']} variants")
    
    print("="*60)
    
    if failed_datasets:
        logger.warning(f"Some datasets failed QC: {failed_datasets}")
        return 1
    
    logger.info("Quality control completed successfully")
    return 0

if __name__ == '__main__':
    sys.exit(main())

