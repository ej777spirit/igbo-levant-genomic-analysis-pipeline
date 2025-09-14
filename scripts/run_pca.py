#!/usr/bin/env python3
"""
PCA analysis script for Igbo-Levant ancestry analysis pipeline.

This script performs LD pruning and principal component analysis.
"""

import argparse
import os
import sys
import logging
import yaml
import subprocess
import json
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/run_pca.log'),
            logging.StreamHandler()
        ]
    )
    return logging.getLogger(__name__)

def load_config(config_path):
    """Load configuration from YAML file."""
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def load_merge_manifest(manifest_path):
    """Load merge manifest JSON file."""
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

def perform_ld_pruning(input_prefix, output_prefix, config):
    """Perform LD pruning using PLINK."""
    logger = logging.getLogger(__name__)
    
    prune_params = config['refs']['prune']
    window_kb = prune_params['window_kb']
    step = prune_params['step']
    r2 = prune_params['r2']
    
    logger.info(f"Performing LD pruning (window={window_kb}kb, step={step}, r²={r2})")
    
    # Create output directory
    os.makedirs(os.path.dirname(output_prefix), exist_ok=True)
    
    try:
        # Step 1: Calculate LD and identify SNPs to prune
        cmd_prune = f"""
        plink --bfile {input_prefix} \\
              --indep-pairwise {window_kb} {step} {r2} \\
              --out {output_prefix}_prune
        """
        
        run_command(cmd_prune, "Calculating LD and identifying SNPs to prune")
        
        # Step 2: Extract pruned SNPs
        prune_in_file = f"{output_prefix}_prune.prune.in"
        if not os.path.exists(prune_in_file):
            raise FileNotFoundError(f"Prune file not found: {prune_in_file}")
        
        cmd_extract = f"""
        plink --bfile {input_prefix} \\
              --extract {prune_in_file} \\
              --make-bed \\
              --out {output_prefix}
        """
        
        run_command(cmd_extract, "Extracting LD-pruned SNPs")
        
        # Count pruned SNPs
        with open(prune_in_file, 'r') as f:
            pruned_snps = sum(1 for line in f)
        
        logger.info(f"LD pruning completed: {pruned_snps} SNPs retained")
        
        return True
        
    except Exception as e:
        logger.error(f"LD pruning failed: {e}")
        return False

def run_pca_analysis(input_prefix, output_prefix, config):
    """Run PCA analysis using PLINK."""
    logger = logging.getLogger(__name__)
    
    n_components = config['pca']['n_components']
    
    logger.info(f"Running PCA analysis (n_components={n_components})")
    
    try:
        cmd = f"""
        plink --bfile {input_prefix} \\
              --pca {n_components} \\
              --out {output_prefix}
        """
        
        run_command(cmd, "Running PCA analysis")
        
        # Check output files
        eigenvec_file = f"{output_prefix}.eigenvec"
        eigenval_file = f"{output_prefix}.eigenval"
        
        if not os.path.exists(eigenvec_file) or not os.path.exists(eigenval_file):
            raise FileNotFoundError("PCA output files not found")
        
        logger.info("PCA analysis completed successfully")
        return True
        
    except Exception as e:
        logger.error(f"PCA analysis failed: {e}")
        return False

def load_pca_results(eigenvec_file, eigenval_file):
    """Load PCA results from PLINK output files."""
    logger = logging.getLogger(__name__)
    
    try:
        # Load eigenvectors (sample coordinates)
        eigenvec_df = pd.read_csv(
            eigenvec_file, 
            sep=r'\s+', 
            header=None,
            names=['FID', 'IID'] + [f'PC{i+1}' for i in range(10)]  # Assume max 10 PCs
        )
        
        # Load eigenvalues
        eigenval_df = pd.read_csv(eigenval_file, header=None, names=['eigenvalue'])
        
        # Calculate variance explained
        total_variance = eigenval_df['eigenvalue'].sum()
        eigenval_df['variance_explained'] = eigenval_df['eigenvalue'] / total_variance * 100
        eigenval_df['cumulative_variance'] = eigenval_df['variance_explained'].cumsum()
        
        logger.info(f"Loaded PCA results: {len(eigenvec_df)} samples, {len(eigenval_df)} components")
        
        return eigenvec_df, eigenval_df
        
    except Exception as e:
        logger.error(f"Failed to load PCA results: {e}")
        return None, None

def create_population_mapping(datasets):
    """Create mapping from sample IDs to population labels."""
    sample_to_pop = {}
    
    for dataset in datasets:
        pop_label = dataset['label']
        fam_path = f"{dataset['filtered_path']}.fam"
        
        if os.path.exists(fam_path):
            with open(fam_path, 'r') as f:
                for line in f:
                    fields = line.strip().split()
                    if len(fields) >= 2:
                        fid = fields[0]
                        iid = fields[1]
                        sample_to_pop[f"{fid}_{iid}"] = pop_label
    
    return sample_to_pop

def plot_pca_results(eigenvec_df, eigenval_df, sample_to_pop, output_dir):
    """Create PCA plots."""
    logger = logging.getLogger(__name__)
    
    logger.info("Creating PCA plots")
    
    # Add population labels
    eigenvec_df['sample_id'] = eigenvec_df['FID'] + '_' + eigenvec_df['IID']
    eigenvec_df['population'] = eigenvec_df['sample_id'].map(sample_to_pop).fillna('Unknown')
    
    # Set up plotting style
    plt.style.use('default')
    sns.set_palette("husl")
    
    # Create figure with subplots
    fig, axes = plt.subplots(2, 2, figsize=(15, 12))
    fig.suptitle('Principal Component Analysis Results', fontsize=16, fontweight='bold')
    
    # Plot 1: PC1 vs PC2
    ax1 = axes[0, 0]
    populations = eigenvec_df['population'].unique()
    for pop in populations:
        pop_data = eigenvec_df[eigenvec_df['population'] == pop]
        ax1.scatter(pop_data['PC1'], pop_data['PC2'], label=pop, alpha=0.7, s=50)
    
    ax1.set_xlabel(f'PC1 ({eigenval_df.iloc[0]["variance_explained"]:.1f}%)')
    ax1.set_ylabel(f'PC2 ({eigenval_df.iloc[1]["variance_explained"]:.1f}%)')
    ax1.set_title('PC1 vs PC2')
    ax1.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    ax1.grid(True, alpha=0.3)
    
    # Plot 2: PC1 vs PC3
    ax2 = axes[0, 1]
    for pop in populations:
        pop_data = eigenvec_df[eigenvec_df['population'] == pop]
        ax2.scatter(pop_data['PC1'], pop_data['PC3'], label=pop, alpha=0.7, s=50)
    
    ax2.set_xlabel(f'PC1 ({eigenval_df.iloc[0]["variance_explained"]:.1f}%)')
    ax2.set_ylabel(f'PC3 ({eigenval_df.iloc[2]["variance_explained"]:.1f}%)')
    ax2.set_title('PC1 vs PC3')
    ax2.grid(True, alpha=0.3)
    
    # Plot 3: PC2 vs PC3
    ax3 = axes[1, 0]
    for pop in populations:
        pop_data = eigenvec_df[eigenvec_df['population'] == pop]
        ax3.scatter(pop_data['PC2'], pop_data['PC3'], label=pop, alpha=0.7, s=50)
    
    ax3.set_xlabel(f'PC2 ({eigenval_df.iloc[1]["variance_explained"]:.1f}%)')
    ax3.set_ylabel(f'PC3 ({eigenval_df.iloc[2]["variance_explained"]:.1f}%)')
    ax3.set_title('PC2 vs PC3')
    ax3.grid(True, alpha=0.3)
    
    # Plot 4: Scree plot
    ax4 = axes[1, 1]
    pc_numbers = range(1, len(eigenval_df) + 1)
    ax4.plot(pc_numbers, eigenval_df['variance_explained'], 'bo-', linewidth=2, markersize=8)
    ax4.set_xlabel('Principal Component')
    ax4.set_ylabel('Variance Explained (%)')
    ax4.set_title('Scree Plot')
    ax4.grid(True, alpha=0.3)
    
    # Add variance explained text
    for i, var_exp in enumerate(eigenval_df['variance_explained'][:5]):  # Show first 5 PCs
        ax4.annotate(f'{var_exp:.1f}%', (i+1, var_exp), 
                    textcoords="offset points", xytext=(0,10), ha='center')
    
    plt.tight_layout()
    
    # Save plot
    plot_file = os.path.join(output_dir, 'pca_analysis.png')
    plt.savefig(plot_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    logger.info(f"PCA plot saved to: {plot_file}")
    
    # Create individual PC plots for key comparisons
    create_individual_pc_plots(eigenvec_df, eigenval_df, output_dir)
    
    return plot_file

def create_individual_pc_plots(eigenvec_df, eigenval_df, output_dir):
    """Create individual PC plots for key comparisons."""
    logger = logging.getLogger(__name__)
    
    # PC1 vs PC2 (most important)
    plt.figure(figsize=(10, 8))
    populations = eigenvec_df['population'].unique()
    
    for pop in populations:
        pop_data = eigenvec_df[eigenvec_df['population'] == pop]
        plt.scatter(pop_data['PC1'], pop_data['PC2'], label=pop, alpha=0.7, s=60)
    
    plt.xlabel(f'PC1 ({eigenval_df.iloc[0]["variance_explained"]:.1f}%)')
    plt.ylabel(f'PC2 ({eigenval_df.iloc[1]["variance_explained"]:.1f}%)')
    plt.title('Principal Component Analysis: PC1 vs PC2', fontsize=14, fontweight='bold')
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.grid(True, alpha=0.3)
    
    plot_file = os.path.join(output_dir, 'pca_pc1_vs_pc2.png')
    plt.savefig(plot_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    logger.info(f"PC1 vs PC2 plot saved to: {plot_file}")

def save_pca_summary(eigenvec_df, eigenval_df, output_dir):
    """Save PCA summary statistics."""
    logger = logging.getLogger(__name__)
    
    # Create summary
    summary = {
        'n_samples': len(eigenvec_df),
        'n_components': len(eigenval_df),
        'variance_explained': eigenval_df['variance_explained'].tolist(),
        'cumulative_variance': eigenval_df['cumulative_variance'].tolist(),
        'populations': eigenvec_df['population'].value_counts().to_dict()
    }
    
    # Save summary
    summary_file = os.path.join(output_dir, 'pca_summary.json')
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    # Save detailed results
    eigenvec_file = os.path.join(output_dir, 'pca_coordinates.csv')
    eigenvec_df.to_csv(eigenvec_file, index=False)
    
    eigenval_file = os.path.join(output_dir, 'pca_eigenvalues.csv')
    eigenval_df.to_csv(eigenval_file, index=False)
    
    logger.info(f"PCA summary saved to: {summary_file}")
    logger.info(f"PCA coordinates saved to: {eigenvec_file}")
    logger.info(f"PCA eigenvalues saved to: {eigenval_file}")

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Perform LD pruning and PCA analysis'
    )
    parser.add_argument(
        '--config', 
        required=True,
        help='Path to configuration YAML file'
    )
    parser.add_argument(
        '--manifest',
        default='data/interim/merge_manifest.json',
        help='Path to merge manifest JSON file'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting PCA analysis")
    
    # Load configuration and manifest
    config = load_config(args.config)
    manifest_data = load_merge_manifest(args.manifest)
    
    merged_path = manifest_data['merged_path']
    datasets = manifest_data['merged_datasets']
    
    # Create PCA output directory
    pca_dir = 'results/pca'
    os.makedirs(pca_dir, exist_ok=True)
    
    try:
        # Step 1: LD pruning
        pruned_prefix = os.path.join(pca_dir, 'merged_pruned')
        if not perform_ld_pruning(merged_path, pruned_prefix, config):
            return 1
        
        # Step 2: PCA analysis
        pca_prefix = os.path.join(pca_dir, 'pca_results')
        if not run_pca_analysis(pruned_prefix, pca_prefix, config):
            return 1
        
        # Step 3: Load and process results
        eigenvec_file = f"{pca_prefix}.eigenvec"
        eigenval_file = f"{pca_prefix}.eigenval"
        
        eigenvec_df, eigenval_df = load_pca_results(eigenvec_file, eigenval_file)
        if eigenvec_df is None or eigenval_df is None:
            return 1
        
        # Step 4: Create population mapping
        sample_to_pop = create_population_mapping(datasets)
        
        # Step 5: Create plots
        plot_file = plot_pca_results(eigenvec_df, eigenval_df, sample_to_pop, pca_dir)
        
        # Step 6: Save summary
        save_pca_summary(eigenvec_df, eigenval_df, pca_dir)
        
        # Print summary
        print("\n" + "="*60)
        print("PCA ANALYSIS SUMMARY")
        print("="*60)
        print(f"Samples analyzed: {len(eigenvec_df)}")
        print(f"Principal components: {len(eigenval_df)}")
        print(f"Variance explained by PC1: {eigenval_df.iloc[0]['variance_explained']:.1f}%")
        print(f"Variance explained by PC2: {eigenval_df.iloc[1]['variance_explained']:.1f}%")
        print(f"Cumulative variance (PC1-PC3): {eigenval_df.iloc[2]['cumulative_variance']:.1f}%")
        print("\nPopulation distribution:")
        pop_counts = eigenvec_df['population'].value_counts()
        for pop, count in pop_counts.items():
            print(f"  {pop}: {count} samples")
        print(f"\nResults saved to: {pca_dir}")
        print("="*60)
        
        logger.info("PCA analysis completed successfully")
        return 0
        
    except Exception as e:
        logger.error(f"PCA analysis failed: {e}")
        return 1

if __name__ == '__main__':
    sys.exit(main())

