#!/usr/bin/env python3
"""
ADMIXTURE analysis script for Igbo-Levant ancestry analysis pipeline.

This script runs ADMIXTURE analysis with cross-validation for K=2 to K=10.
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
import numpy as np
from pathlib import Path
import glob

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/run_admixture.log'),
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

def run_command(cmd, description="", cwd=None):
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
            text=True,
            cwd=cwd
        )
        if result.stdout:
            logger.debug(f"STDOUT: {result.stdout}")
        return result
    except subprocess.CalledProcessError as e:
        logger.error(f"Command failed: {cmd}")
        logger.error(f"Error: {e.stderr}")
        raise

def prepare_admixture_input(input_prefix, output_dir):
    """Prepare input files for ADMIXTURE (needs .bed file in working directory)."""
    logger = logging.getLogger(__name__)
    
    logger.info("Preparing ADMIXTURE input files")
    
    # ADMIXTURE requires the .bed file to be in the working directory
    # and uses only the basename
    input_bed = f"{input_prefix}.bed"
    input_bim = f"{input_prefix}.bim"
    input_fam = f"{input_prefix}.fam"
    
    output_basename = "admixture_input"
    output_bed = os.path.join(output_dir, f"{output_basename}.bed")
    output_bim = os.path.join(output_dir, f"{output_basename}.bim")
    output_fam = os.path.join(output_dir, f"{output_basename}.fam")
    
    try:
        # Copy files to output directory
        for src, dst in [(input_bed, output_bed), (input_bim, output_bim), (input_fam, output_fam)]:
            if os.path.exists(src):
                subprocess.run(f"cp {src} {dst}", shell=True, check=True)
            else:
                raise FileNotFoundError(f"Input file not found: {src}")
        
        logger.info(f"ADMIXTURE input files prepared: {output_basename}")
        return output_basename
        
    except Exception as e:
        logger.error(f"Failed to prepare ADMIXTURE input: {e}")
        return None

def run_admixture_k(bed_file, k, output_dir, config, seed=None):
    """Run ADMIXTURE for a specific K value."""
    logger = logging.getLogger(__name__)
    
    admixture_config = config['admixture']
    cv_enabled = admixture_config.get('cv', True)
    
    logger.info(f"Running ADMIXTURE for K={k}")
    
    # Prepare command
    cmd_parts = ["admixture"]
    
    if cv_enabled:
        cv_folds = admixture_config.get('cv_folds', 10)
        cmd_parts.append(f"--cv={cv_folds}")
    
    if seed is not None:
        cmd_parts.append(f"-s {seed}")
    
    cmd_parts.extend([bed_file, str(k)])
    cmd = " ".join(cmd_parts)
    
    try:
        result = run_command(cmd, f"ADMIXTURE K={k}", cwd=output_dir)
        
        # Parse CV error from output
        cv_error = None
        if cv_enabled and result.stderr:
            for line in result.stderr.split('\n'):
                if 'CV error' in line:
                    try:
                        cv_error = float(line.split(':')[-1].strip())
                        break
                    except:
                        pass
        
        logger.info(f"ADMIXTURE K={k} completed" + (f" (CV error: {cv_error})" if cv_error else ""))
        return cv_error
        
    except Exception as e:
        logger.error(f"ADMIXTURE K={k} failed: {e}")
        return None

def run_admixture_analysis(input_basename, output_dir, config):
    """Run ADMIXTURE analysis for multiple K values."""
    logger = logging.getLogger(__name__)
    
    admixture_config = config['admixture']
    k_min = admixture_config['k_min']
    k_max = admixture_config['k_max']
    rng_reps = admixture_config.get('rng_reps', 1)
    seed = config['project']['seed']
    
    logger.info(f"Running ADMIXTURE analysis for K={k_min} to K={k_max}")
    
    bed_file = f"{input_basename}.bed"
    cv_results = {}
    
    for k in range(k_min, k_max + 1):
        cv_errors = []
        
        for rep in range(rng_reps):
            rep_seed = seed + rep if seed else None
            cv_error = run_admixture_k(bed_file, k, output_dir, config, rep_seed)
            
            if cv_error is not None:
                cv_errors.append(cv_error)
                
                # Rename output files to include rep number if multiple reps
                if rng_reps > 1:
                    q_file = os.path.join(output_dir, f"{input_basename}.{k}.Q")
                    p_file = os.path.join(output_dir, f"{input_basename}.{k}.P")
                    
                    if os.path.exists(q_file):
                        new_q_file = os.path.join(output_dir, f"{input_basename}.{k}.rep{rep+1}.Q")
                        os.rename(q_file, new_q_file)
                    
                    if os.path.exists(p_file):
                        new_p_file = os.path.join(output_dir, f"{input_basename}.{k}.rep{rep+1}.P")
                        os.rename(p_file, new_p_file)
        
        if cv_errors:
            cv_results[k] = {
                'mean_cv_error': np.mean(cv_errors),
                'std_cv_error': np.std(cv_errors) if len(cv_errors) > 1 else 0,
                'cv_errors': cv_errors,
                'n_reps': len(cv_errors)
            }
            logger.info(f"K={k}: Mean CV error = {cv_results[k]['mean_cv_error']:.6f}")
    
    return cv_results

def find_optimal_k(cv_results):
    """Find optimal K based on cross-validation results."""
    logger = logging.getLogger(__name__)
    
    if not cv_results:
        logger.warning("No CV results available")
        return None
    
    # Find K with minimum mean CV error
    min_cv_error = float('inf')
    optimal_k = None
    
    for k, results in cv_results.items():
        mean_cv = results['mean_cv_error']
        if mean_cv < min_cv_error:
            min_cv_error = mean_cv
            optimal_k = k
    
    logger.info(f"Optimal K based on CV: K={optimal_k} (CV error: {min_cv_error:.6f})")
    return optimal_k

def load_admixture_results(output_dir, input_basename, k):
    """Load ADMIXTURE Q and P matrices for a specific K."""
    logger = logging.getLogger(__name__)
    
    # Look for Q file (ancestry proportions)
    q_files = glob.glob(os.path.join(output_dir, f"{input_basename}.{k}.*.Q"))
    if not q_files:
        q_files = glob.glob(os.path.join(output_dir, f"{input_basename}.{k}.Q"))
    
    if not q_files:
        logger.error(f"No Q file found for K={k}")
        return None, None
    
    # Use the first Q file (or the only one if no replicates)
    q_file = q_files[0]
    
    try:
        # Load Q matrix (sample ancestry proportions)
        q_matrix = pd.read_csv(q_file, sep=r'\s+', header=None)
        q_matrix.columns = [f'Ancestry_{i+1}' for i in range(q_matrix.shape[1])]
        
        # Load corresponding P file if it exists
        p_file = q_file.replace('.Q', '.P')
        p_matrix = None
        if os.path.exists(p_file):
            p_matrix = pd.read_csv(p_file, sep=r'\s+', header=None)
        
        logger.info(f"Loaded ADMIXTURE results for K={k}: {q_matrix.shape[0]} samples, {q_matrix.shape[1]} ancestries")
        return q_matrix, p_matrix
        
    except Exception as e:
        logger.error(f"Failed to load ADMIXTURE results for K={k}: {e}")
        return None, None

def load_sample_info(fam_file, datasets):
    """Load sample information and population labels."""
    logger = logging.getLogger(__name__)
    
    # Create population mapping
    sample_to_pop = {}
    for dataset in datasets:
        pop_label = dataset['label']
        dataset_fam = f"{dataset['filtered_path']}.fam"
        
        if os.path.exists(dataset_fam):
            with open(dataset_fam, 'r') as f:
                for line in f:
                    fields = line.strip().split()
                    if len(fields) >= 2:
                        fid = fields[0]
                        iid = fields[1]
                        sample_to_pop[f"{fid}_{iid}"] = pop_label
    
    # Load FAM file
    sample_info = []
    with open(fam_file, 'r') as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 2:
                fid = fields[0]
                iid = fields[1]
                sample_id = f"{fid}_{iid}"
                population = sample_to_pop.get(sample_id, fid)  # Use FID as population if not found
                
                sample_info.append({
                    'FID': fid,
                    'IID': iid,
                    'sample_id': sample_id,
                    'population': population
                })
    
    return pd.DataFrame(sample_info)

def plot_cv_results(cv_results, output_dir):
    """Plot cross-validation results."""
    logger = logging.getLogger(__name__)
    
    logger.info("Creating cross-validation plot")
    
    if not cv_results:
        logger.warning("No CV results to plot")
        return None
    
    # Prepare data for plotting
    k_values = sorted(cv_results.keys())
    mean_cv_errors = [cv_results[k]['mean_cv_error'] for k in k_values]
    std_cv_errors = [cv_results[k]['std_cv_error'] for k in k_values]
    
    # Create plot
    plt.figure(figsize=(10, 6))
    plt.errorbar(k_values, mean_cv_errors, yerr=std_cv_errors, 
                marker='o', linewidth=2, markersize=8, capsize=5)
    
    plt.xlabel('Number of Ancestral Populations (K)')
    plt.ylabel('Cross-Validation Error')
    plt.title('ADMIXTURE Cross-Validation Results')
    plt.grid(True, alpha=0.3)
    
    # Mark optimal K
    optimal_k = min(cv_results.keys(), key=lambda k: cv_results[k]['mean_cv_error'])
    optimal_cv = cv_results[optimal_k]['mean_cv_error']
    plt.axvline(x=optimal_k, color='red', linestyle='--', alpha=0.7)
    plt.annotate(f'Optimal K={optimal_k}', 
                xy=(optimal_k, optimal_cv), 
                xytext=(optimal_k + 0.5, optimal_cv + 0.001),
                arrowprops=dict(arrowstyle='->', color='red'))
    
    plt.tight_layout()
    
    # Save plot
    plot_file = os.path.join(output_dir, 'admixture_cv_plot.png')
    plt.savefig(plot_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    logger.info(f"CV plot saved to: {plot_file}")
    return plot_file

def plot_admixture_barplot(q_matrix, sample_info, k, output_dir):
    """Create ADMIXTURE barplot for a specific K."""
    logger = logging.getLogger(__name__)
    
    logger.info(f"Creating ADMIXTURE barplot for K={k}")
    
    # Combine Q matrix with sample info
    plot_data = pd.concat([sample_info.reset_index(drop=True), q_matrix.reset_index(drop=True)], axis=1)
    
    # Sort by population and then by ancestry proportions
    plot_data = plot_data.sort_values(['population', 'Ancestry_1'], ascending=[True, False])
    
    # Create figure
    fig, ax = plt.subplots(figsize=(max(12, len(plot_data) * 0.1), 6))
    
    # Create stacked bar plot
    bottom = np.zeros(len(plot_data))
    colors = plt.cm.Set3(np.linspace(0, 1, k))
    
    for i in range(k):
        ancestry_col = f'Ancestry_{i+1}'
        ax.bar(range(len(plot_data)), plot_data[ancestry_col], 
               bottom=bottom, color=colors[i], label=f'Ancestry {i+1}', width=1.0)
        bottom += plot_data[ancestry_col]
    
    # Customize plot
    ax.set_xlabel('Individuals')
    ax.set_ylabel('Ancestry Proportion')
    ax.set_title(f'ADMIXTURE Analysis (K={k})')
    ax.set_ylim(0, 1)
    
    # Add population labels
    populations = plot_data['population'].unique()
    pop_positions = []
    pop_labels = []
    
    for pop in populations:
        pop_indices = plot_data[plot_data['population'] == pop].index
        if len(pop_indices) > 0:
            pop_center = (pop_indices[0] + pop_indices[-1]) / 2
            pop_positions.append(pop_center)
            pop_labels.append(pop)
    
    # Add vertical lines between populations
    current_pos = 0
    for pop in populations:
        pop_count = len(plot_data[plot_data['population'] == pop])
        if current_pos > 0:
            ax.axvline(x=current_pos - 0.5, color='black', linewidth=0.5)
        current_pos += pop_count
    
    # Set x-axis labels
    ax.set_xticks(pop_positions)
    ax.set_xticklabels(pop_labels, rotation=45, ha='right')
    
    # Add legend
    ax.legend(bbox_to_anchor=(1.05, 1), loc='upper left')
    
    plt.tight_layout()
    
    # Save plot
    plot_file = os.path.join(output_dir, f'admixture_barplot_K{k}.png')
    plt.savefig(plot_file, dpi=300, bbox_inches='tight')
    plt.close()
    
    logger.info(f"ADMIXTURE barplot for K={k} saved to: {plot_file}")
    return plot_file

def save_admixture_summary(cv_results, optimal_k, output_dir):
    """Save ADMIXTURE analysis summary."""
    logger = logging.getLogger(__name__)
    
    summary = {
        'optimal_k': optimal_k,
        'cv_results': cv_results,
        'analysis_parameters': {
            'k_range': f"{min(cv_results.keys())}-{max(cv_results.keys())}",
            'cv_enabled': True,
            'n_replicates': cv_results[list(cv_results.keys())[0]]['n_reps'] if cv_results else 0
        }
    }
    
    # Save summary
    summary_file = os.path.join(output_dir, 'admixture_summary.json')
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    logger.info(f"ADMIXTURE summary saved to: {summary_file}")

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Run ADMIXTURE analysis with cross-validation'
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
    parser.add_argument(
        '--input',
        help='Path to input PLINK files (overrides manifest)'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting ADMIXTURE analysis")
    
    # Load configuration
    config = load_config(args.config)
    
    # Determine input files
    if args.input:
        input_prefix = args.input
        datasets = []
    else:
        manifest_data = load_merge_manifest(args.manifest)
        input_prefix = manifest_data['merged_path']
        datasets = manifest_data['merged_datasets']
    
    # Create ADMIXTURE output directory
    admixture_dir = 'results/admixture'
    os.makedirs(admixture_dir, exist_ok=True)
    
    try:
        # Step 1: Prepare ADMIXTURE input
        input_basename = prepare_admixture_input(input_prefix, admixture_dir)
        if not input_basename:
            return 1
        
        # Step 2: Run ADMIXTURE analysis
        cv_results = run_admixture_analysis(input_basename, admixture_dir, config)
        if not cv_results:
            logger.error("ADMIXTURE analysis failed")
            return 1
        
        # Step 3: Find optimal K
        optimal_k = find_optimal_k(cv_results)
        
        # Step 4: Create plots
        cv_plot = plot_cv_results(cv_results, admixture_dir)
        
        # Step 5: Create barplots for key K values
        fam_file = os.path.join(admixture_dir, f"{input_basename}.fam")
        sample_info = load_sample_info(fam_file, datasets)
        
        barplot_files = []
        for k in [optimal_k, 2, 3] if optimal_k else [2, 3]:  # Plot optimal K and K=2,3
            if k and k in cv_results:
                q_matrix, _ = load_admixture_results(admixture_dir, input_basename, k)
                if q_matrix is not None:
                    barplot_file = plot_admixture_barplot(q_matrix, sample_info, k, admixture_dir)
                    barplot_files.append(barplot_file)
        
        # Step 6: Save summary
        save_admixture_summary(cv_results, optimal_k, admixture_dir)
        
        # Print summary
        print("\n" + "="*60)
        print("ADMIXTURE ANALYSIS SUMMARY")
        print("="*60)
        print(f"K range analyzed: {min(cv_results.keys())}-{max(cv_results.keys())}")
        if optimal_k:
            print(f"Optimal K: {optimal_k}")
            print(f"Optimal CV error: {cv_results[optimal_k]['mean_cv_error']:.6f}")
        
        print("\nCross-validation results:")
        for k in sorted(cv_results.keys()):
            results = cv_results[k]
            print(f"  K={k}: CV error = {results['mean_cv_error']:.6f} ± {results['std_cv_error']:.6f}")
        
        print(f"\nResults saved to: {admixture_dir}")
        print("="*60)
        
        logger.info("ADMIXTURE analysis completed successfully")
        return 0
        
    except Exception as e:
        logger.error(f"ADMIXTURE analysis failed: {e}")
        return 1

if __name__ == '__main__':
    sys.exit(main())

