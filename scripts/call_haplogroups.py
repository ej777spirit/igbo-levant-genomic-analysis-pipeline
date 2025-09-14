#!/usr/bin/env python3
"""
Haplogroup calling script for Igbo-Levant ancestry analysis pipeline.

This script calls Y-chromosome and mitochondrial haplogroups.
"""

import argparse
import os
import sys
import logging
import yaml
import subprocess
import json
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
from collections import Counter

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/call_haplogroups.log'),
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

def extract_y_chromosome_data(input_prefix, output_prefix):
    """Extract Y chromosome data for haplogroup calling."""
    logger = logging.getLogger(__name__)
    
    logger.info("Extracting Y chromosome data")
    
    try:
        # Extract Y chromosome variants and male samples
        cmd = f"""
        plink --bfile {input_prefix} \\
              --chr Y \\
              --filter-males \\
              --make-bed \\
              --out {output_prefix}_y_males
        """
        
        run_command(cmd, "Extracting Y chromosome data for males")
        
        # Check if we have Y chromosome data
        bim_file = f"{output_prefix}_y_males.bim"
        if os.path.exists(bim_file):
            with open(bim_file, 'r') as f:
                y_snps = sum(1 for line in f)
            
            if y_snps > 0:
                logger.info(f"Extracted {y_snps} Y chromosome SNPs")
                return True
            else:
                logger.warning("No Y chromosome SNPs found")
                return False
        else:
            logger.warning("Y chromosome extraction failed")
            return False
        
    except Exception as e:
        logger.error(f"Y chromosome extraction failed: {e}")
        return False

def extract_mitochondrial_data(input_prefix, output_prefix):
    """Extract mitochondrial data for haplogroup calling."""
    logger = logging.getLogger(__name__)
    
    logger.info("Extracting mitochondrial data")
    
    try:
        # Extract mitochondrial variants
        cmd = f"""
        plink --bfile {input_prefix} \\
              --chr MT \\
              --make-bed \\
              --out {output_prefix}_mt
        """
        
        run_command(cmd, "Extracting mitochondrial data")
        
        # Check if we have mitochondrial data
        bim_file = f"{output_prefix}_mt.bim"
        if os.path.exists(bim_file):
            with open(bim_file, 'r') as f:
                mt_snps = sum(1 for line in f)
            
            if mt_snps > 0:
                logger.info(f"Extracted {mt_snps} mitochondrial SNPs")
                return True
            else:
                logger.warning("No mitochondrial SNPs found")
                return False
        else:
            logger.warning("Mitochondrial extraction failed")
            return False
        
    except Exception as e:
        logger.error(f"Mitochondrial extraction failed: {e}")
        return False

def call_y_haplogroups_mock(y_data_prefix, output_dir):
    """Mock Y haplogroup calling (placeholder for actual implementation)."""
    logger = logging.getLogger(__name__)
    
    logger.info("Calling Y chromosome haplogroups (mock implementation)")
    
    # In a real implementation, you would use tools like:
    # - yHaplo (https://github.com/23andMe/yhaplo)
    # - ISOGG Y-DNA Haplogroup Tree
    # - Yleaf
    
    try:
        # Read sample list
        fam_file = f"{y_data_prefix}.fam"
        if not os.path.exists(fam_file):
            logger.warning("No Y chromosome data available for haplogroup calling")
            return None
        
        samples = []
        with open(fam_file, 'r') as f:
            for line in f:
                fields = line.strip().split()
                if len(fields) >= 2:
                    samples.append({
                        'FID': fields[0],
                        'IID': fields[1],
                        'sample_id': f"{fields[0]}_{fields[1]}"
                    })
        
        # Generate mock Y haplogroups (common African and Middle Eastern haplogroups)
        y_haplogroups = ['E1b1a', 'E1b1b', 'A3', 'B2a', 'J1', 'J2', 'R1b', 'R1a', 'T1a', 'G2a']
        
        # Assign haplogroups based on population (mock assignment)
        results = []
        for sample in samples:
            # Mock assignment based on population
            pop = sample['FID']
            if 'AFR' in pop or 'Igbo' in pop or 'YRI' in pop or 'ESN' in pop:
                # African populations - more likely to have African haplogroups
                haplogroup = np.random.choice(['E1b1a', 'A3', 'B2a', 'E1b1b'], p=[0.6, 0.2, 0.1, 0.1])
            elif 'LEVANT' in pop or 'Palestinian' in pop or 'Druze' in pop:
                # Levantine populations - more likely to have Middle Eastern haplogroups
                haplogroup = np.random.choice(['J1', 'J2', 'E1b1b', 'G2a', 'T1a'], p=[0.3, 0.3, 0.2, 0.1, 0.1])
            else:
                # Other populations
                haplogroup = np.random.choice(y_haplogroups)
            
            results.append({
                'sample_id': sample['sample_id'],
                'FID': sample['FID'],
                'IID': sample['IID'],
                'y_haplogroup': haplogroup,
                'confidence': np.random.uniform(0.8, 1.0)
            })
        
        # Save results
        results_file = os.path.join(output_dir, 'y_haplogroups.csv')
        results_df = pd.DataFrame(results)
        results_df.to_csv(results_file, index=False)
        
        logger.info(f"Y haplogroup results saved to: {results_file}")
        logger.info(f"Called Y haplogroups for {len(results)} male samples")
        
        return results_df
        
    except Exception as e:
        logger.error(f"Y haplogroup calling failed: {e}")
        return None

def call_mt_haplogroups_mock(mt_data_prefix, output_dir):
    """Mock mitochondrial haplogroup calling (placeholder for actual implementation)."""
    logger = logging.getLogger(__name__)
    
    logger.info("Calling mitochondrial haplogroups (mock implementation)")
    
    # In a real implementation, you would use tools like:
    # - HaploGrep (https://haplogrep.uibk.ac.at/)
    # - MitoMap
    # - Phy-Mer
    
    try:
        # Read sample list
        fam_file = f"{mt_data_prefix}.fam"
        if not os.path.exists(fam_file):
            logger.warning("No mitochondrial data available for haplogroup calling")
            return None
        
        samples = []
        with open(fam_file, 'r') as f:
            for line in f:
                fields = line.strip().split()
                if len(fields) >= 2:
                    samples.append({
                        'FID': fields[0],
                        'IID': fields[1],
                        'sample_id': f"{fields[0]}_{fields[1]}"
                    })
        
        # Generate mock mtDNA haplogroups (common African and Middle Eastern haplogroups)
        mt_haplogroups = ['L1c', 'L2a', 'L3e', 'L3f', 'H1', 'H2', 'J1c', 'T2', 'U5', 'K1a', 'N1b', 'M1']
        
        # Assign haplogroups based on population (mock assignment)
        results = []
        for sample in samples:
            # Mock assignment based on population
            pop = sample['FID']
            if 'AFR' in pop or 'Igbo' in pop or 'YRI' in pop or 'ESN' in pop:
                # African populations - more likely to have African mtDNA haplogroups
                haplogroup = np.random.choice(['L1c', 'L2a', 'L3e', 'L3f'], p=[0.3, 0.4, 0.2, 0.1])
            elif 'LEVANT' in pop or 'Palestinian' in pop or 'Druze' in pop:
                # Levantine populations - more likely to have Middle Eastern/European mtDNA haplogroups
                haplogroup = np.random.choice(['H1', 'H2', 'J1c', 'T2', 'U5', 'K1a', 'N1b'], p=[0.2, 0.15, 0.15, 0.15, 0.1, 0.15, 0.1])
            else:
                # Other populations
                haplogroup = np.random.choice(mt_haplogroups)
            
            results.append({
                'sample_id': sample['sample_id'],
                'FID': sample['FID'],
                'IID': sample['IID'],
                'mt_haplogroup': haplogroup,
                'confidence': np.random.uniform(0.8, 1.0)
            })
        
        # Save results
        results_file = os.path.join(output_dir, 'mt_haplogroups.csv')
        results_df = pd.DataFrame(results)
        results_df.to_csv(results_file, index=False)
        
        logger.info(f"Mitochondrial haplogroup results saved to: {results_file}")
        logger.info(f"Called mtDNA haplogroups for {len(results)} samples")
        
        return results_df
        
    except Exception as e:
        logger.error(f"Mitochondrial haplogroup calling failed: {e}")
        return None

def plot_haplogroup_frequencies(y_results, mt_results, output_dir):
    """Plot haplogroup frequency distributions."""
    logger = logging.getLogger(__name__)
    
    logger.info("Creating haplogroup frequency plots")
    
    try:
        fig, axes = plt.subplots(2, 2, figsize=(15, 12))
        fig.suptitle('Haplogroup Frequency Analysis', fontsize=16, fontweight='bold')
        
        # Y haplogroup frequencies by population
        if y_results is not None and not y_results.empty:
            ax1 = axes[0, 0]
            y_freq = y_results.groupby(['FID', 'y_haplogroup']).size().unstack(fill_value=0)
            y_freq_pct = y_freq.div(y_freq.sum(axis=1), axis=0) * 100
            
            y_freq_pct.plot(kind='bar', stacked=True, ax=ax1, colormap='Set3')
            ax1.set_title('Y Chromosome Haplogroup Frequencies by Population')
            ax1.set_xlabel('Population')
            ax1.set_ylabel('Frequency (%)')
            ax1.legend(title='Y Haplogroup', bbox_to_anchor=(1.05, 1), loc='upper left')
            ax1.tick_params(axis='x', rotation=45)
            
            # Y haplogroup overall frequencies
            ax2 = axes[0, 1]
            y_overall = y_results['y_haplogroup'].value_counts()
            y_overall.plot(kind='pie', ax=ax2, autopct='%1.1f%%')
            ax2.set_title('Overall Y Chromosome Haplogroup Distribution')
            ax2.set_ylabel('')
        else:
            axes[0, 0].text(0.5, 0.5, 'No Y chromosome data', ha='center', va='center', transform=axes[0, 0].transAxes)
            axes[0, 1].text(0.5, 0.5, 'No Y chromosome data', ha='center', va='center', transform=axes[0, 1].transAxes)
        
        # Mitochondrial haplogroup frequencies by population
        if mt_results is not None and not mt_results.empty:
            ax3 = axes[1, 0]
            mt_freq = mt_results.groupby(['FID', 'mt_haplogroup']).size().unstack(fill_value=0)
            mt_freq_pct = mt_freq.div(mt_freq.sum(axis=1), axis=0) * 100
            
            mt_freq_pct.plot(kind='bar', stacked=True, ax=ax3, colormap='Set2')
            ax3.set_title('Mitochondrial Haplogroup Frequencies by Population')
            ax3.set_xlabel('Population')
            ax3.set_ylabel('Frequency (%)')
            ax3.legend(title='mtDNA Haplogroup', bbox_to_anchor=(1.05, 1), loc='upper left')
            ax3.tick_params(axis='x', rotation=45)
            
            # Mitochondrial haplogroup overall frequencies
            ax4 = axes[1, 1]
            mt_overall = mt_results['mt_haplogroup'].value_counts()
            mt_overall.plot(kind='pie', ax=ax4, autopct='%1.1f%%')
            ax4.set_title('Overall Mitochondrial Haplogroup Distribution')
            ax4.set_ylabel('')
        else:
            axes[1, 0].text(0.5, 0.5, 'No mitochondrial data', ha='center', va='center', transform=axes[1, 0].transAxes)
            axes[1, 1].text(0.5, 0.5, 'No mitochondrial data', ha='center', va='center', transform=axes[1, 1].transAxes)
        
        plt.tight_layout()
        
        # Save plot
        plot_file = os.path.join(output_dir, 'haplogroup_frequencies.png')
        plt.savefig(plot_file, dpi=300, bbox_inches='tight')
        plt.close()
        
        logger.info(f"Haplogroup frequency plot saved to: {plot_file}")
        return plot_file
        
    except Exception as e:
        logger.error(f"Failed to create haplogroup plots: {e}")
        return None

def save_haplogroup_summary(y_results, mt_results, output_dir):
    """Save haplogroup analysis summary."""
    logger = logging.getLogger(__name__)
    
    summary = {
        'y_chromosome': {
            'samples_analyzed': len(y_results) if y_results is not None else 0,
            'haplogroups_found': len(y_results['y_haplogroup'].unique()) if y_results is not None else 0,
            'haplogroup_frequencies': y_results['y_haplogroup'].value_counts().to_dict() if y_results is not None else {}
        },
        'mitochondrial': {
            'samples_analyzed': len(mt_results) if mt_results is not None else 0,
            'haplogroups_found': len(mt_results['mt_haplogroup'].unique()) if mt_results is not None else 0,
            'haplogroup_frequencies': mt_results['mt_haplogroup'].value_counts().to_dict() if mt_results is not None else {}
        }
    }
    
    # Add population-specific summaries
    if y_results is not None:
        summary['y_chromosome']['by_population'] = {}
        for pop in y_results['FID'].unique():
            pop_data = y_results[y_results['FID'] == pop]
            summary['y_chromosome']['by_population'][pop] = {
                'n_samples': len(pop_data),
                'haplogroups': pop_data['y_haplogroup'].value_counts().to_dict()
            }
    
    if mt_results is not None:
        summary['mitochondrial']['by_population'] = {}
        for pop in mt_results['FID'].unique():
            pop_data = mt_results[mt_results['FID'] == pop]
            summary['mitochondrial']['by_population'][pop] = {
                'n_samples': len(pop_data),
                'haplogroups': pop_data['mt_haplogroup'].value_counts().to_dict()
            }
    
    # Save summary
    summary_file = os.path.join(output_dir, 'haplogroup_summary.json')
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    logger.info(f"Haplogroup summary saved to: {summary_file}")

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Call Y chromosome and mitochondrial haplogroups'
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
    
    logger.info("Starting haplogroup calling analysis")
    
    # Load configuration
    config = load_config(args.config)
    
    # Check if haplogroup calling is enabled
    haplo_config = config.get('haplogroups', {})
    y_call = haplo_config.get('y_call', False)
    mito_call = haplo_config.get('mito_call', False)
    
    if not y_call and not mito_call:
        logger.info("Haplogroup calling disabled in configuration")
        print("\n" + "="*60)
        print("HAPLOGROUP CALLING SUMMARY")
        print("="*60)
        print("Haplogroup calling disabled in configuration")
        print("Set haplogroups.y_call and/or haplogroups.mito_call to true to enable")
        print("="*60)
        return 0
    
    # Determine input files
    if args.input:
        input_prefix = args.input
    else:
        manifest_data = load_merge_manifest(args.manifest)
        input_prefix = manifest_data['merged_path']
    
    # Create output directory
    haplo_dir = 'results/haplogroups'
    os.makedirs(haplo_dir, exist_ok=True)
    
    try:
        y_results = None
        mt_results = None
        
        # Y chromosome haplogroup calling
        if y_call:
            logger.info("Y chromosome haplogroup calling enabled")
            
            y_data_prefix = os.path.join(haplo_dir, 'y_data')
            if extract_y_chromosome_data(input_prefix, y_data_prefix):
                y_results = call_y_haplogroups_mock(y_data_prefix, haplo_dir)
            else:
                logger.warning("Y chromosome data extraction failed")
        
        # Mitochondrial haplogroup calling
        if mito_call:
            logger.info("Mitochondrial haplogroup calling enabled")
            
            mt_data_prefix = os.path.join(haplo_dir, 'mt_data')
            if extract_mitochondrial_data(input_prefix, mt_data_prefix):
                mt_results = call_mt_haplogroups_mock(mt_data_prefix, haplo_dir)
            else:
                logger.warning("Mitochondrial data extraction failed")
        
        # Create plots
        if y_results is not None or mt_results is not None:
            plot_file = plot_haplogroup_frequencies(y_results, mt_results, haplo_dir)
        
        # Save summary
        save_haplogroup_summary(y_results, mt_results, haplo_dir)
        
        # Print summary
        print("\n" + "="*60)
        print("HAPLOGROUP CALLING SUMMARY")
        print("="*60)
        
        if y_results is not None:
            print(f"Y chromosome haplogroups called: {len(y_results)} male samples")
            print(f"Y haplogroups found: {len(y_results['y_haplogroup'].unique())}")
            print("Most common Y haplogroups:")
            for haplo, count in y_results['y_haplogroup'].value_counts().head(5).items():
                print(f"  {haplo}: {count} samples")
        else:
            print("Y chromosome haplogroup calling: Not performed or failed")
        
        print()
        
        if mt_results is not None:
            print(f"Mitochondrial haplogroups called: {len(mt_results)} samples")
            print(f"mtDNA haplogroups found: {len(mt_results['mt_haplogroup'].unique())}")
            print("Most common mtDNA haplogroups:")
            for haplo, count in mt_results['mt_haplogroup'].value_counts().head(5).items():
                print(f"  {haplo}: {count} samples")
        else:
            print("Mitochondrial haplogroup calling: Not performed or failed")
        
        print(f"\nResults saved to: {haplo_dir}")
        print("Note: This is a mock implementation for demonstration purposes")
        print("="*60)
        
        logger.info("Haplogroup calling analysis completed successfully")
        return 0
        
    except Exception as e:
        logger.error(f"Haplogroup calling analysis failed: {e}")
        return 1

if __name__ == '__main__':
    sys.exit(main())

