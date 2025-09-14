#!/usr/bin/env python3
"""
Report generation script for Igbo-Levant ancestry analysis pipeline.

This script generates comprehensive HTML and PDF reports with all analysis results.
"""

import argparse
import os
import sys
import logging
import yaml
import json
import pandas as pd
import numpy as np
from pathlib import Path
from datetime import datetime
import base64
from jinja2 import Template
import subprocess

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/build_report.log'),
            logging.StreamHandler()
        ]
    )
    return logging.getLogger(__name__)

def load_config(config_path):
    """Load configuration from YAML file."""
    with open(config_path, 'r') as f:
        return yaml.safe_load(f)

def load_json_file(file_path):
    """Load JSON file if it exists."""
    if os.path.exists(file_path):
        with open(file_path, 'r') as f:
            return json.load(f)
    return None

def load_csv_file(file_path):
    """Load CSV file if it exists."""
    if os.path.exists(file_path):
        return pd.read_csv(file_path)
    return None

def encode_image_to_base64(image_path):
    """Encode image to base64 for embedding in HTML."""
    if os.path.exists(image_path):
        with open(image_path, 'rb') as f:
            image_data = f.read()
            return base64.b64encode(image_data).decode('utf-8')
    return None

def collect_analysis_results(config):
    """Collect all analysis results from different pipeline steps."""
    logger = logging.getLogger(__name__)
    
    logger.info("Collecting analysis results")
    
    results = {
        'config': config,
        'timestamp': datetime.now().isoformat(),
        'pipeline_version': '1.0',
        'validation': None,
        'qc': None,
        'merge': None,
        'pca': None,
        'admixture': None,
        'fstats': None,
        'ancient': None,
        'haplogroups': None,
        'images': {}
    }
    
    # Load validation results
    validation_file = 'data/interim/manifest_validation.json'
    results['validation'] = load_json_file(validation_file)
    
    # Load QC results
    qc_file = 'data/interim/qc_manifest.json'
    results['qc'] = load_json_file(qc_file)
    
    # Load merge results
    merge_file = 'data/interim/merge_manifest.json'
    results['merge'] = load_json_file(merge_file)
    
    # Load PCA results
    pca_summary_file = 'results/pca/pca_summary.json'
    results['pca'] = load_json_file(pca_summary_file)
    
    # Load ADMIXTURE results
    admixture_summary_file = 'results/admixture/admixture_summary.json'
    results['admixture'] = load_json_file(admixture_summary_file)
    
    # Load f-statistics results
    fstats_summary_file = 'results/fstats/fstats_summary.json'
    results['fstats'] = load_json_file(fstats_summary_file)
    
    # Load ancient projection results
    ancient_summary_file = 'results/ancient/ancient_projection_summary.json'
    results['ancient'] = load_json_file(ancient_summary_file)
    
    # Load haplogroup results
    haplo_summary_file = 'results/haplogroups/haplogroup_summary.json'
    results['haplogroups'] = load_json_file(haplo_summary_file)
    
    # Collect images
    image_files = {
        'pca_plot': 'results/pca/pca_analysis.png',
        'pca_pc1_pc2': 'results/pca/pca_pc1_vs_pc2.png',
        'admixture_cv': 'results/admixture/admixture_cv_plot.png',
        'admixture_k2': 'results/admixture/admixture_barplot_K2.png',
        'admixture_k3': 'results/admixture/admixture_barplot_K3.png',
        'haplogroup_freq': 'results/haplogroups/haplogroup_frequencies.png',
        'ancient_pca': 'results/ancient/combined_pca_modern_ancient.png'
    }
    
    for key, path in image_files.items():
        encoded_image = encode_image_to_base64(path)
        if encoded_image:
            results['images'][key] = encoded_image
            logger.info(f"Loaded image: {key}")
        else:
            logger.warning(f"Image not found: {path}")
    
    return results

def create_html_report_template():
    """Create HTML report template."""
    
    template_str = """
<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>{{ config.report.title }}</title>
    <style>
        body {
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            line-height: 1.6;
            margin: 0;
            padding: 20px;
            background-color: #f5f5f5;
        }
        .container {
            max-width: 1200px;
            margin: 0 auto;
            background-color: white;
            padding: 30px;
            border-radius: 10px;
            box-shadow: 0 0 20px rgba(0,0,0,0.1);
        }
        .header {
            text-align: center;
            border-bottom: 3px solid #2c3e50;
            padding-bottom: 20px;
            margin-bottom: 30px;
        }
        .header h1 {
            color: #2c3e50;
            margin: 0;
            font-size: 2.5em;
        }
        .header .subtitle {
            color: #7f8c8d;
            font-size: 1.2em;
            margin-top: 10px;
        }
        .section {
            margin-bottom: 40px;
        }
        .section h2 {
            color: #2c3e50;
            border-left: 5px solid #3498db;
            padding-left: 15px;
            margin-bottom: 20px;
        }
        .section h3 {
            color: #34495e;
            margin-top: 25px;
            margin-bottom: 15px;
        }
        .summary-grid {
            display: grid;
            grid-template-columns: repeat(auto-fit, minmax(250px, 1fr));
            gap: 20px;
            margin-bottom: 30px;
        }
        .summary-card {
            background-color: #ecf0f1;
            padding: 20px;
            border-radius: 8px;
            border-left: 4px solid #3498db;
        }
        .summary-card h4 {
            margin: 0 0 10px 0;
            color: #2c3e50;
        }
        .summary-card .value {
            font-size: 1.5em;
            font-weight: bold;
            color: #3498db;
        }
        .image-container {
            text-align: center;
            margin: 20px 0;
        }
        .image-container img {
            max-width: 100%;
            height: auto;
            border: 1px solid #ddd;
            border-radius: 8px;
            box-shadow: 0 4px 8px rgba(0,0,0,0.1);
        }
        .table-container {
            overflow-x: auto;
            margin: 20px 0;
        }
        table {
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
        }
        th, td {
            border: 1px solid #ddd;
            padding: 12px;
            text-align: left;
        }
        th {
            background-color: #3498db;
            color: white;
        }
        tr:nth-child(even) {
            background-color: #f2f2f2;
        }
        .methods {
            background-color: #f8f9fa;
            padding: 20px;
            border-radius: 8px;
            border-left: 4px solid #28a745;
        }
        .limitations {
            background-color: #fff3cd;
            padding: 20px;
            border-radius: 8px;
            border-left: 4px solid #ffc107;
        }
        .footer {
            text-align: center;
            margin-top: 40px;
            padding-top: 20px;
            border-top: 1px solid #ddd;
            color: #7f8c8d;
        }
        .no-data {
            text-align: center;
            color: #7f8c8d;
            font-style: italic;
            padding: 20px;
        }
    </style>
</head>
<body>
    <div class="container">
        <!-- Header -->
        <div class="header">
            <h1>{{ config.report.title }}</h1>
            <div class="subtitle">
                Generated by {{ config.report.author }} on {{ timestamp[:10] }}
            </div>
        </div>

        <!-- Executive Summary -->
        <div class="section">
            <h2>Executive Summary</h2>
            <div class="summary-grid">
                {% if validation %}
                <div class="summary-card">
                    <h4>Datasets</h4>
                    <div class="value">{{ validation.total_datasets }}</div>
                    <div>{{ validation.accessible_datasets }} accessible</div>
                </div>
                {% endif %}
                
                {% if merge and merge.merged_stats %}
                <div class="summary-card">
                    <h4>Final Dataset</h4>
                    <div class="value">{{ merge.merged_stats.samples }}</div>
                    <div>samples, {{ merge.merged_stats.variants }} variants</div>
                </div>
                {% endif %}
                
                {% if pca %}
                <div class="summary-card">
                    <h4>PCA Analysis</h4>
                    <div class="value">{{ pca.n_components }}</div>
                    <div>principal components</div>
                </div>
                {% endif %}
                
                {% if admixture and admixture.optimal_k %}
                <div class="summary-card">
                    <h4>Optimal K</h4>
                    <div class="value">{{ admixture.optimal_k }}</div>
                    <div>ancestral populations</div>
                </div>
                {% endif %}
            </div>
        </div>

        <!-- Data Overview -->
        <div class="section">
            <h2>Data Overview</h2>
            {% if validation %}
            <h3>Dataset Summary</h3>
            <div class="table-container">
                <table>
                    <tr>
                        <th>Category</th>
                        <th>Count</th>
                    </tr>
                    <tr>
                        <td>Total Datasets</td>
                        <td>{{ validation.total_datasets }}</td>
                    </tr>
                    <tr>
                        <td>Accessible Datasets</td>
                        <td>{{ validation.accessible_datasets }}</td>
                    </tr>
                    <tr>
                        <td>Modern Era</td>
                        <td>{{ validation.summary_by_era.modern or 0 }}</td>
                    </tr>
                    <tr>
                        <td>Ancient Era</td>
                        <td>{{ validation.summary_by_era.ancient or 0 }}</td>
                    </tr>
                </table>
            </div>
            {% else %}
            <div class="no-data">No validation data available</div>
            {% endif %}
        </div>

        <!-- PCA Analysis -->
        <div class="section">
            <h2>Principal Component Analysis</h2>
            {% if pca %}
            <p>Principal Component Analysis was performed to visualize population structure and relationships.</p>
            
            <h3>Variance Explained</h3>
            <div class="table-container">
                <table>
                    <tr>
                        <th>Component</th>
                        <th>Variance Explained (%)</th>
                        <th>Cumulative (%)</th>
                    </tr>
                    {% for i in range(5 if pca.variance_explained|length > 5 else pca.variance_explained|length) %}
                    <tr>
                        <td>PC{{ i + 1 }}</td>
                        <td>{{ "%.2f"|format(pca.variance_explained[i]) }}</td>
                        <td>{{ "%.2f"|format(pca.cumulative_variance[i]) }}</td>
                    </tr>
                    {% endfor %}
                </table>
            </div>
            
            {% if images.pca_plot %}
            <div class="image-container">
                <img src="data:image/png;base64,{{ images.pca_plot }}" alt="PCA Analysis">
                <p><strong>Figure 1:</strong> Principal Component Analysis showing population structure</p>
            </div>
            {% endif %}
            
            {% if images.pca_pc1_pc2 %}
            <div class="image-container">
                <img src="data:image/png;base64,{{ images.pca_pc1_pc2 }}" alt="PC1 vs PC2">
                <p><strong>Figure 2:</strong> PC1 vs PC2 plot highlighting population relationships</p>
            </div>
            {% endif %}
            {% else %}
            <div class="no-data">PCA analysis not completed or results not available</div>
            {% endif %}
        </div>

        <!-- ADMIXTURE Analysis -->
        <div class="section">
            <h2>ADMIXTURE Analysis</h2>
            {% if admixture %}
            <p>ADMIXTURE analysis was performed to estimate ancestry proportions and identify optimal number of ancestral populations.</p>
            
            {% if admixture.optimal_k %}
            <h3>Cross-Validation Results</h3>
            <p>Optimal K = {{ admixture.optimal_k }} based on cross-validation error minimization.</p>
            
            {% if images.admixture_cv %}
            <div class="image-container">
                <img src="data:image/png;base64,{{ images.admixture_cv }}" alt="ADMIXTURE CV Plot">
                <p><strong>Figure 3:</strong> Cross-validation error across different K values</p>
            </div>
            {% endif %}
            {% endif %}
            
            <h3>Ancestry Proportions</h3>
            {% if images.admixture_k2 %}
            <div class="image-container">
                <img src="data:image/png;base64,{{ images.admixture_k2 }}" alt="ADMIXTURE K=2">
                <p><strong>Figure 4:</strong> ADMIXTURE results for K=2</p>
            </div>
            {% endif %}
            
            {% if images.admixture_k3 %}
            <div class="image-container">
                <img src="data:image/png;base64,{{ images.admixture_k3 }}" alt="ADMIXTURE K=3">
                <p><strong>Figure 5:</strong> ADMIXTURE results for K=3</p>
            </div>
            {% endif %}
            {% else %}
            <div class="no-data">ADMIXTURE analysis not completed or results not available</div>
            {% endif %}
        </div>

        <!-- F-Statistics -->
        <div class="section">
            <h2>F-Statistics and qpAdm Analysis</h2>
            {% if fstats %}
            <p>F-statistics were computed to test for shared genetic drift and admixture patterns.</p>
            
            {% if fstats.f3_tests and fstats.f3_tests.n_tests > 0 %}
            <h3>Outgroup f3 Tests</h3>
            <p>{{ fstats.f3_tests.n_tests }} f3 tests were performed.</p>
            {% endif %}
            
            {% if fstats.f4_tests and fstats.f4_tests.n_tests > 0 %}
            <h3>f4 Tests</h3>
            <p>{{ fstats.f4_tests.n_tests }} f4 tests were performed.</p>
            {% endif %}
            
            {% if fstats.qpadm_models and fstats.qpadm_models.n_models > 0 %}
            <h3>qpAdm Models</h3>
            <p>{{ fstats.qpadm_models.n_models }} qpAdm models were tested.</p>
            {% endif %}
            {% else %}
            <div class="no-data">F-statistics analysis not completed or results not available</div>
            {% endif %}
        </div>

        <!-- Haplogroup Analysis -->
        <div class="section">
            <h2>Haplogroup Analysis</h2>
            {% if haplogroups %}
            <p>Y-chromosome and mitochondrial haplogroups were called to provide additional ancestry context.</p>
            
            {% if haplogroups.y_chromosome.samples_analyzed > 0 %}
            <h3>Y-Chromosome Haplogroups</h3>
            <p>{{ haplogroups.y_chromosome.samples_analyzed }} male samples analyzed, {{ haplogroups.y_chromosome.haplogroups_found }} unique haplogroups found.</p>
            {% endif %}
            
            {% if haplogroups.mitochondrial.samples_analyzed > 0 %}
            <h3>Mitochondrial Haplogroups</h3>
            <p>{{ haplogroups.mitochondrial.samples_analyzed }} samples analyzed, {{ haplogroups.mitochondrial.haplogroups_found }} unique haplogroups found.</p>
            {% endif %}
            
            {% if images.haplogroup_freq %}
            <div class="image-container">
                <img src="data:image/png;base64,{{ images.haplogroup_freq }}" alt="Haplogroup Frequencies">
                <p><strong>Figure 6:</strong> Haplogroup frequency distributions</p>
            </div>
            {% endif %}
            {% else %}
            <div class="no-data">Haplogroup analysis not completed or results not available</div>
            {% endif %}
        </div>

        <!-- Methods -->
        {% if config.report.include_methods %}
        <div class="section">
            <h2>Methods</h2>
            <div class="methods">
                <h3>Data Processing</h3>
                <p>Genomic data was processed through a standardized pipeline including quality control, format normalization, and dataset merging. Quality control filters included:</p>
                <ul>
                    <li>Sample missingness: {{ config.refs.mind }}</li>
                    <li>Variant missingness: {{ config.refs.geno }}</li>
                    <li>Minor allele frequency: {{ config.refs.maf }}</li>
                    <li>Hardy-Weinberg equilibrium: {{ config.refs.hwe }}</li>
                </ul>
                
                <h3>Principal Component Analysis</h3>
                <p>PCA was performed after LD pruning (r² = {{ config.refs.prune.r2 }}, window = {{ config.refs.prune.window_kb }}kb) using PLINK. {{ config.pca.n_components }} principal components were computed.</p>
                
                <h3>ADMIXTURE Analysis</h3>
                <p>ADMIXTURE analysis was performed for K={{ config.admixture.k_min }} to K={{ config.admixture.k_max }} with {{ config.admixture.cv_folds }}-fold cross-validation. Optimal K was determined by minimum cross-validation error.</p>
                
                <h3>F-Statistics</h3>
                <p>F-statistics (f3, f4) and qpAdm modeling were performed using ADMIXTOOLS framework to test for admixture and estimate ancestry proportions.</p>
            </div>
        </div>
        {% endif %}

        <!-- Limitations -->
        {% if config.report.include_limitations %}
        <div class="section">
            <h2>Limitations and Considerations</h2>
            <div class="limitations">
                <ul>
                    <li><strong>Sample Size:</strong> Results are dependent on the sample sizes of individual populations and may not be representative of entire populations.</li>
                    <li><strong>SNP Coverage:</strong> Analysis is limited to SNPs present in all datasets after intersection and quality control.</li>
                    <li><strong>Reference Populations:</strong> Interpretations depend on the choice and quality of reference populations.</li>
                    <li><strong>Temporal Context:</strong> Modern samples represent current populations and may not reflect historical population structure.</li>
                    <li><strong>Haplogroups:</strong> Haplogroup assignments provide supporting evidence but should not be used alone for ancestry inference.</li>
                    <li><strong>Statistical Power:</strong> Some tests may have limited statistical power depending on effect sizes and sample sizes.</li>
                </ul>
            </div>
        </div>
        {% endif %}

        <!-- Footer -->
        <div class="footer">
            <p>Report generated on {{ timestamp }} using Igbo-Levant Ancestry Analysis Pipeline v{{ pipeline_version }}</p>
            <p>Pipeline configuration: {{ config.project.name }}</p>
        </div>
    </div>
</body>
</html>
    """
    
    return Template(template_str)

def generate_html_report(results, output_file):
    """Generate HTML report."""
    logger = logging.getLogger(__name__)
    
    logger.info("Generating HTML report")
    
    try:
        template = create_html_report_template()
        html_content = template.render(**results)
        
        with open(output_file, 'w', encoding='utf-8') as f:
            f.write(html_content)
        
        logger.info(f"HTML report generated: {output_file}")
        return True
        
    except Exception as e:
        logger.error(f"Failed to generate HTML report: {e}")
        return False

def generate_pdf_report(html_file, pdf_file):
    """Generate PDF report from HTML using weasyprint or wkhtmltopdf."""
    logger = logging.getLogger(__name__)
    
    logger.info("Generating PDF report")
    
    try:
        # Try using weasyprint first
        try:
            import weasyprint
            weasyprint.HTML(filename=html_file).write_pdf(pdf_file)
            logger.info(f"PDF report generated using weasyprint: {pdf_file}")
            return True
        except ImportError:
            logger.warning("weasyprint not available, trying wkhtmltopdf")
        
        # Try using wkhtmltopdf
        try:
            cmd = f"wkhtmltopdf --page-size A4 --margin-top 0.75in --margin-right 0.75in --margin-bottom 0.75in --margin-left 0.75in {html_file} {pdf_file}"
            subprocess.run(cmd, shell=True, check=True)
            logger.info(f"PDF report generated using wkhtmltopdf: {pdf_file}")
            return True
        except (subprocess.CalledProcessError, FileNotFoundError):
            logger.warning("wkhtmltopdf not available")
        
        # Fallback: use the manus utility
        try:
            cmd = f"manus-md-to-pdf {html_file} {pdf_file}"
            subprocess.run(cmd, shell=True, check=True)
            logger.info(f"PDF report generated using manus utility: {pdf_file}")
            return True
        except subprocess.CalledProcessError:
            logger.warning("manus-md-to-pdf failed")
        
        logger.warning("No PDF generation tool available, HTML report only")
        return False
        
    except Exception as e:
        logger.error(f"Failed to generate PDF report: {e}")
        return False

def create_provenance_record(results, output_dir):
    """Create provenance record with analysis details."""
    logger = logging.getLogger(__name__)
    
    provenance = {
        'pipeline_version': results['pipeline_version'],
        'generation_timestamp': results['timestamp'],
        'configuration': results['config'],
        'software_versions': {
            'python': sys.version,
            'pipeline': '1.0'
        },
        'analysis_steps': {
            'validation': results['validation'] is not None,
            'qc': results['qc'] is not None,
            'merge': results['merge'] is not None,
            'pca': results['pca'] is not None,
            'admixture': results['admixture'] is not None,
            'fstats': results['fstats'] is not None,
            'ancient': results['ancient'] is not None,
            'haplogroups': results['haplogroups'] is not None
        },
        'data_summary': {}
    }
    
    # Add data summaries
    if results['validation']:
        provenance['data_summary']['datasets'] = results['validation']['total_datasets']
    
    if results['merge'] and results['merge'].get('merged_stats'):
        provenance['data_summary']['final_samples'] = results['merge']['merged_stats']['samples']
        provenance['data_summary']['final_variants'] = results['merge']['merged_stats']['variants']
    
    # Save provenance
    provenance_file = os.path.join(output_dir, 'provenance.json')
    with open(provenance_file, 'w') as f:
        json.dump(provenance, f, indent=2)
    
    logger.info(f"Provenance record saved: {provenance_file}")

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Generate comprehensive analysis report'
    )
    parser.add_argument(
        '--config', 
        required=True,
        help='Path to configuration YAML file'
    )
    parser.add_argument(
        '--output-dir',
        default='results/report',
        help='Output directory for reports'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting report generation")
    
    # Load configuration
    config = load_config(args.config)
    
    # Create output directory
    output_dir = args.output_dir
    os.makedirs(output_dir, exist_ok=True)
    
    try:
        # Collect all analysis results
        results = collect_analysis_results(config)
        
        # Generate HTML report
        html_file = os.path.join(output_dir, 'igbo_levant_analysis_report.html')
        if not generate_html_report(results, html_file):
            logger.error("Failed to generate HTML report")
            return 1
        
        # Generate PDF report
        pdf_file = os.path.join(output_dir, 'igbo_levant_analysis_report.pdf')
        pdf_success = generate_pdf_report(html_file, pdf_file)
        
        # Create provenance record
        create_provenance_record(results, output_dir)
        
        # Print summary
        print("\n" + "="*60)
        print("REPORT GENERATION SUMMARY")
        print("="*60)
        print(f"HTML report: {html_file}")
        if pdf_success:
            print(f"PDF report: {pdf_file}")
        else:
            print("PDF report: Not generated (no PDF tools available)")
        
        print(f"Provenance record: {os.path.join(output_dir, 'provenance.json')}")
        
        # Summary of included analyses
        analyses_included = []
        if results['validation']: analyses_included.append("Data validation")
        if results['qc']: analyses_included.append("Quality control")
        if results['merge']: analyses_included.append("Dataset merging")
        if results['pca']: analyses_included.append("PCA analysis")
        if results['admixture']: analyses_included.append("ADMIXTURE analysis")
        if results['fstats']: analyses_included.append("F-statistics")
        if results['ancient']: analyses_included.append("Ancient projection")
        if results['haplogroups']: analyses_included.append("Haplogroup calling")
        
        print(f"\nAnalyses included: {len(analyses_included)}")
        for analysis in analyses_included:
            print(f"  - {analysis}")
        
        print(f"\nImages included: {len(results['images'])}")
        for image_name in results['images'].keys():
            print(f"  - {image_name}")
        
        print("="*60)
        
        logger.info("Report generation completed successfully")
        return 0
        
    except Exception as e:
        logger.error(f"Report generation failed: {e}")
        return 1

if __name__ == '__main__':
    sys.exit(main())

