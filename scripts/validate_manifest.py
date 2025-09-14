#!/usr/bin/env python3
"""
Validate manifest and data access for Igbo-Levant ancestry analysis pipeline.

This script validates the manifest.csv file and checks data accessibility.
"""

import argparse
import csv
import os
import sys
import logging
from pathlib import Path
import hashlib
import json
from datetime import datetime

def setup_logging():
    """Set up logging configuration."""
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s - %(levelname)s - %(message)s',
        handlers=[
            logging.FileHandler('logs/validate_manifest.log'),
            logging.StreamHandler()
        ]
    )
    return logging.getLogger(__name__)

def validate_manifest_structure(manifest_path):
    """Validate the structure of the manifest CSV file."""
    logger = logging.getLogger(__name__)
    
    required_columns = [
        'id', 'group', 'label', 'era', 'access', 
        'build', 'format', 'path', 'license', 'notes'
    ]
    
    try:
        with open(manifest_path, 'r') as f:
            reader = csv.DictReader(f)
            columns = reader.fieldnames
            
            # Check required columns
            missing_columns = set(required_columns) - set(columns)
            if missing_columns:
                logger.error(f"Missing required columns: {missing_columns}")
                return False
            
            # Validate each row
            datasets = []
            for i, row in enumerate(reader, 1):
                # Check for empty required fields
                empty_fields = [col for col in required_columns if not row[col].strip()]
                if empty_fields:
                    logger.warning(f"Row {i}: Empty fields: {empty_fields}")
                
                # Validate era values
                if row['era'] not in ['modern', 'ancient']:
                    logger.error(f"Row {i}: Invalid era '{row['era']}'. Must be 'modern' or 'ancient'")
                    return False
                
                # Validate access values
                if row['access'] not in ['public', 'controlled', 'restricted']:
                    logger.error(f"Row {i}: Invalid access '{row['access']}'. Must be 'public', 'controlled', or 'restricted'")
                    return False
                
                # Validate format values
                valid_formats = ['VCF', 'PLINK', 'EIGENSTRAT', 'other']
                if row['format'] not in valid_formats:
                    logger.error(f"Row {i}: Invalid format '{row['format']}'. Must be one of {valid_formats}")
                    return False
                
                datasets.append(row)
            
            logger.info(f"Manifest structure validation passed. Found {len(datasets)} datasets.")
            return datasets
            
    except FileNotFoundError:
        logger.error(f"Manifest file not found: {manifest_path}")
        return False
    except Exception as e:
        logger.error(f"Error reading manifest: {e}")
        return False

def check_data_access(datasets):
    """Check accessibility of datasets."""
    logger = logging.getLogger(__name__)
    
    accessible_datasets = []
    inaccessible_datasets = []
    
    for dataset in datasets:
        dataset_id = dataset['id']
        path = dataset['path']
        access_type = dataset['access']
        
        logger.info(f"Checking access for dataset: {dataset_id}")
        
        # For controlled/restricted datasets, just log and continue
        if access_type in ['controlled', 'restricted']:
            logger.warning(f"Dataset {dataset_id} requires {access_type} access. Skipping path check.")
            logger.info(f"  Path: {path}")
            logger.info(f"  License: {dataset['license']}")
            accessible_datasets.append(dataset)
            continue
        
        # For public datasets, check if path exists (if it's a local path)
        if path.startswith('/'):
            if os.path.exists(path):
                logger.info(f"  ✓ Path accessible: {path}")
                accessible_datasets.append(dataset)
            else:
                logger.warning(f"  ✗ Path not found: {path}")
                logger.info(f"    This may be expected if data hasn't been downloaded yet.")
                inaccessible_datasets.append(dataset)
        else:
            # Remote path or URL
            logger.info(f"  Remote path: {path}")
            accessible_datasets.append(dataset)
    
    return accessible_datasets, inaccessible_datasets

def generate_validation_report(accessible_datasets, inaccessible_datasets, output_path):
    """Generate a validation report."""
    logger = logging.getLogger(__name__)
    
    report = {
        'validation_timestamp': datetime.now().isoformat(),
        'total_datasets': len(accessible_datasets) + len(inaccessible_datasets),
        'accessible_datasets': len(accessible_datasets),
        'inaccessible_datasets': len(inaccessible_datasets),
        'datasets': {
            'accessible': accessible_datasets,
            'inaccessible': inaccessible_datasets
        },
        'summary_by_group': {},
        'summary_by_era': {},
        'summary_by_access': {}
    }
    
    # Generate summaries
    all_datasets = accessible_datasets + inaccessible_datasets
    
    for dataset in all_datasets:
        # By group
        group = dataset['group']
        if group not in report['summary_by_group']:
            report['summary_by_group'][group] = 0
        report['summary_by_group'][group] += 1
        
        # By era
        era = dataset['era']
        if era not in report['summary_by_era']:
            report['summary_by_era'][era] = 0
        report['summary_by_era'][era] += 1
        
        # By access
        access = dataset['access']
        if access not in report['summary_by_access']:
            report['summary_by_access'][access] = 0
        report['summary_by_access'][access] += 1
    
    # Write report
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, 'w') as f:
        json.dump(report, f, indent=2)
    
    logger.info(f"Validation report written to: {output_path}")
    
    # Print summary
    print("\n" + "="*60)
    print("MANIFEST VALIDATION SUMMARY")
    print("="*60)
    print(f"Total datasets: {report['total_datasets']}")
    print(f"Accessible: {report['accessible_datasets']}")
    print(f"Inaccessible: {report['inaccessible_datasets']}")
    print("\nBy group:")
    for group, count in report['summary_by_group'].items():
        print(f"  {group}: {count}")
    print("\nBy era:")
    for era, count in report['summary_by_era'].items():
        print(f"  {era}: {count}")
    print("\nBy access type:")
    for access, count in report['summary_by_access'].items():
        print(f"  {access}: {count}")
    print("="*60)
    
    return report

def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description='Validate manifest and data access for ancestry analysis pipeline'
    )
    parser.add_argument(
        '--manifest', 
        required=True,
        help='Path to manifest CSV file'
    )
    parser.add_argument(
        '--output',
        default='data/interim/manifest_validation.json',
        help='Output path for validation report'
    )
    
    args = parser.parse_args()
    
    # Set up logging
    os.makedirs('logs', exist_ok=True)
    logger = setup_logging()
    
    logger.info("Starting manifest validation")
    logger.info(f"Manifest file: {args.manifest}")
    
    # Validate manifest structure
    datasets = validate_manifest_structure(args.manifest)
    if not datasets:
        logger.error("Manifest validation failed")
        sys.exit(1)
    
    # Check data access
    accessible_datasets, inaccessible_datasets = check_data_access(datasets)
    
    # Generate report
    report = generate_validation_report(accessible_datasets, inaccessible_datasets, args.output)
    
    # Exit with appropriate code
    if inaccessible_datasets:
        logger.warning(f"Some datasets are inaccessible ({len(inaccessible_datasets)} out of {len(datasets)})")
        logger.info("This may be expected if data hasn't been downloaded yet")
        # Don't exit with error for missing data files, as this is expected
    
    logger.info("Manifest validation completed successfully")
    return 0

if __name__ == '__main__':
    sys.exit(main())

