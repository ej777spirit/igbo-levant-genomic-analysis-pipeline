#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
log(){ printf "[%s] %s\n" "$(date +'%F %T')" "$*"; }

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Function to print colored output
print_status() {
    local status=$1
    local message=$2
    case $status in
        "INFO") echo -e "${BLUE}[INFO]${NC} $message" ;;
        "SUCCESS") echo -e "${GREEN}[SUCCESS]${NC} $message" ;;
        "WARNING") echo -e "${YELLOW}[WARNING]${NC} $message" ;;
        "ERROR") echo -e "${RED}[ERROR]${NC} $message" ;;
    esac
}

# Function to check if step is already done
check_done() {
    local step=$1
    [ -f "logs/${step}.done" ]
}

# Function to mark step as done
mark_done() {
    local step=$1
    touch "logs/${step}.done"
    print_status "SUCCESS" "Step $step completed"
}

# Function to run a step
run_step() {
    local step=$1
    local description=$2
    local command=$3
    
    if check_done "$step"; then
        print_status "INFO" "Step $step already completed, skipping"
        return 0
    fi
    
    print_status "INFO" "Starting step $step: $description"
    log "Starting step $step: $description"
    
    if eval "$command"; then
        mark_done "$step"
        return 0
    else
        print_status "ERROR" "Step $step failed"
        log "Step $step failed"
        return 1
    fi
}

# Main pipeline function
main() {
    cd "$HERE"
    
    # 0) preflight
    print_status "INFO" "Starting Igbo-Levant ancestry analysis pipeline"
    log "Pipeline started from $HERE"
    
    mkdir -p results/{pca,admixture,fstats,qpadm,haplogroups,report} data/{raw,interim} logs
    
    if [ ! -s config/config.yaml ] || [ ! -s data/manifests/manifest.csv ]; then
        print_status "ERROR" "Missing config/config.yaml or data/manifests/manifest.csv"
        exit 2
    fi
    
    # 1) validate manifest & access
    run_step "01_validate" "Validate manifest & credentials" \
        "python scripts/validate_manifest.py --manifest data/manifests/manifest.csv"
    
    # 2) normalize builds & formats (VCF→PLINK; liftover)
    run_step "02_normalize" "Normalize builds & formats" \
        "python scripts/normalize_data.py --config config/config.yaml"
    
    # 3) QC (modern only)
    run_step "03_qc" "QC modern panels (missingness, MAF, HWE, relatedness)" \
        "python scripts/qc_data.py --config config/config.yaml"
    
    # 4) Merge modern panels
    run_step "04_merge" "Merge modern panels & intersect SNPs" \
        "python scripts/merge_panels.py --config config/config.yaml"
    
    # 5) LD prune & PCA
    run_step "05_pca" "LD prune & PCA" \
        "python scripts/run_pca.py --config config/config.yaml"
    
    # 6) ADMIXTURE (K grid)
    run_step "06_admixture" "ADMIXTURE K=2..10 with CV" \
        "python scripts/run_admixture.py --config config/config.yaml"
    
    # 7) Ancient projection (optional)
    run_step "07_ancient" "Prepare ancient panel and project" \
        "python scripts/project_ancient.py --config config/config.yaml"
    
    # 8) Formal tests
    run_step "08_fstats" "Outgroup-f3, f4/D, qpAdm" \
        "python scripts/run_fstats.py --config config/config.yaml"
    
    # 9) Haplogroups (optional)
    run_step "09_haplogroups" "Call Y/mt haplogroups" \
        "python scripts/call_haplogroups.py --config config/config.yaml"
    
    # 10) Report packaging
    run_step "10_report" "Build report (HTML/PDF)" \
        "python scripts/build_report.py --config config/config.yaml"
    
    print_status "SUCCESS" "Pipeline completed successfully!"
    log "Pipeline completed successfully"
    
    # Generate summary
    echo "Results available in:"
    echo "  - results/pca/ (PCA plots and data)"
    echo "  - results/admixture/ (ADMIXTURE analysis)"
    echo "  - results/fstats/ (f-statistics)"
    echo "  - results/qpadm/ (qpAdm models)"
    echo "  - results/report/ (Final report)"
}

# Handle command line arguments
case "${1:-all}" in
    "all")
        main
        ;;
    "validate"|"01")
        run_step "01_validate" "Validate manifest & credentials" \
            "python scripts/validate_manifest.py --manifest data/manifests/manifest.csv"
        ;;
    "normalize"|"02")
        run_step "02_normalize" "Normalize builds & formats" \
            "python scripts/normalize_data.py --config config/config.yaml"
        ;;
    "qc"|"03")
        run_step "03_qc" "QC modern panels" \
            "python scripts/qc_data.py --config config/config.yaml"
        ;;
    "merge"|"04")
        run_step "04_merge" "Merge modern panels" \
            "python scripts/merge_panels.py --config config/config.yaml"
        ;;
    "pca"|"05")
        run_step "05_pca" "LD prune & PCA" \
            "python scripts/run_pca.py --config config/config.yaml"
        ;;
    "admixture"|"06")
        run_step "06_admixture" "ADMIXTURE analysis" \
            "python scripts/run_admixture.py --config config/config.yaml"
        ;;
    "ancient"|"07")
        run_step "07_ancient" "Ancient projection" \
            "python scripts/project_ancient.py --config config/config.yaml"
        ;;
    "fstats"|"08")
        run_step "08_fstats" "f-statistics" \
            "python scripts/run_fstats.py --config config/config.yaml"
        ;;
    "haplogroups"|"09")
        run_step "09_haplogroups" "Haplogroup calling" \
            "python scripts/call_haplogroups.py --config config/config.yaml"
        ;;
    "report"|"10")
        run_step "10_report" "Build report" \
            "python scripts/build_report.py --config config/config.yaml"
        ;;
    "clean")
        print_status "WARNING" "Cleaning all results and logs"
        rm -rf results/* logs/*.done
        print_status "SUCCESS" "Cleanup completed"
        ;;
    "status")
        print_status "INFO" "Pipeline status:"
        for step in 01_validate 02_normalize 03_qc 04_merge 05_pca 06_admixture 07_ancient 08_fstats 09_haplogroups 10_report; do
            if check_done "$step"; then
                print_status "SUCCESS" "$step: DONE"
            else
                print_status "WARNING" "$step: PENDING"
            fi
        done
        ;;
    "help"|"-h"|"--help")
        echo "Igbo-Levant Ancestry Analysis Pipeline"
        echo ""
        echo "Usage: $0 [COMMAND]"
        echo ""
        echo "Commands:"
        echo "  all          Run complete pipeline (default)"
        echo "  validate     Validate manifest and data access"
        echo "  normalize    Normalize data formats and builds"
        echo "  qc           Quality control filtering"
        echo "  merge        Merge datasets"
        echo "  pca          PCA analysis"
        echo "  admixture    ADMIXTURE analysis"
        echo "  ancient      Ancient DNA projection"
        echo "  fstats       f-statistics and qpAdm"
        echo "  haplogroups  Haplogroup calling"
        echo "  report       Generate final report"
        echo "  clean        Clean all results and logs"
        echo "  status       Show pipeline status"
        echo "  help         Show this help message"
        ;;
    *)
        print_status "ERROR" "Unknown command: $1"
        echo "Use '$0 help' for usage information"
        exit 1
        ;;
esac

