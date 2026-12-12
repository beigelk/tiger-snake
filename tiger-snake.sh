
##################################################
################# USAGE EXAMPLE ##################
# bash tiger-snake.sh \
#   -c config/project_configs.yaml \
#   -r run \
#   -e slurm
##################################################
##################################################

set -euo pipefail

# ───────────────────────────────────────────────
# Start conda env with snakemake
# ───────────────────────────────────────────────
source snakemake/envs/conda.sh

# ───────────────────────────────────────────────
# Logging helper
# ───────────────────────────────────────────────
log() {
  local level=$1
  local message=$2
  local timestamp
  timestamp=$(date '+%Y-%m-%d %H:%M:%S')
  echo "[${timestamp}] [${level}] ${message}"
}

# ───────────────────────────────────────────────
# Profile definition
# ───────────────────────────────────────────────
get_profile_dir() {
    local executor="$1"
    case "$executor" in
        local)
            echo "snakemake/profiles/local"
            ;;
        slurm)
            echo "snakemake/profiles/slurm"
            ;;
        *)
            log "ERROR" "Unknown executor: $executor (allowed: local, slurm)"
            exit 1
            ;;
    esac
}

# ───────────────────────────────────────────────
# Parse input arguments
# ───────────────────────────────────────────────
while [[ $# -gt 0 ]]; do
    case "$1" in
        -c|--config)
            config="$2"
            shift 2
            ;;
        -r|--runtype)
            case "$2" in
                run|dry-run)
                    runtype="$2"
                    ;;
                *)
                    log "ERROR" "Invalid mode: $2 (allowed: run, dry-run)"
                    exit 1
                    ;;
            esac
            shift 2
            ;;
        -e|--executor)
            case "$2" in
                local|slurm)
                    executor="$2"
                    ;;
                *)
                    log "ERROR" "Invalid executor: $2 (allowed: local, slurm)"
                    exit 1
                    ;;
            esac
            shift 2
            ;;
        *)
            log "ERROR" "Unknown option: $1"
            exit 1
            ;;
    esac
done

# Remove parsed args
shift $((OPTIND - 1))

# Everything remaining gets passed to snakemake
snakemake_args=("$@")

# ───────────────────────────────────────────────
# Validate input
# ───────────────────────────────────────────────
config="${config:-}"
runtype="${runtype:-dry-run}"

if [[ -z "${config:-}" ]]; then
    log "ERROR" "Missing -c argument"
    echo "Usage: $0 -c <path_to_config.yaml>"
    exit 1
fi

if [[ ! -f "$config" ]]; then
    log "ERROR" "File not found: $config"
    exit 1
fi

# ───────────────────────────────────────────────
# Check for yq
# ───────────────────────────────────────────────
if ! command -v yq >/dev/null 2>&1; then
    log "ERROR" "'yq' is required but not installed."
    exit 1
fi

# ───────────────────────────────────────────────
# Parse project name from JSON
# ───────────────────────────────────────────────
log "INFO" "Reading project configuration from: $config"

# Fail if JSON is invalid
if ! yq -e '.' "$config" >/dev/null 2>&1; then
    log "ERROR" "Invalid JSON file: $config"
    exit 1
fi

project_name=$(yq -r '.project_info.name // empty' "$config" | xargs)
project_version=$(yq -r '.project_info.version // "0.1.0"' "$config" | xargs)

if [[ -z "$project_name" ]]; then
    log "ERROR" "'project_name' not found or is empty in $config"
    exit 1
fi

project="${project_name}_${project_version}"

# ───────────────────────────────────────────────
# Make log dir
# ───────────────────────────────────────────────
mkdir -p "output/${project}/logs/"

# ───────────────────────────────────────────────
# Get runtype flag
# ───────────────────────────────────────────────
dryrun_flag=""
case "$runtype" in
    run)
        dryrun_flag=""
        ;;
    dry-run)
        dryrun_flag="--dry-run"
        ;;
    *)
        log "ERROR" "Unknown runtype: $runtype (allowed: run, dry-run)"
        exit 1
        ;;
esac

# ───────────────────────────────────────────────
# Get profile path
# ───────────────────────────────────────────────
profile_dir=$(get_profile_dir "$executor")

# ───────────────────────────────────────────────
# 
# ───────────────────────────────────────────────
log "INFO" "Running tiger-snake Snakemake pipeline"
log "INFO" "    Project     : $project_name ($project_version)"
log "INFO" "    Profile     : $profile_dir"
log "INFO" "    Run type    : $runtype"
log "INFO" "    Config file : $config"

# ───────────────────────────────────────────────
# Main
# ───────────────────────────────────────────────
log "INFO" "Starting tiger-snake Snakemake pipeline in '$runtype' mode"

script -q -e -c "
    snakemake \
        --snakefile snakemake/Snakefile \
        --profile '$profile_dir' \
        --configfile '$config' \
        $dryrun_flag \
        --printshellcmds \
        --use-envmodules \
        --keep-incomplete \
        ${snakemake_args[*]}
    " /dev/null | tee "output/${project}/logs/tiger-snake.log"

log "PASS" "tiger-snake Snakemake pipeline finished successfully."
