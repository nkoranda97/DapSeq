#!/bin/bash -l
# Run the Snakemake controller as a SLURM job, so the pipeline keeps going
# after you log out of the login node. The controller uses little CPU: it only
# submits each rule as its own SLURM job (profiles/slurm) and waits for them.
#
# Submit from the pipeline repo root:
#   sbatch run_pipeline.sbatch /path/to/your/config.yaml [extra snakemake args]
#
# Examples:
#   sbatch run_pipeline.sbatch my_config.yaml
#   sbatch run_pipeline.sbatch my_config.yaml --forcerun fimo
#   sbatch --time=12:00:00 run_pipeline.sbatch my_config.yaml   # override a header value
#   sbatch --account=pi-yourlab run_pipeline.sbatch my_config.yaml   # another lab's account
#
# If profiles/site/ exists (see profiles/site.example), it is added after
# profiles/slurm, so its settings win.
#
# Controller log: snakemake-<jobid>.log in the repo root.
# If the controller hits its time limit, submit again with the same command:
# Snakemake resumes from where it stopped and redoes any half-finished jobs.

#SBATCH --job-name=dapseq-snakemake
#SBATCH --account=pi-zhuzhuzhang
#SBATCH --partition=caslake
#SBATCH --time=36:00:00          # caslake maximum
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=snakemake-%j.log

set -euo pipefail

if [[ $# -lt 1 ]]; then
    echo "Usage: sbatch run_pipeline.sbatch /path/to/config.yaml [extra snakemake args]" >&2
    exit 1
fi
configfile=$1
shift

cd "${SLURM_SUBMIT_DIR:-$PWD}"
if [[ ! -f workflow/Snakefile || ! -d profiles/slurm ]]; then
    echo "ERROR: submit from the pipeline repo root (no workflow/Snakefile or profiles/slurm in $PWD)." >&2
    exit 1
fi
if [[ ! -f $configfile ]]; then
    echo "ERROR: config file not found: $configfile" >&2
    exit 1
fi

module load apptainer

# pixi is usually on PATH from your login profile; fall back to its default install location.
pixi_bin=$(command -v pixi || echo "$HOME/.pixi/bin/pixi")
if [[ ! -x $pixi_bin ]]; then
    echo "ERROR: pixi not found on PATH or at $HOME/.pixi/bin/pixi." >&2
    exit 1
fi

echo "Controller job ${SLURM_JOB_ID:-?} on $(hostname), started $(date)"
echo "Repo: $PWD ($(git describe --always --dirty 2>/dev/null || echo unknown))"
echo "Config: $configfile"

profiles=(--profile profiles/slurm)
if [[ -d profiles/site ]]; then
    profiles+=(--profile profiles/site)
fi
echo "Profiles: ${profiles[*]}"

# Rule jobs are submitted with --export=ALL. Drop this job's SLURM_* variables
# so they do not leak into those submissions (e.g. this job's 8G/1-CPU limits).
while IFS= read -r var; do unset "$var"; done < <(compgen -e | grep '^SLURM_' || true)

"$pixi_bin" run --frozen snakemake \
    "${profiles[@]}" \
    --configfile "$configfile" \
    --rerun-incomplete \
    "$@"

echo "Finished $(date)"
