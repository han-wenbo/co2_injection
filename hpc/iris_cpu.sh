#!/usr/bin/bash --login
# Benchmark on one full compute node (28 cores) of the iris cluster
# (University of Luxembourg HPC).
#
# Submit from the project folder on the cluster:
#
#     mkdir -p logs
#     sbatch hpc/iris_cpu.sh                 full benchmark
#     sbatch hpc/iris_cpu.sh --quick         short test that everything works
#
# The output goes to logs/co2_cpu-<job number>.out and to results/benchmark_iris.*
#
#SBATCH --job-name=co2_cpu
#SBATCH --partition=batch
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=28
#SBATCH --constraint=skylake        # always the same processor type, so that runs can be compared
#SBATCH --time=0-00:40:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.out

set -e

module purge
module load lang/Python/3.11.5-GCCcore-13.2.0

# A private Python environment with the packages, created the first time the job runs.
if [ ! -x .venv/bin/python ]; then
    python -m venv .venv
    .venv/bin/pip install --quiet --upgrade pip
    .venv/bin/pip install --quiet -r requirements.txt
fi
source .venv/bin/activate

echo "node: $(hostname), cores for this job: ${SLURM_CPUS_PER_TASK}"
python -m pytest -q                          # first check that the code works here
python benchmark.py --label iris "$@"
