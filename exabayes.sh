#!/bin/bash
#SBATCH --job-name=BI_60p                 # Name of the job
#SBATCH --output=BI_60p_%j.out            # Standard output
#SBATCH --error=BI_60p_%j.err             # Errors
#SBATCH --ntasks=16                       # 4 independent runs x 4 MPI processes each
#SBATCH --cpus-per-task=3                 # Threads per MPI process
#SBATCH --nodes=1                         # Number of nodes
#SBATCH --mem=200G                        # Memory
#SBATCH --time=80-00:00:00                # Time limit
#SBATCH --partition=irbio01               # Partition of the cluster
#SBATCH --no-requeue                      # Do not restart the job automatically after a node failure
##SBATCH --nodelist=node3                 # Optional: run on a specific node (remove one # to activate)

# Modules to load (adapt to your cluster)
. /etc/profile
module load anaconda/2024.02
module load exabayes/1.5.1_ompi

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Input files
ALIGNMENT="removeLB-mafft-nexus-trimmed-gblocks-clean-noempty-60p-IQTree.phylip"
CONFIG="config.nex"

# Four independent runs (run1 to run4), each with its own random seed,
# executed at the same time in the background (&)
for i in {1..4}; do
  echo "=== Executing run$i ==="
  SEED=$((1234 + i))
  mpirun -np 4 exabayes -f "$ALIGNMENT" -m DNA -c "$CONFIG" \
         -n run$i -s "$SEED" -R 1 -C 4 -T $SLURM_CPUS_PER_TASK -M 1 &
done

wait
