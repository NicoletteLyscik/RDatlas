#!/bin/bash

#$ -M nlyscik@nd.edu          # Email address for job notification
#$ -m abe                     # Send mail when job begins, ends and aborts
#$ -pe smp 1                  # Request 1 CPU core (minimum for GPU jobs)
#$ -q gpu                     # Use the GPU queue
#$ -l gpu_card=1              # Request 1 GPU card
#$ -N RD_atlas_gpu            # Specify a job name indicating GPU use

module load python            # Load Python module (adjust if necessary)
conda activate bioBERT_envir  # Activate your conda environment

python /RDatatlas/PythonCode.py   # Run the Python script explicitly
