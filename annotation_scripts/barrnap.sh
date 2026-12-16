#!/bin/bash
#SBATCH --time=7-23:59:59
#SBATCH --partition=k2-lowpri,k2-bioinf
#SBATCH --mail-user=ldillon05@qub.ac.uk
#SBATCH --mem=50G
#SBATCH --cpus-per-task=16
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --error=barrnap_NEW-%A-%a.err
#SBATCH --job-name=barrnap_NEW

source activate /mnt/scratch2/igfs-anaconda/conda-envs/barrnap_v1.10.5


for i in $(cat medium_high_list_updated.txt); do
	barrnap --trna --outseq dereplicated_results/barrnap/${i%%.fasta}_trna.fasta fasta_files_for_drep/${i} > dereplicated_results/barrnap/${i%%.fasta}_trna.gff --threads 16;
done

for i in $(cat medium_high_list_updated.txt); do
        barrnap --rrna --outseq dereplicated_results/barrnap/${i%%.fasta}_rrna.fasta fasta_files_for_drep/${i} > dereplicated_results/barrnap/${i%%.fasta}_rrna.gff --threads 16;
done
