module load clustal-omega/1.2.4-skoy

clustalo -i all_sequences.fasta \ -o aligned_sequences.fasta \ --outfmt=fasta \ --force
