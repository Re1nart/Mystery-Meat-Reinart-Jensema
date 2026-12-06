cat sequences_by_outlet/outlet_*/*.fasta > all_sequences.fasta

####check the number of sequences

grep -c "^>" all_sequences.fasta
