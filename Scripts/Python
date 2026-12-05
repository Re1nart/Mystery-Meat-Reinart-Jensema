
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import sys

sequences = list(SeqIO.parse("representative_sequences1.fasta", "fasta"))

aa_sequences = []

for record in sequences:

    dna_seq = Seq(str(record.seq).replace("-", ""))

    best_orf = ""
    best_frame = None

    for frame in range(3):
        protein = dna_seq[frame:].translate(to_stop=False) 
        fragments = str(protein).split("*")
        longest_in_frame = max(fragments, key=len)

        if len(longest_in_frame) > len(best_orf):
            best_orf = longest_in_frame
            best_frame = frame

    best_protein = Seq(best_orf)

    aa_record = SeqRecord(
        best_protein,
        id=record.id,
        name=record.id,
        description=f"Longest_ORF_frame_{best_frame}"
    )

    aa_sequences.append(aa_record)

SeqIO.write(aa_sequences, "orthofinder_proteins1.fasta", "fasta")

print("\nPROTEIN SEQUENCES FOR ORTHOFINDER\n")

SeqIO.write(aa_sequences, sys.stdout, "fasta")

print("\nSuccessfully translated", len(aa_sequences), "sequences.")
print("Saved to: orthofinder_proteins.fasta")

