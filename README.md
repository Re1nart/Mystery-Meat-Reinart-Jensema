# Mystery-Meat-Reinart-Jensema
1. Project overview

This project investigates a food poisoning outbreak in bristol, investigating bacterial isolates from eight fictional food outlets. The dataset provided included 100 quility trimmed nucleotides from the UK Health Security Agency (UKHSA)
The key objectives of this report were to:
Investigate genetic similarities between isolates
Identify genetic clusters and their distribution across outlets
Select representative isolates for further investigation
Use similarity searches to identify the proteins encoded
Investigate taxanomic relationships between representative isolates using phylogenetic analysis

2. Software and Packages

| Software / Package | Version             | Purpose                                              |
| :----------------- | :------------------ | :--------------------------------------------------- |
| R                  | 4.4.1               | Statistical and bioinformatics analysis              |
| macOS              | 15.6                | Operating system                                     |
| ape                | 5.8-1               | Genetic distance calculations and PCoA               |
| Biostrings         | 2.74.1              | FASTA processing and DNA sequence handling           |
| phangorn           | 2.12.1              | Phylogenetic analysis and evolutionary model fitting |
| ggplot2            | 4.0.2               | Data visualisation                                   |
| cluster            | 2.1.8.2             | Cluster analysis and silhouette evaluation           |
| Clustal Omega      | 1.2.4               | Multiple sequence alignment                          |
| Python             | 3.13                | ORF prediction                                       |
| Biopython          | 1.88                | DNA translation and FASTA processing                 |
| NCBI BLASTP        | Accessed 23/11/2026 | Protein homology identification                      |



3. Manual Steps

Some stages of the analysis required manual interaction with external tools. These are listed below:

3.1 Protein Alignment using HPC

The original FASTA file and Representative files were transfered to the University of Bristol BluePebble High-Performance Computing Environment. The alignment was submitted through the SLURM job scheduler using alignment.sh.

3.2 Selection of Reference Sequences from BLASTP

Resulting matches from the NCBI RefSeq Select Proteins database were assessed using a 90 percent sequence identity threshold, alongside query coverage and E-values to evaluate match significance. For samples returning a MULTISPECIES result, the highest-ranking species level match was selected. 




4.Reproducing the analysis


4.1 Sequence Preparation

The original dataset contained individual FASTA files split across the original eight food outlets. In order to process downstream procedures, the individual files were concatenated into a single fasta file

```Bash
cat sequences_by_outlet/outlet_*/*.fasta > all_sequences.fasta
```
In order to check the number of sequences 
```bash
grep -c "^>" all_sequences.fasta
```
4.2 Multiple Sequence Alignment

The alignment was undertaken on the Univeristy of Bristol High-Performance Computing Environment. Clustal Omega 1.2.4 was chosen for high accuracy and computational efficiency.

On BluePebble (HPC Environment), the module was loaded using

```
module load clustal-omega/1.2.4-skoy
```

The alignment was generated using 
```
clustalo -i all_sequences.fasta \
         -o aligned_sequences.fasta \
         --outfmt=fasta \
         --force
```

4.3 Genetic Distance Estimations

Aligned sequences were imported into R Studio using the Biostings Package and the alignment was checked by observing the total number of sequences imported and the lengths of the sequences

```{r}
alignment <- readDNAStringSet("aligned_sequences.fasta")
length(alignment)
width(alignment)
```
Aligned sequences were converted into the DNAbin format (funtion from the ape package) to ensure compatability with downstream DNA analsysis functions. Pairwise evolutionary distances were performed using the Jukes-Cantor (JC69) substitution model.

```{r}
alignment_dna <- as.DNAbin(as.matrix(alignment))
jc_dist <- ape::dist.dna(alignment_dna, model = "JC69")
```

4.4 Principal Coordinates Analysis

Principal Coordinates Analysis (PCoA) was performed using the JC69 pairwise marticies calculated in 4.3. PCoA was selected to reduce the pairwise genetic ditance matrix into a smaller number of interpretable dimentions, thus allowing for levels of genetic similarity across the isolated to be visualised. 

```{r}
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)
```
The first four principal coordinate axes were plotted, with the first two, and then the third and fouth visualised

```{r}
library(ggplot2)

pcoa_df <- as.data.frame(pcoa_result$points)

colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))

pcoa_df$Sequence <- rownames(pcoa_df)
pcoa_df$Outlet <- sub("_(seq.*)$", "", pcoa_df$Sequence)

pcoa_df$Outlet <- factor(pcoa_df$Outlet)

eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])

p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Outlet)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA: Axes 1 and 2",
    colour = "Outlet group"
  ) +
  theme_classic()

p2 <- ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = Outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 1), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 1), "%)"),
    title = "PCoA: Axes 3 and 4",
    colour = "Outlet group"
  ) +
  theme_classic()

p1
p2
```

4.5 K-means Clustering and Cluster Selection

K-means clustering was perfomed on the 10 PCoA coordinate dimensions. To identify a suitable number of clusters, k-means solutions containing two to ten clusters were evaluated, each generated usinf 25 random initialisations (nstart = 25) to reduce the influence of starting positions.

Clusters were assessed using mean silhouette width, calculated with Euclidean distances in the PCoA coordinate space. The cluster number with the highest mean silloutte was selected using which.max.

```{r}
if (!require(cluster)) {
  install.packages("cluster")
}
library(cluster)

pcoa_dist <- dist(pcoa_coords)

k_values <- 2:10
mean_silhouette <- numeric(length(k_values))

for (i in seq_along(k_values)) {

  km_test <- kmeans(
    pcoa_coords,
    centers = k_values[i],
    nstart = 25
  )

  sil <- silhouette(km_test$cluster, pcoa_dist)

  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

plot(
  k_values,
  mean_silhouette,
  type = "b",
  pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "Mean silhouette width",
  main = "Choosing the Number of Clusters"
)
```




```{r}
# Select the number of clusters with the highest mean silhouette width
optimal_k <- k_values[which.max(mean_silhouette)]

# Rerun k-means using the optimal number of clusters
set.seed(123)

km_optimal <- kmeans(
  pcoa_coords,
  centers = optimal_k,
  nstart = 25
)

# Store cluster assignments
pcoa_df$Clusters <- factor(km_optimal$cluster)
```


To visualise the results of k-means clustering, PCoA coordinated were then plotted and coloured according to their assigned clusters. The first four principal coordinate axes were plotted, with the first two, and then the third and fouth visualised.

```{r}
ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "K-means Clustering",
    colour = "Cluster"
  ) +
  theme_classic()
```

```{r}
ggplot(pcoa_df, aes(x = PCoA3, y = PCoA4, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA3 (", round(variance[3], 3), "%)"),
    y = paste0("PCoA4 (", round(variance[4], 3), "%)"),
    title = "K-means Clustering",
    colour = "Cluster"
  ) +
  theme_classic()
```



4.6 Representative Sequence Selection

Representative sequences were selected using a medoid-based approach, selecting an isolate with the lowest mean genetic distance from all other members within its cluster using the original JC69 distance matrix

```{r}
dist_matrix <- as.matrix(jc_dist)
representatives <- c()

for (cluster in levels(pcoa_df$Clusters)) {

  sequences <- rownames(pcoa_df)[pcoa_df$Clusters == cluster]

  group_distances <- dist_matrix[sequences, sequences]

  average_distances <- rowMeans(group_distances)

  representatives[cluster] <- names(which.min(average_distances))
}

representatives
```

4.7 Protein Translation

The five representative DNA sequences were converted into amino acids sequences in a Python/ Biopython script. Initially, alignment gaps (-) are removed and each sequence is translated in its three possible forward reading frames. For each reading frame, the protein sequence is divided at stop codons, and the longest fragment across the three reading frames is selected as the representative protein sequence. these are then exported to orthofinder_proteins1.fasta in FASTA format. This therefore provides a practical protein sequence candidate for homology searches and comparative analysis.

```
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
```

4.8 Protein Identification Using BLASTP

The translated reprisentative sequences were investigated using NCBI BLASTP (Basic Local Alignment Search Tool for proteins) to elucidate similarities to previously characterised proteins.

Searches were perfomed against the RefSeq protein database and matches were evaluated using sequence identity, query identity and E-values. Resulting matches exhibiting over 90 per cent sequence identity were considered for further analysis. Selection also favoured taxanomic diversity amongst high-identity matches to be incorperated into the phylogenetic analysis. An Escherichia coli RpoB protein sequence (accession NP_418414.1) was included as an outgroup. FASTA sequences were exported onto a .txt file and converted into fasta format using a TXT to FASTA online converter tool (https://sciencecodons.com/tools/txt-to-fasta-converter/).

4.9 Protein Multiple Sequence Alignment
The protein alignment was undertaken on the Univeristy of Bristol High-Performance Computing Environment. Clustal Omega 1.2.4 was chosen for high accuracy and computational efficiency.

On BluePebble (HPC Environment), the module was loaded using

```
module load clustal-omega/1.2.4-skoy
```

The alignment was generated using 
```
clustalo -i Proteins.fasta \
         -o Project_A.fasta \
         --outfmt=fasta \
         --force
```

4.10 Phylogenetic Reconstruction

The protein alignment was then imported into R using th Biostrings package, and sequence lengths were checked to ensure succsessful alignment.

```{r}
library(Biostrings)

# Read aligned protein sequences
alignment <- readAAStringSet("Project_A.fasta")

# Check sequence lengths
table(width(alignment))
```

The alignment was then converted into a phyDat object using the phangorn package. Maximum Likelihood (ML) evolutionary distances were calculated using diet.ml(), which were used to construct a neighbour joining tree.

```{r}
library(phangorn)
library(ape)

pdat <- phyDat(as.matrix(alignment), type = "AA")

dm <- dist.ml(pdat)

nj_tree <- NJ(dm)

plot(nj_tree, cex = 0.6, no.margin = TRUE,
     type = "unrooted", lab4ut = "axial")
```

Substitution model selection was done using the phangorn modelTest() function, evauluating WAG, LG, JTT, Dayhoff, VT and BLOSUM62.

```{r}
mt <- modelTest(
  pdat,
  tree = nj_tree,
  model = c("WAG", "LG", "JTT", "Dayhoff", "VT", "BLOSUM62"),
  G = TRUE,
  I = TRUE,
  multicore = FALSE
)

mt
```
From this, LG+G(4) was identified as the best fitting model achieving the owest AIC (29,790.80) and AICc (29,794.18). It was therefore used in the subsequent maximum-likelihood phylogenetic analysis.

```{r}
fit <- pml(nj_tree, data = pdat)

fitLG <- optim.pml(
  fit,
  model = "LG",
  optGamma = TRUE,
  optInv = FALSE,
  rearrangement = "NNI"
)

rooted_LGtree <- root(
  fitLG$tree,
  outgroup = OG,
  resolve.root = TRUE
)

plot(rooted_LGtree, cex = 0.6, no.margin = TRUE)
```
Bootstrap analysis was performed to assess the reliability of the inferrred phylogenetic relatioships. 100 bootstraps were perfomed using the bootstrap.pml() function from the phangorn package. These were then mapped onto the rooted maximum likelihood tree.

```{r}
bs_LG <- bootstrap.pml(fitLG, bs = 100, multicore = FALSE, optNni = TRUE, control = pml.control(trace = 0))

plotBS(rooted_LGtree, bs_LG, p = 0, type = "phylogram", digits = 2, cex = 0.6)
```

4.11

Cluster 2 was found to contain _staphylococcus aureus_, the only bacterium identified to be associated with food poisoning. In order to elucidate the outlets from which this was found, the following code was run:

```{r}
cluster_2 <- pcoa_df %>%
  filter(Clusters == 2)

table(cluster_2$Outlet)
```

This identified that outlets 1 and 2 had 9 and 8 isolates in cluster 2 respectively. Therefore implicating these sources as potential roots of the food poisoning outbreak.


















