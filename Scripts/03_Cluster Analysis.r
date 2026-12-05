```{r}
install.packages("ape")
library(ape)
library(Biostrings)
library(phangorn)
```

```{r}
alignment <- readDNAStringSet("aligned_sequences.fasta")
length(alignment)
width(alignment)
```


```{r}
alignment_dna <- as.DNAbin(as.matrix(alignment))

```


```{r}
jc_dist <- ape::dist.dna(alignment_dna, model = "JC69")
```

```{r}
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)
```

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



```{r}
mydist <- as.matrix(jc_dist)

clusters <- pcoa_df$Clusters
names(clusters) <- pcoa_df$Sequence

clust.medoid <- function(i, distmat, clusters) {

  ind <- clusters == i

  if (sum(ind) <= 1) {
    return(names(clusters)[ind])
  } else {
    return(names(which.min(rowSums(distmat[ind, ind, drop = FALSE]))))
  }
}
representatives <- sapply(unique(clusters),clust.medoid, mydist,clusters)
representatives
```
