dada2_WILLIS
================
2026-12-20

# Région V6-V8

## Getting ready

``` r
library(dada2)
```

    ## Le chargement a nécessité le package : Rcpp

``` r
path <- "data/V6V8"
# Forward and reverse fastq filenames 
fnFs <- sort(list.files(path, pattern = "_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_2.fastq.gz", full.names = TRUE))
# Extract sample names
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
length(fnFs)
```

    ## [1] 24

``` r
# Résultats déjà calculés
# Pour ne pas relancer les étapes longues (pas assez de RAM)
errF <- readRDS("errF_V6V8.rds")
errR <- readRDS("errR_V6V8.rds")
mergers <- readRDS("mergers_V6V8.rds")
seqtab.nochim <- readRDS("seqtab_nochim_V6V8.rds")
track <- readRDS("track_V6V8.rds")
taxa <- readRDS("taxa_V6V8.rds")
head(track)
```

    ##            input filtered denoisedF denoisedR merged nonchim
    ## SRR8215998 25552    20626     19604     20267  16737   14484
    ## SRR8215999 41238    34550     32465     33928  27511   23509
    ## SRR8216000 25057    20369     19319     19961  15127   10984
    ## SRR8216011 28958    23655     22770     23067  19281   14333
    ## SRR8216012 13864    11577     10937     11305   9361    8348
    ## SRR8216013 38427    32378     31042     31805  25548   18749

## Reads quality profiles

``` r
plotQualityProfile(fnFs[1:2])
```

    ## Warning: Removed 2 rows containing missing values or values outside the scale range
    ## (`geom_tile()`).

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:2])
```

    ## Warning: Removed 2 rows containing missing values or values outside the scale range
    ## (`geom_tile()`).

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-3-2.png)<!-- --> La
qualité des reads forwards baisse vers 200 et celle des reads reverse
diminue vers 150, de manière similaire à la région V4-V5. La région
V6-V8 fait 438 pb amorces comprises. On coupe nos reads de sorte à avoir
une somme des deux lectures de 470 pb, ce qui permet d’avoir 32 bases de
chevauchement. On coupe donc les reads forward à 260, et les reverse à
210. On retire aussi les amorces : 17 bases pour les forwards (B969F),
et 17 bases pour les reverses (BA1406R).

## Filter and trim

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
trimLeft = c(17, 17), #pour enlever les amorces 
truncLen = c(260, 210), maxN = 0, maxEE = c(2, 2), truncQ = 2,
rm.phix = TRUE, compress = TRUE, multithread = FALSE)
head(out)
```

## learn error rates

``` r
errF <- learnErrors(filtFs, multithread=TRUE)
errR <- learnErrors(filtRs, multithread=TRUE)
```

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-6-1.png)<!-- --> Les
erreurs observées (les points) suivent bien le modèle d’erreur (la
courbe noire). Le modèle décrit donc correctement les erreurs.

## dereplication, sample inference, merge paired end

On réalise cette fois ces étapes un échantillon à la fois à cause du
manque de RAM.

``` r
dadaFs <- dadaRs <- mergers <- vector("list", length(sample.names))
names(dadaFs) <- names(dadaRs) <- names(mergers) <- sample.names
for (sam in sample.names) {
  cat("Traitement de", sam, "\n")
  derepF <- derepFastq(filtFs[sam])
  dadaFs[[sam]] <- dada(derepF, err = errF, multithread = TRUE)
  derepR <- derepFastq(filtRs[sam])
  dadaRs[[sam]] <- dada(derepR, err = errR, multithread = TRUE)
  mergers[[sam]] <- mergePairs(dadaFs[[sam]], derepF, dadaRs[[sam]], derepR)
  rm(derepF, derepR); gc()
}
saveRDS(mergers, "mergers_V6V8.rds")
```

## Construct sequence table

``` r
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                                                                                                                                                                               sequence
    ## 1   TGGGCTTAAATGTAGAGTGCTTTTACTGGAAACAGTATTTTCTTCGGACGCTCTACAAGGTGCTGCATGGCTGTCGTCAGCTCGTGCTGTGAGGTGTCGGGTTAAGTCCCATAACGAGCGCAACCCCTATCTTTAGTTGCTAGCAGGTCATGCTGAGGACTCTAAAGAGACTGCCGGTGCAAACCGTGAGGAAGGTGGGGATGACGTCAAGTCAGCACGGCCCTTACGTCCAGGGCTACACACGTGCTACAATGGTAGGTACAGAGGGCAGCTACTTGGTGACAAGATGCTAATCTCGAAAGCTTATCTCAGTTCGGATCGGAGTCTGAAACTCGACTCCGTGAAGCTGGAATCGCTAGTAATCGCGTATCAGCAATGACGCGGTGAATACGTTCCCGGGCC
    ## 2  AAGGCTTGACATACTACAGATTTCTTTGAAAGAGGAAAGTGCCTTCGGGAATGTAGATACAGGTGGTGCATGGCTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGCAACCCTTATTTTTAGTTGCTAATTTATTTTAGGTTTTCTAGAAAGACTGCCGGTGACAAACCGGAGGAAGGTGAGGATGACGTCAAGTCAGCATGCCCCTTATGCCTTGGGCTACACACGTGCTACAATGGTTAAGACAAAGAGTTGCGAGCTCGCGAGAGTCAGCTAATCTCATAAACTTAGCCTAAGTTCGGATTGTAGGCTGCAACTCGCCTGCATGAAGTCGGAATCGCTAGTAATCGCTGGTCAGCCATACAGCGGTGAATCCGTTCCCGGGCC
    ## 3    AAGGCTTGACATACTACAAATTTCTTTGAGAAAGGAAAGTGCCTTCGGGAATGTAGATACAGGTGGTGCATGGCTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGCAACCCTTGTTTTTAGTTGCCAATTTATTGGGTTTTCTAGAAAGACTGCCGGTGACAAACCGGAGGAAGGTGAGGATGACGTCAAGTCAGCATGCCCCTTATGCCTTGGGCTACACACGTGCTACAATGGCTAAGACAAAGAGTTGCGAACTTGCGAAAGTCAGCTAATCTCATAAACTTAGCCCAAGTTCGGATTGTAGGCTGCAACTCGCCTGCATGAAGTCGGAATCGCTAGTAATCGCTGGTCAGCCATACAGCGGTGAATCCGTTCCCGGGCC
    ## 4 AGGGCTTGACATGTCACAAATCTTCCTGAAAGGGAAGAGTGCCTTCGGGAATGTGAACACAGGTGGTGCATGGCTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGTAACCCTTGTCTTTAGTTGCCATCATTTAGTTGGGCACTTTAAAGAGACTGCCGGTGATAAACCGGAGGAAGGTGAGGACGACGTCAAGTCAGCATGCCCCTTACGCCCTGGGCTACACACGTACTACAATGGCCGAGACAAAGAGTCGCAAGTTTGCAAAGACAAGCTAATCTCATAAACTCGGTCTCAGTTCGGATTGTAGGCTGCAACTCGCCTACATGAAGTTGGAATCGCTAGTAATCGCCGGTCAGCTATACGGCGGTGAATCCGTTCCCGGGCC
    ## 5   AGGGCTTAAATGTAGCTGGACAGATTTAGAAATAGATCCTCCTTCGGGCTAGTTACAAGGTGCTGCATGGTTGTCGTCAGCTCGTGCCGTGAGGTGTCAGGTTAAGTCCTATAACGAGCGCAACCCCTGTTGTTAGTTGCCAGCGAGTCATGTCGGGAACTCTAACAAGACTGCCAGTGCAAACTGTGAGGAAGGTGGGGATGACGTCAAATCATCACGGCCCTTACGTCCTGGGCCACACACGTGCTACAATGGCCGGTACAGAGAGCAGCCACTACGCGAGTAGGAGCGAATCTTTAAAACCGGTCTCAGTTCGGATCGGAGTCTGCAACTCGACTCCGTGAAGCTGGAATCGCTAGTAATCGCATATCAGCCATGATGCGGTGAATACGTTCCCGGGCC
    ## 6    AAGGCTTGACATACTACAAGTTTCTTTGAGAAAGGAAAGTGCCTTCGGGAATGTAGATACAGGTGGTGCATGGCTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGCAACCCTTGTTTTTAGTTGCCAATTTATTGGGTTTTCTAGAAAGACTGCCGGTGACAAACCGGAGGAAGGTGAGGATGACGTCAAGTCAGCATGCCCCTTATGTCTTGGGCTACACACGTGCTACAATGGCTAAGACAAAGAGTTGCGAACTTGCGAAAGTCAGCTAATCTCATAAACTTAGCCCAAGTTCGGATTGTAGGCTGCAACTCGCCTGCATGAAGTCGGAATCGCTAGTAATCGCTGGTCAGCCATACAGCGGTGAATCCGTTCCCGGGCC
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1      1329       1       1     34         0      0      1   TRUE
    ## 2       924       2       3     33         0      0      1   TRUE
    ## 3       876       3       2     35         0      0      2   TRUE
    ## 4       679       4       4     32         0      0      1   TRUE
    ## 5       644       5       6     34         0      0      1   TRUE
    ## 6       539       7       5     35         0      0      2   TRUE

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]    24 12662

``` r
table(nchar(getSequences(seqtab)))
```

    ## 
    ##  288  301  348  353  355  362  363  365  372  374  375  376  377  378  379  380 
    ##    1    1    2    2    1    1    1    1    4    2    2    1    3   61   65  314 
    ##  381  382  383  384  385  386  387  388  389  390  391  392  393  394  395  396 
    ##  191  114  318  109  397   91  265   24    8   19   13   19   53   27  184  742 
    ##  397  398  399  400  401  402  403  404  405  406  407  408  409  410  411  412 
    ##  459   26  206  112  771 2931  590  563 1084 1479  345  275  533  103   65   13 
    ##  413  414  415  416  417  419  421  423  424 
    ##   11   22    6   22    1    2    4    1    2

il y a 32 à 35 bases de chevauchement et aucun mismatch. On a 24
échantillons et 12 662 ASVs. Les séquences font entre 380 et 410 pb,
proches des 404 pb attendus (V6-V8 sans amorces).

## Remove chimeras

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim) / sum(seqtab)
saveRDS(seqtab.nochim, "seqtab_nochim_V6V8.rds")
```

On a donc 1886 ASVs, en conservant environ 80,9% des reads.

## Track reads through the pipeline

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

On perd des reads de manière modérée à chaque étape, donc les filtres ne
sont pas trop stricts. Néanmoins, on perd une plus grosse proportion de
reads qu’avec V4-V5, dû au chevauchement qui est plus court.

## Assign taxonomy

``` r
taxa <- assignTaxonomy(seqtab.nochim, "data/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = 2)
saveRDS(taxa, "taxa_V6V8.rds")
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)
```

Les ASVs sont assignés jusqu’au genre.

## Philoseq

``` r
library(phyloseq); packageVersion("phyloseq")
```

    ## [1] '1.58.0'

``` r
library(Biostrings); packageVersion("Biostrings")
```

    ## Le chargement a nécessité le package : BiocGenerics

    ## Le chargement a nécessité le package : generics

    ## 
    ## Attachement du package : 'generics'

    ## Les objets suivants sont masqués depuis 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attachement du package : 'BiocGenerics'

    ## Les objets suivants sont masqués depuis 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## L'objet suivant est masqué depuis 'package:utils':
    ## 
    ##     data

    ## Les objets suivants sont masqués depuis 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, scale, sequence, table,
    ##     tapply, transform, unique, unsplit, which.max, which.min

    ## Le chargement a nécessité le package : S4Vectors

    ## Le chargement a nécessité le package : stats4

    ## 
    ## Attachement du package : 'S4Vectors'

    ## L'objet suivant est masqué depuis 'package:utils':
    ## 
    ##     findMatches

    ## Les objets suivants sont masqués depuis 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Le chargement a nécessité le package : IRanges

    ## 
    ## Attachement du package : 'IRanges'

    ## L'objet suivant est masqué depuis 'package:phyloseq':
    ## 
    ##     distance

    ## L'objet suivant est masqué depuis 'package:grDevices':
    ## 
    ##     windows

    ## Le chargement a nécessité le package : XVector

    ## Le chargement a nécessité le package : Seqinfo

    ## 
    ## Attachement du package : 'Biostrings'

    ## L'objet suivant est masqué depuis 'package:base':
    ## 
    ##     strsplit

    ## [1] '2.82.0'

``` r
library(ggplot2); packageVersion("ggplot2")
```

    ## [1] '4.0.5'

``` r
seqtab.nochim <- readRDS("seqtab_nochim_V6V8.rds")
taxa <- readRDS("taxa_V6V8.rds")

#tableau de description des échantillons
samdf <- data.frame(Echantillon = rownames(seqtab.nochim))
rownames(samdf) <- rownames(seqtab.nochim)

ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE),
               sample_data(samdf), tax_table(taxa))

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 1886 taxa and 24 samples ]
    ## sample_data() Sample Data:       [ 24 samples by 1 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 1886 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 1886 reference sequences ]

On a bien 1886 ASVs, 24 échantillons, la taxonomie sur 6 rangs et les
séquences.

On veut connaitre les informations des fichiers pour déterminer les
colonnes utiles au tableau samdf

``` r
head(read.csv("infos_echantillons.csv"))
```

    ##   run_accession    sample_alias    library_name read_count
    ## 1    SRR8216004   16SV4_HL6_1mL   16SV4_HL6_1mL      30864
    ## 2    SRR8216006  16SV4_HL4_20mL  16SV4_HL4_20mL      30689
    ## 3    SRR8216007  16SV4_HL4_20mS  16SV4_HL4_20mS      40580
    ## 4    SRR8216012  16SV6_HL4_1m_L  16SV6_HL4_1m_L      13864
    ## 5    SRR8216015 16SV6_HL2_40m_S 16SV6_HL2_40m_S      24380
    ## 6    SRR8216018 16SV6_HL2_80m_S 16SV6_HL2_80m_S      23298
    ##                                                                                                                                           fastq_ftp
    ## 1 ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/004/SRR8216004/SRR8216004_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/004/SRR8216004/SRR8216004_2.fastq.gz
    ## 2 ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/006/SRR8216006/SRR8216006_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/006/SRR8216006/SRR8216006_2.fastq.gz
    ## 3 ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/007/SRR8216007/SRR8216007_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/007/SRR8216007/SRR8216007_2.fastq.gz
    ## 4 ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/002/SRR8216012/SRR8216012_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/002/SRR8216012/SRR8216012_2.fastq.gz
    ## 5 ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/005/SRR8216015/SRR8216015_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/005/SRR8216015/SRR8216015_2.fastq.gz
    ## 6 ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/008/SRR8216018/SRR8216018_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR821/008/SRR8216018/SRR8216018_2.fastq.gz
    ##   region
    ## 1   V4V5
    ## 2   V4V5
    ## 3   V4V5
    ## 4   V6V8
    ## 5   V6V8
    ## 6   V6V8

On a les informations des échantillons dans le nom 16SV6 (ARNr 16S,
région V6-V8), HL pour la station, XXm pour la profondeur, L ou S pour
la fraction de taille. On remplit donc l’objet ps avec ces informations.

``` r
infos <- read.csv("infos_echantillons.csv")
#on fait coincider chaque échantillon à sa ligne
i <- match(sample_names(ps), infos$run_accession)
if (anyNA(i)) i <- match(sample_names(ps), infos$sample_alias)
nom <- gsub("_", "", sub("^16SV[46]_", "", infos$sample_alias[i]))

#on définit le nouveau samdf
samdf$Station    <- substr(nom, 1, 3)
samdf$Profondeur <- as.integer(sub("m.*", "", substr(nom, 4, 99)))
samdf$Fraction   <- sub(".*m", "", nom)

sample_data(ps) <- sample_data(samdf)   # met le nouveau samdf dans ps
samdf
```

    ##            Echantillon Station Profondeur Fraction
    ## SRR8215998  SRR8215998     HL4         40        L
    ## SRR8215999  SRR8215999     HL4         60        L
    ## SRR8216000  SRR8216000     HL4         60        S
    ## SRR8216011  SRR8216011     HL6         80        S
    ## SRR8216012  SRR8216012     HL4          1        L
    ## SRR8216013  SRR8216013     HL6          1        S
    ## SRR8216014  SRR8216014     HL4          1        S
    ## SRR8216015  SRR8216015     HL2         40        S
    ## SRR8216016  SRR8216016     HL2         40        L
    ## SRR8216017  SRR8216017     HL2         80        L
    ## SRR8216018  SRR8216018     HL2         80        S
    ## SRR8216023  SRR8216023     HL2          1        S
    ## SRR8216024  SRR8216024     HL2          1        L
    ## SRR8216025  SRR8216025     HL2         20        S
    ## SRR8216026  SRR8216026     HL2         20        L
    ## SRR8216027  SRR8216027     HL4         40        S
    ## SRR8216028  SRR8216028     HL4         20        L
    ## SRR8216029  SRR8216029     HL6         80        L
    ## SRR8216030  SRR8216030     HL6         50        S
    ## SRR8216031  SRR8216031     HL6         50        L
    ## SRR8216032  SRR8216032     HL6         20        S
    ## SRR8216033  SRR8216033     HL6         20        L
    ## SRR8216034  SRR8216034     HL4         20        S
    ## SRR8216035  SRR8216035     HL6          1        L

### diversité alpha

On fait la diversité alpha avec une couleur par station et une forme par
fraction de taille

``` r
plot_richness(ps, x = "Profondeur", measures = c("Shannon", "Simpson"),
              color = "Station", shape = "Fraction")
```

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-15-1.png)<!-- --> Comme
V4-V5, la station HL2 est moins diversifiée que les station HL4 et HL6.
La diversité tend aussi à augmenter avec la profondeur. Mais ici, la
fraction L est plus diversifié que la fraction S.

### Ordination

``` r
# Transform data to proportions as appropriate for Bray-Curtis distances
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
```

    ## Run 0 stress 0.07890031 
    ## Run 1 stress 0.07890031 
    ## ... New best solution
    ## ... Procrustes: rmse 6.956009e-06  max resid 2.832119e-05 
    ## ... Similar to previous best
    ## Run 2 stress 0.1879578 
    ## Run 3 stress 0.07890031 
    ## ... New best solution
    ## ... Procrustes: rmse 5.787589e-06  max resid 2.277843e-05 
    ## ... Similar to previous best
    ## Run 4 stress 0.07890032 
    ## ... Procrustes: rmse 2.350066e-05  max resid 9.839063e-05 
    ## ... Similar to previous best
    ## Run 5 stress 0.07890031 
    ## ... Procrustes: rmse 2.551754e-06  max resid 1.057697e-05 
    ## ... Similar to previous best
    ## Run 6 stress 0.07890032 
    ## ... Procrustes: rmse 3.420615e-05  max resid 0.000144886 
    ## ... Similar to previous best
    ## Run 7 stress 0.07890033 
    ## ... Procrustes: rmse 2.171696e-05  max resid 8.50289e-05 
    ## ... Similar to previous best
    ## Run 8 stress 0.0789351 
    ## ... Procrustes: rmse 0.01304121  max resid 0.04526997 
    ## Run 9 stress 0.0789351 
    ## ... Procrustes: rmse 0.0130377  max resid 0.04526445 
    ## Run 10 stress 0.0789351 
    ## ... Procrustes: rmse 0.0130374  max resid 0.04526155 
    ## Run 11 stress 0.07893515 
    ## ... Procrustes: rmse 0.01302197  max resid 0.0452307 
    ## Run 12 stress 0.07890031 
    ## ... Procrustes: rmse 1.444071e-05  max resid 6.087342e-05 
    ## ... Similar to previous best
    ## Run 13 stress 0.0789351 
    ## ... Procrustes: rmse 0.01303789  max resid 0.04526158 
    ## Run 14 stress 0.07890031 
    ## ... Procrustes: rmse 1.004768e-05  max resid 4.250021e-05 
    ## ... Similar to previous best
    ## Run 15 stress 0.0789351 
    ## ... Procrustes: rmse 0.01304101  max resid 0.04526872 
    ## Run 16 stress 0.07890031 
    ## ... Procrustes: rmse 5.188519e-06  max resid 1.934276e-05 
    ## ... Similar to previous best
    ## Run 17 stress 0.0789351 
    ## ... Procrustes: rmse 0.01303716  max resid 0.04526182 
    ## Run 18 stress 0.0789351 
    ## ... Procrustes: rmse 0.01303949  max resid 0.04526099 
    ## Run 19 stress 0.07893515 
    ## ... Procrustes: rmse 0.01303771  max resid 0.04526171 
    ## Run 20 stress 0.07890032 
    ## ... Procrustes: rmse 3.149143e-05  max resid 0.0001332817 
    ## ... Similar to previous best
    ## *** Best solution repeated 9 times

``` r
plot_ordination(ps.prop, ord.nmds.bray, color = "Station", shape = "Fraction", title = "Bray NMDS")
```

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-16-1.png)<!-- --> Les
fractions (ronds à gauche / triangles à droite) n’ont pas les mêmes
communautés, et ensuite la station (couleurs) divise aussi les
communautés avec HL2 en haut, HL4 au milieu, HL6 en bas. On a un
triangle HL2 très excentré à droite. Il se peut que ce soit
l’échantillon le plus profond. On vérifie :

``` r
set.seed(100) #pour fixer le hasard
ord.nmds.bray$stress
```

    ## [1] 0.07890031

``` r
plot_ordination(ps.prop, ord.nmds.bray, color = "Station", shape = "Fraction", label = "Profondeur")
```

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-17-1.png)<!-- --> Les
échantillons excentrés sont effectivement les plus profonds : les
communautés sont aussi séparées selon la fraction de taille, même si cet
effet est moins marqué. Le stress, de 0,79, montre que le graphique est
fiable (inférieur à 0,1).

### Bar plot

On regarde la composition des 20 ASVs les plus abondants

``` r
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU / sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)
plot_bar(ps.top20, x = "Profondeur", fill = "Family") + facet_wrap(~ Station + Fraction, scales = "free_x")
```

![](dada2_V6-V8_files/figure-gfm/unnamed-chunk-18-1.png)<!-- --> Clade I
correspond aux Pelagibacterales. Elles sont très présentes dans la
fraction S. NA chloroplastes, il n’avaient pas de famille ni de genre
dans la taxonomie, ils sont plutôt présents en fraction L HL2. Les
flavobacteriaceae sont très présents en fraction S aux stations HL4 et
HL6, et en profondeur dans la station HL2. Les Paracoccaceae sont aussi
très présents dans la fraction s des stations HL2 et HL4, moins dans la
station HL6.
