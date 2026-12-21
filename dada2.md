dada2_WILLIS
================
2026-12-20

# Région V4-V5

Getting ready

``` r
library(dada2)
```

    ## Le chargement a nécessité le package : Rcpp

``` r
path <- "data/V4V5"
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
mergers <- readRDS("mergers_V4V5.rds")
seqtab.nochim <- readRDS("seqtab_nochim_V4V5.rds")
track <- readRDS("track_V4V5.rds")
taxa <- readRDS("taxa_V4V5.rds")
head(track)
```

    ##            input filtered denoisedF denoisedR merged nonchim
    ## SRR8216001 25902    20840     20217     20277  16508   15085
    ## SRR8216002 36950    29316     28407     28404  20087   18719
    ## SRR8216003 52932    43611     42083     42627  31268   23417
    ## SRR8216004 30864    24139     23350     23439  18043   15383
    ## SRR8216005 42942    34735     33437     33833  24929   19439
    ## SRR8216006 30689    24710     24061     24114  17957   15221

## Reads quality profiles

``` r
plotQualityProfile(fnFs[1:2])
```

    ## Warning: Removed 2 rows containing missing values or values outside the scale range
    ## (`geom_tile()`).

![](dada2_files/figure-gfm/unnamed-chunk-3-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:2])
```

    ## Warning: Removed 3 rows containing missing values or values outside the scale range
    ## (`geom_tile()`).

![](dada2_files/figure-gfm/unnamed-chunk-3-2.png)<!-- --> La qualité des
reads forwards baisse vers 250 et celle des reads reverse diminue vers
150. La région V4-V5 fait 412 pb. On coupe nos reads de sorte à avoir
une somme des deux lectures de 450 pb, ce qui permet d’avoir 38 bases de
chevauchement. Vers 200, la qualité moyenne des reads reverse est encore
de 25, ce qui représente entre 0,1% et 1% d’erreur, ce qui est
acceptable. On coupe donc les reads forward à 250, et les reverse à 200.
On retire aussi les amorces : 19 bases pour les forawrds (515F-Y), et 20
bases pour les reverses (926R).

## Filter and trim

``` r
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
trimLeft = c(19, 20), #pour enlever les amorces 
truncLen = c(250, 200), maxN = 0, maxEE = c(2, 2), truncQ = 2,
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

``` r
#afficher le graphique des plot errors enregistré
knitr::include_graphics("plotErrors_V4V5.png")
```

<img src="plotErrors_V4V5.png" alt="" width="870" />

Les erreurs observées (les points) suivent bien le modèle d’erreur (la
courbe noire). Le modèle décrit donc correctement les erreurs

## dereplication

``` r
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
# Name the derep-class objects by the sample names
names(derepFs) <- sample.names
names(derepRs) <- sample.names
```

## Sample inference

``` r
dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, multithread=TRUE)
```

``` r
dadaFs[[1]]
```

## Merge paired reads

``` r
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])
```

il y a 37 à 43 bases de chevauchement et aucun mismatch

## Construct sequence table

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]    24 10382

``` r
#inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
```

    ## 
    ##  231  309  332  354  360  362  363  364  365  366  367  368  369  370  371  372 
    ##    1    1    1    1    1    1    2    3   26  511   59  709  652 2300  289 1205 
    ##  373  374  375  376  377  378  379  380  381  383  384  385  386  388  389  390 
    ## 1573 1969  108  812  128    7    1    2    3    3    2    2    2    1    1    1 
    ##  392  393  396 
    ##    1    3    1

On a 24 échantillons, 10 382 ASVs, et des séquences entre 365 et 377 pb
(avec certaines séquences très courtes ou très longues qui seront
probablement éliminées aux chimères). On s’attendait à des séquences
proches de 373 pb puisque le fragment V4-V5 fait 412pb avec les amorces
et 373 pb sans les amorces (qu’on a retirées).

## Remove chimeras

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE, verbose = TRUE)
dim(seqtab.nochim)
sum(seqtab.nochim) / sum(seqtab)
```

On a donc 1523 ASVs, en conservant 81% des reads.

## Track reads through the pipeline

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
```

On perd des reads de manière modérée à chaque étape, donc les filtres ne
sont pas trop stricts.

## Assign taxonomy

``` r
taxa <- assignTaxonomy(seqtab.nochim, "data/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = 2)
saveRDS(taxa, "taxa_V4V5.rds")
taxa.print <- taxa
rownames(taxa.print) <- NULL
head(taxa.print)
```

Les ASVs sont classés jusqu’au genre.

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
seqtab.nochim <- readRDS("seqtab_nochim_V4V5.rds")
taxa <- readRDS("taxa_V4V5.rds")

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
    ## otu_table()   OTU Table:         [ 1523 taxa and 24 samples ]
    ## sample_data() Sample Data:       [ 24 samples by 1 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 1523 taxa by 6 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 1523 reference sequences ]

On a bien 1523 ASVs, 24 échantillons, la taxonomie sur 6 rangs et les
séquences.

On veut connaitre les inforsmations des fichiers pour déterminer les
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

On a les informations des échantillons dans le nom 16SV4 (ARNr 16S,
région V4-V5), HL pour la station, XXm pour la profondeur, L ou S pour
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
    ## SRR8216001  SRR8216001     HL6         20        L
    ## SRR8216002  SRR8216002     HL4         60        L
    ## SRR8216003  SRR8216003     HL4         60        S
    ## SRR8216004  SRR8216004     HL6          1        L
    ## SRR8216005  SRR8216005     HL6          1        S
    ## SRR8216006  SRR8216006     HL4         20        L
    ## SRR8216007  SRR8216007     HL4         20        S
    ## SRR8216008  SRR8216008     HL6         20        S
    ## SRR8216009  SRR8216009     HL4         40        L
    ## SRR8216010  SRR8216010     HL4         40        S
    ## SRR8216019  SRR8216019     HL6         50        S
    ## SRR8216020  SRR8216020     HL6         50        L
    ## SRR8216021  SRR8216021     HL6         80        S
    ## SRR8216022  SRR8216022     HL6         80        L
    ## SRR8216036  SRR8216036     HL4          1        L
    ## SRR8216037  SRR8216037     HL4          1        S
    ## SRR8216038  SRR8216038     HL2          1        L
    ## SRR8216039  SRR8216039     HL2          1        S
    ## SRR8216040  SRR8216040     HL2         20        L
    ## SRR8216041  SRR8216041     HL2         20        S
    ## SRR8216042  SRR8216042     HL2         40        L
    ## SRR8216043  SRR8216043     HL2         40        S
    ## SRR8216044  SRR8216044     HL2         80        L
    ## SRR8216045  SRR8216045     HL2         80        S

``` r
saveRDS(ps, "ps_V4V5.rds")
```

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

![](dada2_files/figure-gfm/unnamed-chunk-19-1.png)<!-- --> La station
HL2 est moins diversifiée que les station HL4 et HL6. La diversité tend
aussi à augmenter avec la profondeur.

### Ordination

``` r
set.seed(100)
# Transform data to proportions as appropriate for Bray-Curtis distances
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
```

    ## Run 0 stress 0.08815377 
    ## Run 1 stress 0.08815377 
    ## ... Procrustes: rmse 6.611105e-07  max resid 2.004737e-06 
    ## ... Similar to previous best
    ## Run 2 stress 0.08815377 
    ## ... Procrustes: rmse 2.230905e-06  max resid 4.566276e-06 
    ## ... Similar to previous best
    ## Run 3 stress 0.08815377 
    ## ... Procrustes: rmse 9.121917e-07  max resid 2.056806e-06 
    ## ... Similar to previous best
    ## Run 4 stress 0.08815377 
    ## ... Procrustes: rmse 4.758813e-06  max resid 1.633238e-05 
    ## ... Similar to previous best
    ## Run 5 stress 0.08815377 
    ## ... Procrustes: rmse 2.072561e-06  max resid 6.204641e-06 
    ## ... Similar to previous best
    ## Run 6 stress 0.08815377 
    ## ... Procrustes: rmse 1.283577e-06  max resid 3.066551e-06 
    ## ... Similar to previous best
    ## Run 7 stress 0.08815377 
    ## ... Procrustes: rmse 1.948675e-06  max resid 5.095429e-06 
    ## ... Similar to previous best
    ## Run 8 stress 0.08815377 
    ## ... Procrustes: rmse 1.255834e-06  max resid 2.978677e-06 
    ## ... Similar to previous best
    ## Run 9 stress 0.08815377 
    ## ... Procrustes: rmse 4.036786e-06  max resid 1.400309e-05 
    ## ... Similar to previous best
    ## Run 10 stress 0.08815377 
    ## ... Procrustes: rmse 3.103637e-06  max resid 7.093699e-06 
    ## ... Similar to previous best
    ## Run 11 stress 0.08815377 
    ## ... Procrustes: rmse 9.044915e-07  max resid 1.660409e-06 
    ## ... Similar to previous best
    ## Run 12 stress 0.08815377 
    ## ... Procrustes: rmse 2.177009e-06  max resid 5.579628e-06 
    ## ... Similar to previous best
    ## Run 13 stress 0.08815377 
    ## ... Procrustes: rmse 5.496118e-07  max resid 1.270432e-06 
    ## ... Similar to previous best
    ## Run 14 stress 0.08815377 
    ## ... Procrustes: rmse 2.458152e-06  max resid 5.365074e-06 
    ## ... Similar to previous best
    ## Run 15 stress 0.08815377 
    ## ... Procrustes: rmse 6.860336e-07  max resid 1.813767e-06 
    ## ... Similar to previous best
    ## Run 16 stress 0.08815377 
    ## ... Procrustes: rmse 1.094771e-06  max resid 3.232578e-06 
    ## ... Similar to previous best
    ## Run 17 stress 0.08815377 
    ## ... Procrustes: rmse 3.682244e-06  max resid 1.24322e-05 
    ## ... Similar to previous best
    ## Run 18 stress 0.08815377 
    ## ... Procrustes: rmse 1.638854e-06  max resid 5.710112e-06 
    ## ... Similar to previous best
    ## Run 19 stress 0.08815377 
    ## ... Procrustes: rmse 6.316757e-07  max resid 1.623944e-06 
    ## ... Similar to previous best
    ## Run 20 stress 0.08815377 
    ## ... Procrustes: rmse 1.934764e-06  max resid 6.033258e-06 
    ## ... Similar to previous best
    ## *** Best solution repeated 20 times

``` r
plot_ordination(ps.prop, ord.nmds.bray, color = "Station", shape = "Fraction", title = "Bray NMDS")
```

![](dada2_files/figure-gfm/unnamed-chunk-20-1.png)<!-- --> La fraction
(rond/triangles) sépare le plus les communauté, et ensuite la station
(couleurs) avec HL2 en haut, HL4 au milieu, HL6 en bas.

### Bar plot

On regarde la composition des 20 ASVs les plus abondants

``` r
top20 <- names(sort(taxa_sums(ps), decreasing = TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU / sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)
plot_bar(ps.top20, x = "Profondeur", fill = "Family") + facet_wrap(~ Station + Fraction, scales = "free_x")
```

![](dada2_files/figure-gfm/unnamed-chunk-21-1.png)<!-- --> NA correspond
aux chloroplastes, il n’avaient pas de famille ni de genre dans la
taxonomie, ils sont les plus abondants. Les flavobacteriaceae et les
Paracoccaceae dominent la fraction s.
