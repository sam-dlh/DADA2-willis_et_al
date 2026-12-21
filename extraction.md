extraction
================
2026-12-20

## extraction des données de l’article

``` r
projet <- "PRJNA506220"
url <- paste0("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=", projet,
              "&result=read_run&fields=run_accession,sample_alias,library_name,read_count,fastq_ftp&format=tsv")
infos <- read.delim(url)
write.csv(infos, "infos_echantillons.csv", row.names = FALSE)
head(infos)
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

``` r
nrow(infos)
```

    ## [1] 48

``` r
options(timeout = 1200)
infos$region <- ifelse(grepl("^16SV4", infos$sample_alias), "V4V5", "V6V8")
table(infos$region)
```

    ## 
    ## V4V5 V6V8 
    ##   24   24

``` r
write.csv(infos, "infos_echantillons.csv", row.names = FALSE)

for (i in seq_len(nrow(infos))) {
  dossier <- file.path("data", infos$region[i])
  dir.create(dossier, recursive = TRUE, showWarnings = FALSE)
  for (l in strsplit(infos$fastq_ftp[i], ";")[[1]]) {
    dest <- file.path(dossier, basename(l))
    essai <- 0
    while (!file.exists(dest) && essai < 5) {
      essai <- essai + 1
      tmp <- paste0(dest, ".part")
      ok <- tryCatch(download.file(paste0("https://", l), tmp, mode = "wb") == 0,
                     error = function(e) FALSE)
      if (ok) file.rename(tmp, dest) else { unlink(tmp); Sys.sleep(5) }
    }
  }
}
```
