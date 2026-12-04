---
title: "AMD core microbes, calculations"
date: "2026-12-04"
output: 
  html_document: 
    keep_md: true
---

# Core microbes: calculations

files here are savedto disk and read by `core_plots.Rmd` 


requires:
  `../manysearch/SRR*_k21.csv` and `../manysearch/SRR*_k31.csv` (raw manysearch output, one file per metagenome per ksize)
  
generates:
  `../manysearch/manysearch_k21_min_ih3.rds`, `../manysearch/manysearch_k31_min_ih3.rds` 
    (slim hits table per ksize, R binary format, rebuilt only when stale)
  `./core_prevalence/prevalence_table.csv`
  `./core_prevalence/core_counts.csv`
  `./core_prevalence/core_species_min_ih20_min_freq90.csv`
  `./core_prevalence/calc_params.csv`



## k21 and k31 are separate analyses

Each ksize in `ksizes` is run on its own, start to finish: its own SRR files, its own slim hits table, its own `n_metag` (denominator). Nothing from one ksize is used in the other. The results are only stacked at the end, with a `ksize` column, so every output CSV has rows for both.

## Build filter

The raw SRR CSVs total about 4 GB, mostly weak hits (1–2 ih). The build step keeps only rows with `intersect_hashes >= build_min_ih` (3). No genome is dropped for being in few metagenomes, so a genome abundant in just one or two samples is kept.


``` r
knitr::opts_chunk$set(echo = TRUE)
library(tidyverse)
```

## Parameters


``` r
ksizes <- c(21) 
#ksizes <- c(21, 31)   # k-mer sizes to analyze; each is a separate analysis (SRR..._k21.csv, SRR..._k31.csv)

# build (slim hits table)
build_min_ih <- 3    # smallest min_ih any analysis will use; rows below this are dropped at build

# analysis (same cutoffs for every ksize)
min_ih_cuts   <- c(3, 10, 20, 50, 75)                # every min_ih the plots can use
min_freq_cuts <- c(0.80, 0.85, 0.90, 0.95, 0.999)    # every prevalence cutoff the plots can use
levels        <- c("species", "genus")

# core species list written to file
list_min_ih   <- 20
list_min_freq <- 0.90

stopifnot(all(min_ih_cuts >= build_min_ih),
          list_min_ih %in% min_ih_cuts, list_min_freq %in% min_freq_cuts)

in_dir  <- "../manysearch"
out_dir <- "./core_prevalence"

level_col <- c(species = "species_name", genus = "genus_name")   # level -> column holding that taxon

# check every ksize has SRR files before starting the slow part
for (ksize in ksizes) {
  n_files <- length(list.files(in_dir, pattern = sprintf("^SRR.*_k%d\\.csv$", ksize)))
  cat(n_files, sprintf("SRR*_k%d csvs in", ksize), in_dir, "\n")
  if (n_files == 0) stop(sprintf("No SRR*_k%d.csv files. Remove %d from ksizes or add the files.", ksize, ksize))
}
```

```
## 103 SRR*_k21 csvs in ../manysearch
```

``` r
cat("Build:     min_ih >=", build_min_ih, "\n")
```

```
## Build:     min_ih >= 3
```

``` r
cat("min_ih:   ", paste(min_ih_cuts, collapse = ", "), "\n")
```

```
## min_ih:    3, 10, 20, 50, 75
```

``` r
cat("min_freq: ", paste(min_freq_cuts, collapse = ", "), "\n")
```

```
## min_freq:  0.8, 0.85, 0.9, 0.95, 0.999
```

``` r
cat("Levels:   ", paste(levels, collapse = ", "), "\n")
```

```
## Levels:    species, genus
```

## 1. Run each ksize separately: build, taxa, prevalence, diagnostics

One pass of the loop per ksize. Inside it, everything (files, hits, `n_metag`) belongs to that ksize only. At the end of each pass, only two small things are kept: that ksize's prevalence table and a one-row parameter record. The big `hits` table is deleted before the next ksize starts.

Steps inside each pass:

- **1a. Build or load the slim hits table.** Rebuilt if the `.rds` file is missing, or if any `SRR*_k<ksize>.csv` is newer than it. Changing `build_min_ih` changes the file name, which also triggers a rebuild. Deleting an SRR does not trigger one, so `touch ../manysearch/SRR*_k<ksize>.csv` afterward. Each SRR CSV is read once, only 3 columns, and filtered right away.
- **1b. Add `species_name` and `genus_name`.** Names are parsed once per genome, then joined, instead of once per row.
- **1c. Prevalence.** For each `min_ih` and level: keep hits with `intersect_hashes >= min_ih`, count distinct metagenomes per taxon (`n_present`), and compute `freq = n_present / n_metag`, using this ksize's `n_metag`.
- **1d. Diagnostics** for this ksize.


``` r
prevalence_by_k <- list()   # one prevalence table per ksize, stacked after the loop
params_by_k     <- list()   # one row of run details per ksize

for (ksize in ksizes) {
  cat("\n==================== k", ksize, " ====================\n", sep = "")

  # files for THIS ksize only
  hits_file <- file.path(in_dir, sprintf("manysearch_k%d_min_ih%d.rds", ksize, build_min_ih))
  srr_files <- list.files(in_dir, pattern = sprintf("^SRR.*_k%d\\.csv$", ksize), full.names = TRUE)
  n_metag   <- length(srr_files)   # denominator for this ksize: every metagenome, even ones with no hits

  # ======================= 1a. Build or load the slim hits table =======================
  # ---- Decide whether to rebuild ----------------------------------------------
  # Rebuild the slim hits table if EITHER:
  #   (a) it doesn't exist yet, OR
  #   (b) any raw SRR csv was modified after the slim file was last saved
  #       (e.g. you re-ran manysearch or added a new metagenome).
  # file.mtime() = "last modified" time of a file.
  # any(...) is TRUE if at least one SRR file is newer than hits_file.
  # || only evaluates the right side if the left is FALSE, so file.mtime(hits_file)
  # is never called on a file that doesn't exist.
  need_build <- !file.exists(hits_file) || any(file.mtime(srr_files) > file.mtime(hits_file))

  if (need_build) {
    # ---- Slow path: read every raw SRR csv ------------------------------------
    t0 <- Sys.time()                     # start a timer to report build time at the end

    # Empty list with one slot per metagenome. Each slot will hold that
    # metagenome's filtered hits. Filling a pre-sized list is faster than
    # growing a data frame row by row.
    pieces <- vector("list", n_metag)

    # seq_along(srr_files) = 1, 2, ..., n_metag (one loop per SRR file)
    for (i in seq_along(srr_files)) {
      pieces[[i]] <- read_csv(srr_files[i],
                              # read only the 3 columns we need; skipping the rest
                              # saves a lot of memory and time on big files
                              col_select = c(query_name, match_name, intersect_hashes),
                              # declare column types up front ("c" = character,
                              # "d" = number) so readr doesn't have to guess
                              col_types  = cols(query_name = "c", match_name = "c",
                                                intersect_hashes = "d"),
                              show_col_types = FALSE) %>%   # silence readr's column message
        # drop weak hits right away (ih < 3), so they never pile up in memory
        filter(intersect_hashes >= build_min_ih)
    }
    # At this point: pieces[[1]] = filtered hits from SRR file 1, pieces[[2]] = file 2, ...
    # Columns in each piece:
    #   query_name       = reference genome (GTDB name, includes taxonomy)
    #   match_name       = metagenome (SRR accession)
    #   intersect_hashes = shared hashes between that genome and that metagenome

    # Stack all pieces into one long table (one row per genome x metagenome hit)
    hits <- bind_rows(pieces)
    rm(pieces)                           # free the memory used by the separate pieces

    # ---- Save the slim table ---------------------------------------------------
    # Write to a temporary name first, then rename it. If R crashes mid-write,
    # only the .tmp file is left half-written; hits_file is never a broken file
    # that would look "up to date" on the next run.
    tmp <- paste0(hits_file, ".tmp")
    saveRDS(hits, tmp, compress = FALSE)   # uncompressed: bigger on disk, much faster to load
    file.rename(tmp, hits_file)            # the rename is near-instant, so it's all-or-nothing

    # ---- Report what was built -------------------------------------------------
    # Number of distinct reference genomes with at least one hit >= build_min_ih
    cat(sprintf("%d genomes with >= %d ih in any metagenome\n",
                n_distinct(hits$query_name), build_min_ih))
    # Row count (with commas), full path of the saved file, and minutes elapsed
    cat(format(nrow(hits), big.mark = ","), "rows written to", normalizePath(hits_file),
        "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

  } else {
    # ---- Fast path: slim table is up to date, just load it --------------------
    hits <- readRDS(hits_file)
    # Report the file path, when it was last built, and how many rows it has
    cat(sprintf('"%s" up to date (last built %s), loaded %s rows\n',
                normalizePath(hits_file), format(file.mtime(hits_file), "%Y-%m-%d %H:%M"),
                format(nrow(hits), big.mark = ",")))
  }

  # ======================= 1b. Add species_name and genus_name =========================
  # parse names once per genome (not once per row), then join onto hits
  genome_key <- tibble(query_name = unique(hits$query_name)) %>%
    mutate(species_name = word(str_trim(query_name), 2, 3),   # e.g. "s__Prevotella sp900548195"
           genus_name   = word(str_trim(query_name), 2))      # e.g. "s__Prevotella"

  hits <- left_join(hits, genome_key, by = "query_name")

  cat(nrow(genome_key), "genomes,",
      n_distinct(genome_key$species_name), "species,",
      n_distinct(genome_key$genus_name), "genera\n")
  cat(n_distinct(hits$match_name), "of", n_metag, "metagenomes have hits\n")

  # ======================= 1c. Prevalence =============================================
  t0 <- Sys.time()
  prevalence_list <- list()   # one table per min_ih x level, stacked below

  for (m in min_ih_cuts) {          # 3, 10, 20, 50, 75
    for (lev in levels) {           # "species", "genus"
      taxon_col <- level_col[[lev]] # "species_name" or "genus_name"

      one <- hits %>%
        filter(intersect_hashes >= m) %>%                      # hits that meet this min_ih
        distinct(taxon = .data[[taxon_col]], match_name) %>%   # one row per taxon x metagenome
        count(taxon, name = "n_present") %>%                   # metagenomes each taxon is in
        mutate(freq   = n_present / n_metag,                   # prevalence, 0-1 (this ksize's n_metag)
               min_ih = m,
               level  = lev,
               method = "strict only")

      prevalence_list[[length(prevalence_list) + 1]] <- one
    }
  }

  # this ksize's prevalence table, with a ksize column in front
  prevalence_k <- bind_rows(prevalence_list) %>%
    mutate(ksize = ksize) %>%
    select(ksize, level, method, min_ih, taxon, n_present, freq)

  cat(format(nrow(prevalence_k), big.mark = ","), "prevalence rows, computed in",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "seconds\n")

  # ======================= 1d. Diagnostics ============================================
  cat("\nDenominator check (freq should never exceed 1)\n")
  cat("  n_metag:", n_metag, "| metagenomes with hits:", n_distinct(hits$match_name),
      "| freq range:", paste(round(range(prevalence_k$freq), 3), collapse = " to "), "\n")

  cat("\nName parsing\n")
  cat("  NA species_name:", sum(is.na(genome_key$species_name)),
      "| NA genus_name:", sum(is.na(genome_key$genus_name)), "\n")
  writeLines(paste("   ", head(genome_key$query_name, 5)))

  cat("\nMost reference genomes per species (pooling inflates prevalence for these)\n")
  genome_key %>% count(species_name, sort = TRUE, name = "n_genomes") %>% head(10) %>% print()

  cat("\nHits by ih bin\n")
  hits %>% count(ih_bin = cut(intersect_hashes, c(build_min_ih - 1, 9, 19, 49, 74, Inf))) %>% print()

  # ======================= keep the small results, drop the big table ==================
  prevalence_by_k[[as.character(ksize)]] <- prevalence_k
  params_by_k[[as.character(ksize)]] <- tibble(
    ksize, n_metag, build_min_ih,
    source_file  = normalizePath(hits_file),
    source_mtime = format(file.mtime(hits_file), "%Y-%m-%d %H:%M:%S")
  )

  rm(hits, genome_key, prevalence_list, one, prevalence_k)   # free memory before the next ksize
  invisible(gc())
}
```

```
## 
## ==================== k21 ====================
## "/group/ctbrowngrp6/2026_hehouts_AMD/manysearch/manysearch_k21_min_ih3.rds" up to date (last built 2026-12-03 19:46), loaded 7,102,848 rows
## 140595 genomes, 140595 species, 29378 genera
## 103 of 103 metagenomes have hits
## 357,047 prevalence rows, computed in 9 seconds
## 
## Denominator check (freq should never exceed 1)
##   n_metag: 103 | metagenomes with hits: 103 | freq range: 0.01 to 1 
## 
## Name parsing
##   NA species_name: 0 | NA genus_name: 0 
##     GCA_022599775 s__Banduia sp022599775 singlehash
##     GCF_030504645 s__Neorhizobium oryzicola singlehash
##     GCA_036301425 s__Choladousia sp902363135 singlehash
##     GCA_022361325 s__Oleiphilus messinensis singlehash
##     GCF_003947555 s__Streptomyces chartreusis singlehash
## 
## Most reference genomes per species (pooling inflates prevalence for these)
## # A tibble: 10 × 2
##    species_name                   n_genomes
##    <chr>                              <int>
##  1 s__0-14-0-10-38-17 sp002774085         1
##  2 s__0-14-0-20-30-16 sp002779075         1
##  3 s__0-14-0-20-30-16 sp903916665         1
##  4 s__0-14-0-20-34-12 sp002779065         1
##  5 s__0-14-0-20-34-12 sp038046645         1
##  6 s__0-14-0-20-40-13 sp002774285         1
##  7 s__0-14-0-20-44-26 sp002779055         1
##  8 s__0-14-0-20-45-22 sp002774355         1
##  9 s__0-14-0-20-45-22 sp028719225         1
## 10 s__0-14-0-20-45-22 sp041645495         1
## 
## Hits by ih bin
## # A tibble: 5 × 2
##   ih_bin         n
##   <fct>      <int>
## 1 (2,9]    5675384
## 2 (9,19]   1118811
## 3 (19,49]   242066
## 4 (49,74]    15579
## 5 (74,Inf]   51008
```

## 2. Stack the ksizes


``` r
prevalence_table <- bind_rows(prevalence_by_k) %>%
  select(taxon, n_present, freq, level, ksize, min_ih, method) %>%   # column order
  arrange(desc(n_present), taxon)                                    # most prevalent first, then A-Z

calc_params <- bind_rows(params_by_k) %>%
  mutate(min_ih_cuts   = paste(min_ih_cuts, collapse = ";"),
         min_freq_cuts = paste(min_freq_cuts, collapse = ";"),
         levels        = paste(levels, collapse = ";"),
         computed      = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

rm(prevalence_by_k, params_by_k)

prevalence_table %>% count(ksize, level, min_ih, name = "n_taxa") %>% print(n = Inf)
```

```
## # A tibble: 10 × 4
##    ksize level   min_ih n_taxa
##    <dbl> <chr>    <dbl>  <int>
##  1    21 genus        3  29378
##  2    21 genus       10  22897
##  3    21 genus       20  11518
##  4    21 genus       50   2458
##  5    21 genus       75   1822
##  6    21 species      3 140595
##  7    21 species     10 101137
##  8    21 species     20  37433
##  9    21 species     50   5768
## 10    21 species     75   4041
```

``` r
calc_params %>% select(ksize, n_metag) %>% print()
```

```
## # A tibble: 1 × 2
##   ksize n_metag
##   <dbl>   <int>
## 1    21     103
```

## 3. Core counts

Number of core taxa for every ksize × `min_ih` × `min_freq` × level. Each ksize is counted from its own rows only. The plots read this file.


``` r
core_counts <- prevalence_table %>%
  crossing(min_freq = min_freq_cuts) %>%
  group_by(ksize, level, method, min_ih, min_freq) %>%
  summarize(n_core = sum(freq >= min_freq), .groups = "drop") %>%
  # keep combinations with zero core taxa
  complete(ksize = ksizes, level = levels, method, min_ih = min_ih_cuts, min_freq = min_freq_cuts,
           fill = list(n_core = 0L))

core_counts %>%
  pivot_wider(names_from = min_freq, values_from = n_core, names_prefix = "min_freq_") %>%
  print(n = Inf)
```

```
## # A tibble: 10 × 9
##    ksize level   method      min_ih min_freq_0.8 min_freq_0.85 min_freq_0.9
##    <dbl> <chr>   <chr>        <dbl>        <int>         <int>        <int>
##  1    21 genus   strict only      3         9082          6544         3977
##  2    21 genus   strict only     10          237           153           76
##  3    21 genus   strict only     20           89            65           36
##  4    21 genus   strict only     50           42            26           10
##  5    21 genus   strict only     75           27            14            7
##  6    21 species strict only      3        11316          5766         2135
##  7    21 species strict only     10          347           204           80
##  8    21 species strict only     20          126            78           25
##  9    21 species strict only     50           43            20            3
## 10    21 species strict only     75           24             8            1
## # ℹ 2 more variables: min_freq_0.95 <int>, min_freq_0.999 <int>
```

## 4. Core species list

One list per ksize, stacked into one file with a `ksize` column.


``` r
core_species <- prevalence_table %>%
  filter(level == "species", min_ih == list_min_ih, freq >= list_min_freq) %>%
  rename(species_name = taxon) %>%
  arrange(ksize, desc(freq))

cat("Core species at min_ih", list_min_ih, "and min_freq", list_min_freq, "\n")
```

```
## Core species at min_ih 20 and min_freq 0.9
```

``` r
core_species %>% count(ksize, name = "n_core_species") %>% print()
```

```
## # A tibble: 1 × 2
##   ksize n_core_species
##   <dbl>          <int>
## 1    21             25
```

## 5. Write output files


``` r
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

core_species_file <- sprintf("core_species_min_ih%d_min_freq%d.csv",
                             list_min_ih, round(list_min_freq * 100))

outputs <- list(
  "prevalence_table.csv" = prevalence_table,
  "core_counts.csv"      = core_counts,
  "calc_params.csv"      = calc_params
)
outputs[[core_species_file]] <- core_species

for (f in names(outputs)) {
  p <- file.path(out_dir, f)
  write_csv(outputs[[f]], p)
  cat(sprintf('"%s" written (%s bytes)\n', normalizePath(p), format(file.size(p), big.mark = ",")))
}
```

```
## "/group/ctbrowngrp6/2026_hehouts_AMD/R/core_prevalence/prevalence_table.csv" written (25,354,331 bytes)
## "/group/ctbrowngrp6/2026_hehouts_AMD/R/core_prevalence/core_counts.csv" written (1,676 bytes)
## "/group/ctbrowngrp6/2026_hehouts_AMD/R/core_prevalence/calc_params.csv" written (269 bytes)
## "/group/ctbrowngrp6/2026_hehouts_AMD/R/core_prevalence/core_species_min_ih20_min_freq90.csv" written (1,850 bytes)
```




## Glossary

Terms here follow `dib-lab/2026-pancoding-core` (`scripts/summarize-manysearch-by-query.py`, `notebooks/explore-manysearch.ipynb`) where possible. Where we differ, the difference is noted.

| Term | Meaning here | pancoding-core equivalent / difference |
|---|---|---|
| `query_name` | A reference genome (GTDB). Full name includes the taxonomy, e.g. `GCA_xxx s__Genus species ...` | Same column. |
| `match_name` | A metagenome (one SRR accession). | Same column. Called "metagenome" in the script, "accession" in the notebook. |
| `ksize` | k-mer size of the sketches compared by manysearch (21 or 31). Raw outputs are named `SRR..._k<ksize>.csv`. Each ksize is a fully separate analysis; outputs have a `ksize` column. | sourmash `-k`. |
| `intersect_hashes` (ih) | Number of hashes shared by a genome and a metagenome. | Same column. |
| `min_ih` | Minimum `intersect_hashes` for a hit to count. Replaces "gate" / `gate_ih` from the older Rmds. | `--min-intersect` (script), `INTERSECT_THRESHOLD` (notebook). |
| `species_name` | Words 2–3 of `query_name` (e.g. `s__Prevotella sp900548195`). Replaces `species` from the older Rmds. | Same name and same parsing as the notebook. |
| `genus_name` | Word 2 of `query_name` (e.g. `s__Prevotella`). Replaces `genus` from the older Rmds. | Not used in pancoding-core. |
| `level` | Whether `taxon` is a `species_name` or a `genus_name`. | Not used (species only). |
| `taxon` | The species_name or genus_name a row describes. | `species_name`. |
| `n_metag` | Denominator, per ksize: number of metagenomes = number of `SRR*_k<ksize>.csv` files, **including metagenomes with no hits**. Replaces `n_srr`. | Same name, but pancoding-core counts only metagenomes *with* hits (distinct `match_name` after filtering). Ours is the more conservative denominator. |
| `n_present` | Number of distinct metagenomes a taxon is found in (at a given `min_ih`). | No name; pancoding-core counts rows (`pl.len()`), not distinct metagenomes. Distinct is required here because several genomes can share one species. |
| `freq` | Prevalence of a taxon: `n_present / n_metag`, from 0 to 1. Called "prevalence" in prose and plot titles. | `freq` (script, 0–1); `p_gtdb` / `p_mags` (notebook, 0–100). |
| `min_freq` | Prevalence cutoff. A taxon with `freq >= min_freq` is **core**. | `--min-frequency` (script), `FREQ_THRESHOLD` (notebook). |
| core | Taxa with `freq >= min_freq` at a given `min_ih`. | Used only in the notebook title; not formally defined there. |
| `method` | How hits were chosen. Currently always `"strict only"`: every hit must meet `min_ih`. Kept so that `"recovered"` can come back later (when `min_ih` may be called `ih_gate`). | Not used. pancoding-core's method is our "strict only". |


## Cleanup

Everything the plots need is on disk.


``` r
rm(list = ls())
invisible(gc())
```







