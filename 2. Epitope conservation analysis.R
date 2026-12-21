#### Load required libraries
library(Biostrings)
library(dplyr)
library(tidyr)
library(purrr)


#### Load multiple sequence alignments and retrieve unique epitopes by gene

# EBNA2
aln_EBNA2 <- readAAStringSet("data/MSA/EBAN2.2_sindel")
peptido_EBNA2 <- unique(assays[assays$Gene == "EBNA2", 1])
length(peptido_EBNA2)


# EBNA3A
aln_EBNA3A <- readAAStringSet("data/MSA/EBNA3A/EBNA3A.2")
peptido_EBNA3A <- unique(assays[assays$Gene == "EBNA3A", 1])


# EBNA3B
aln_EBNA3B <- readAAStringSet("data/MSA/EBNA3B/EBNA3B.2")
peptido_EBNA3B <- unique(assays[assays$Gene == "EBNA3B", 1])
length(peptido_EBNA3B)


# EBNA3C - NOTE: TWO DIFFERENT PEPTIDES
aln_EBNA3C <- readAAStringSet("data/MSA/EBNA3C/EBNA3C.2")
peptido_EBNA3C <- unique(assays[assays$Gene == "EBNA3C", 1])
length(peptido_EBNA3C)


# BALF2
aln_BALF2 <- readAAStringSet("data/MSA/BALF2/BALF2.2")
peptido_BALF2 <- unique(assays[assays$Gene == "BALF2", 1])


# BARF0
aln_BARF0 <- readAAStringSet("data/MSA/BARF0/BARF0.2")
peptido_BARF0 <- unique(assays[assays$Gene == "BARF0", 1])


# BCRF1
aln_BCRF1 <- readAAStringSet("data/MSA/BCRF1/BCRF1.2")
peptido_BCRF1 <- unique(assays[assays$Gene == "BCRF1", 1])


# BLLF1
aln_BLLF1 <- readAAStringSet("data/MSA/BLLF1/BLLF1.2")
peptido_BLLF1 <- unique(assays[assays$Gene == "BLLF1", 1])


# BNRF1
aln_BNRF1 <- readAAStringSet("data/MSA/BNRF1/BNRF1.2")
peptido_BNRF1 <- unique(assays[assays$Gene == "BNRF1", 1])


# BPLF1
aln_BPLF1 <- readAAStringSet("data/MSA/BPLF1/BPLF1.2")
peptido_BPLF1 <- unique(assays[assays$Gene == "BPLF1", 1])


# BRLF1
aln_BRLF1 <- readAAStringSet("data/MSA/BRLF1/BRLF1.2")
peptido_BRLF1 <- unique(assays[assays$Gene == "BRLF1", 1])


# BRRF2
aln_BRRF2 <- readAAStringSet("data/MSA/BRRF2/BRRF2.2")
peptido_BRRF2 <- unique(assays[assays$Gene == "BRRF2", 1])


# BXLF2
aln_BXLF2 <- readAAStringSet("data/MSA/BXLF2/BXLF2.2")
peptido_BXLF2 <- unique(assays[assays$Gene == "BXLF2", 1])


# BZLF1
aln_BZLF1 <- readAAStringSet("data/MSA/BzLF1/BzLF1.2")
peptido_BZLF1 <- unique(assays[assays$Gene == "BZLF1", 1])


# EBNA1
aln_EBNA1 <- readAAStringSet("data/MSA/EBNA1/EBNA1.2")
peptido_EBNA1 <- unique(assays[assays$Gene == "EBNA1", 1])


# LMP1
aln_LMP1 <- readAAStringSet("data/MSA/LMP1/LMP1.2")
peptido_LMP1 <- unique(assays[assays$Gene == "LMP1", 1])


# LMP2
aln_LMP2 <- readAAStringSet("data/MSA/LMP2/LMP2A.fas")
peptido_LMP2 <- unique(assays[assays$Gene == "LMP2", 1])


# BMRF1
aln_BMRF1 <- readAAStringSet("data/MSA/BMRF1/BMRF1.2")
peptido_BMRF1 <- unique(assays[assays$Gene == "BMRF1", 1])


# BBRF1
aln_BBRF1 <- readAAStringSet("data/MSA/BBRF1")
peptido_BBRF1 <- unique(assays[assays$Gene == "BBRF1", 1])


# BALF3
aln_BALF3 <- readAAStringSet("data/MSA/BALF3")
peptido_BALF3 <- unique(assays[assays$Gene == "BALF3", 1])


# BALF4
aln_BALF4 <- readAAStringSet("data/MSA/BALF4")
peptido_BALF4 <- unique(assays[assays$Gene == "BALF4", 1])


# BALF5
aln_BALF5 <- readAAStringSet("data/MSA/BALF5")
peptido_BALF5 <- unique(assays[assays$Gene == "BALF5", 1])


# BaRF1
aln_BaRF1 <- readAAStringSet("data/MSA/BaRF1_Amin2")
peptido_BaRF1 <- unique(assays[assays$Gene == "BaRF1", 1])


# BARF1
aln_BARF1 <- readAAStringSet("data/MSA/BARF1/BARF1.2")
peptido_BARF1 <- unique(assays[assays$Gene == "BARF1", 1])


# BcLF1
aln_BcLF1 <- readAAStringSet("data/MSA/BcLF1")
peptido_BcLF1 <- unique(assays[assays$Gene == "BcLF1", 1])


# BDLF1 - NOTE: CHECK THE ALIGNMENT
aln_BDLF1 <- readAAStringSet("data/MSA/BDLF1")
peptido_BDLF1 <- unique(assays[assays$Gene == "BDLF1", 1])


# BDLF2
aln_BDLF2 <- readAAStringSet("data/MSA/BDLF2")
peptido_BDLF2 <- unique(assays[assays$Gene == "BDLF2", 1])


# BFRF3
aln_BFRF3 <- readAAStringSet("data/MSA/BFRF3")
peptido_BFRF3 <- unique(assays[assays$Gene == "BFRF3", 1])


# BGLF3
aln_BGLF3 <- readAAStringSet("data/MSA/BGLF3")
peptido_BGLF3 <- unique(assays[assays$Gene == "BGLF3", 1])


# BGRF1-BDRF1
aln_BGRF1 <- readAAStringSet("data/MSA/BGRF1")
peptido_BGRF1 <- unique(assays[assays$Gene == "BGRF1", 1])


# BHRF1
aln_BHRF1 <- readAAStringSet("data/MSA/BHRF1")
peptido_BHRF1 <- unique(assays[assays$Gene == "BHRF1", 1])


# BILF2
aln_BILF2 <- readAAStringSet("data/MSA/BILF2")
peptido_BILF2 <- unique(assays[assays$Gene == "BILF2", 1])


# BLRF1
aln_BLRF1 <- readAAStringSet("data/MSA/BLRF1")
peptido_BLRF1 <- unique(assays[assays$Gene == "BLRF1", 1])


# BMRF2
aln_BMRF2 <- readAAStringSet("data/MSA/BMRF2")
peptido_BMRF2 <- unique(assays[assays$Gene == "BMRF2", 1])


# BORF1
aln_BORF1 <- readAAStringSet("data/MSA/BORF1")
peptido_BORF1 <- unique(assays[assays$Gene == "BORF1", 1])


# BORF2
aln_BORF2 <- readAAStringSet("data/MSA/BORF2")
peptido_BORF2 <- unique(assays[assays$Gene == "BORF2", 1])


# BSLF2-BMLF1
aln_BSLF2 <- readAAStringSet("data/MSA/BSLF2-BMLF1")
peptido_BSLF2 <- unique(assays[assays$Gene == "BSLF2", 1])


# BTRF1
aln_BTRF1 <- readAAStringSet("data/MSA/BTRF1")
peptido_BTRF1 <- unique(assays[assays$Gene == "BTRF1", 1])


# BVRF1
aln_BVRF1 <- readAAStringSet("data/MSA/BVRF1")
peptido_BVRF1 <- unique(assays[assays$Gene == "BVRF1", 1])


# BVRF2
aln_BVRF2 <- readAAStringSet("data/MSA/BVRF2")
peptido_BVRF2 <- unique(assays[assays$Gene == "BVRF2", 1])


# BXLF1
aln_BXLF1 <- readAAStringSet("data/MSA/BXLF1")
peptido_BXLF1 <- unique(assays[assays$Gene == "BXLF1", 1])


# LF2
aln_LF2 <- readAAStringSet("data/MSA/LF2")
peptido_LF2 <- unique(assays[assays$Gene == "LF2", 1])


# BcRF1
aln_BcRF1 <- readAAStringSet("data/MSA/BcRF1_min")
peptido_BcRF1 <- unique(assays[assays$Gene == "BcRF1", 1])


#### Load metadata
Geos <- read.delim("data/metadata/Geos.txt")
TipoViral <- read.delim("data/metadata/TipoViral.txt")

df <- merge(Geos, TipoViral, by = "SRA")

metadata <- df[, c(
  "SRA",
  "Tipo",
  "Origen.Geografico.del.Aislamiento"
)]

anyNA(df)


#### Epitope conservation analysis
# An epitope is considered conserved when its conservation is equal to or greater than 95% across all genomes.


# Create a list containing the multiple sequence alignments for each gene
aln_lista <- list(
  BcRF1 = aln_BcRF1,
  BALF2 = aln_BALF2,
  BARF0 = aln_BARF0,
  BCRF1 = aln_BCRF1,
  BLLF1 = aln_BLLF1,
  BNRF1 = aln_BNRF1,
  BPLF1 = aln_BPLF1,
  BRLF1 = aln_BRLF1,
  BRRF2 = aln_BRRF2,
  BXLF2 = aln_BXLF2,
  BZLF1 = aln_BZLF1,
  BMRF1 = aln_BMRF1,
  BBRF1 = aln_BBRF1,
  BALF3 = aln_BALF3,
  BALF4 = aln_BALF4,
  BALF5 = aln_BALF5,
  BaRF1 = aln_BaRF1,
  BARF1 = aln_BARF1,
  BcLF1 = aln_BcLF1,
  BDLF1 = aln_BDLF1,
  BDLF2 = aln_BDLF2,
  # BFRF3 = aln_BFRF3,
  BGLF3 = aln_BGLF3,
  BGRF1 = aln_BGRF1,
  BHRF1 = aln_BHRF1,
  BILF2 = aln_BILF2,
  BLRF1 = aln_BLRF1,
  BMRF2 = aln_BMRF2,
  BORF1 = aln_BORF1,
  BORF2 = aln_BORF2,
  # BSLF1 = aln_BSLF1,
  # BTRF1 = aln_BTRF1,
  BVRF1 = aln_BVRF1,
  # BVRF2 = aln_BVRF2,
  # BXLF1 = aln_BXLF1,
  LF2 = aln_LF2,
  EBNA1 = aln_EBNA1,
  EBNA2 = aln_EBNA2,
  EBNA3A = aln_EBNA3A,
  EBNA3B = aln_EBNA3B,
  EBNA3C = aln_EBNA3C,
  LMP2 = aln_LMP2,
  LMP1 = aln_LMP1
)

# Remove selected sequences from all alignments
seqs_a_borrar <- c("ERS1791209", "M26", "SRR9641888", "M14")

aln_lista <- lapply(aln_lista, function(aln) {
  aln[!names(aln) %in% seqs_a_borrar]
})


# Create a list containing the unique epitopes for each gene
peptidos_lista <- list( # 43 proteins - EBNALP is missing
  BcRF1 = peptido_BcRF1,
  BALF2 = peptido_BALF2,
  BARF0 = peptido_BARF0,
  BCRF1 = peptido_BCRF1,
  BLLF1 = peptido_BLLF1,
  BNRF1 = peptido_BNRF1,
  BPLF1 = peptido_BPLF1,
  BRLF1 = peptido_BRLF1,
  BRRF2 = peptido_BRRF2,
  BXLF2 = peptido_BXLF2,
  BZLF1 = peptido_BZLF1,
  BMRF1 = peptido_BMRF1,
  BBRF1 = peptido_BBRF1,
  BALF3 = peptido_BALF3,
  BALF4 = peptido_BALF4,
  BALF5 = peptido_BALF5,
  BaRF1 = peptido_BaRF1,
  BARF1 = peptido_BARF1,
  BcLF1 = peptido_BcLF1,
  BDLF1 = peptido_BDLF1,
  BDLF2 = peptido_BDLF2,
  # BFRF3 = peptido_BFRF3,
  BGLF3 = peptido_BGLF3,
  BGRF1 = peptido_BGRF1,
  BHRF1 = peptido_BHRF1,
  BILF2 = peptido_BILF2,
  BLRF1 = peptido_BLRF1,
  BMRF2 = peptido_BMRF2,
  BORF1 = peptido_BORF1,
  BORF2 = peptido_BORF2,
  BSLF2 = peptido_BSLF2,
  # BTRF1 = peptido_BTRF1,
  BVRF1 = peptido_BVRF1,
  # BVRF2 = peptido_BVRF2,
  # BXLF1 = peptido_BXLF1,
  LF2 = peptido_LF2,
  EBNA1 = peptido_EBNA1,
  EBNA2 = peptido_EBNA2,
  EBNA3A = peptido_EBNA3A,
  EBNA3B = peptido_EBNA3B,
  EBNA3C = peptido_EBNA3C,
  LMP2 = peptido_LMP2,
  LMP1 = peptido_LMP1
)

names(peptidos_lista)
length(peptidos_lista$BFRF3)


#### Check the number of unique epitopes for each gene
for (i in names(peptidos_lista)) {
  print(i)
  print(length(peptidos_lista[[i]]))
}

# Function to be used:
analizar_peptido <- function(peptido_ref, aln_prot, metadata, max_mismatch = 4) {
  aln_prot <- AAStringSet(aln_prot)
  peptidoAA <- AAString(peptido_ref)
  variantes <- sapply(aln_prot, function(s) {
    hit <- matchPattern(peptidoAA, s, max.mismatch = max_mismatch)
    if (length(hit) > 0) {
      as.character(hit)[1]   # Returns the matching sequence (which may contain 1 mismatch)
    } else {
      NA_character_
    }
  })
  df <- data.frame(
    SRA = names(aln_prot),
    Variante = variantes
  ) %>%
    left_join(metadata, by = "SRA") %>%
    mutate(
      PeptidoRef = peptido_ref,
      Status = case_when(
        Variante == PeptidoRef ~ "Conserved",
        TRUE ~ "Variable"
      )
    ) %>%
    group_by(PeptidoRef, Variante, Status, Tipo, Origen.Geografico.del.Aislamiento) %>%
    summarise(N = n(), .groups = "drop")

  return(df)
}

# Apply the function
resultados_totales <- imap(aln_lista, function(aln_actual, prot) {

  peptidos_actuales <- peptidos_lista[[prot]]

  # If there are no peptides for this protein, skip the analysis
  if (length(peptidos_actuales) == 0) {
    return(NULL)
  }

  tabla_larga <- map_dfr(
    peptidos_actuales,
    ~ analizar_peptido(
      peptido_ref = .x,
      aln_prot = aln_actual,
      metadata = metadata,
      max_mismatch = 3
    )
  )

  seq.totales <- length(aln_actual)

  frecuencias <- tabla_larga %>%
    group_by(PeptidoRef, Variante, Status) %>%
    summarise(
      Total = sum(N),
      .groups = "drop"
    ) %>%
    mutate(
      Frecuencia = Total / seq.totales,
      Proteina = prot
    )

  list(
    tabla_larga = tabla_larga,
    frecuencias = frecuencias
  )
})

# View results
resultados_totales$BcRF1$tabla_larga
resultados_totales$EBNA1$frecuencias


# Combine the epitope frequency tables
tabla_larga_global <- map_dfr(resultados_totales, "tabla_larga")
frecuencias_global <- map_dfr(resultados_totales, "frecuencias")

write.table(
  tabla_larga_global,
  file = "output/tabla_larga_global.txt"
)

write.table(
  frecuencias_global,
  file = "output/frecuencias_global.txt"
)
