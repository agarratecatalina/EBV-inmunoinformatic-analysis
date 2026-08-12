library(Biostrings)
library(dplyr)
library(tidyr)
library(purrr)

#EBNA2
aln_EBNA2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/EBAN2.2_sindel")
peptido_EBNA2 <- unique (assays[assays$Gene == "EBNA2",1])
length(peptido_EBNA2)


#EBNA3A 
aln_EBNA3A <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/EBNA3A/EBNA3A.2")
peptido_EBNA3A <- unique (assays[assays$Gene == "EBNA3A",1])


#EBNA3B
aln_EBNA3B <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/EBNA3B/EBNA3B.2")
peptido_EBNA3B <- unique (assays[assays$Gene == "EBNA3B",1])
length(peptido_EBNA3B)

#EBNA3C --- OJO DOS PEPTIDOS DISTINTOS!
aln_EBNA3C <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/EBNA3C/EBNA3C.2")
peptido_EBNA3C <- unique (assays[assays$Gene == "EBNA3C",1])
length(peptido_EBNA3C)

#BALF2
aln_BALF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BALF2/BALF2.2")
peptido_BALF2 <- unique (assays[assays$Gene == "BALF2",1])

#BARF0
aln_BARF0 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BARF0/BARF0.2")
peptido_BARF0 <- unique (assays[assays$Gene == "BARF0",1])


#BCRF1
aln_BCRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BCRF1/BCRF1.2")
peptido_BCRF1 <- unique (assays[assays$Gene == "BCRF1",1])

#BLLF1
aln_BLLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BLLF1/BLLF1.2")
peptido_BLLF1 <- unique (assays[assays$Gene == "BLLF1",1])

#BNRF1
aln_BNRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BNRF1/BNRF1.2")
peptido_BNRF1 <- unique (assays[assays$Gene == "BNRF1",1])

#BPLF1
aln_BPLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BPLF1/BPLF1.2")
peptido_BPLF1 <- unique (assays[assays$Gene == "BPLF1",1])


#BRLF1
aln_BRLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BRLF1/BRLF1.2")
peptido_BRLF1 <- unique (assays[assays$Gene == "BRLF1",1])


#BRRF2
aln_BRRF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BRRF2/BRRF2.2")
peptido_BRRF2 <- unique (assays[assays$Gene == "BRRF2",1])


#BXLF2
aln_BXLF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BXLF2/BXLF2.2")
peptido_BXLF2 <- unique (assays[assays$Gene == "BXLF2",1])


#BZLF1
aln_BZLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BzLF1/BzLF1.2")
peptido_BZLF1 <- unique (assays[assays$Gene == "BZLF1",1])


#EBNA1
aln_EBNA1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/EBNA1/EBNA1.2")
peptido_EBNA1 <- unique (assays[assays$Gene == "EBNA1",1])


#LMP1
aln_LMP1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/LMP1/LMP1.2")
peptido_LMP1 <- unique (assays[assays$Gene == "LMP1",1])


#LMP2
aln_LMP2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/LMP2/LMP2A.fas")
peptido_LMP2<- unique (assays[assays$Gene == "LMP2",1])


#BMRF1
aln_BMRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BMRF1/BMRF1.2")
peptido_BMRF1<- unique (assays[assays$Gene == "BMRF1",1])


#BBRF1
aln_BBRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BBRF1")
peptido_BBRF1 <- unique (assays[assays$Gene == "BBRF1",1])


#BALF3 
aln_BALF3 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BALF3")
peptido_BALF3 <- unique (assays[assays$Gene == "BALF3",1])


#BALF4
aln_BALF4 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BALF4")
peptido_BALF4 <- unique (assays[assays$Gene == "BALF4",1])


#BALF5
aln_BALF5 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BALF5")
peptido_BALF5 <- unique (assays[assays$Gene == "BALF5",1])


#BaRF1
aln_BaRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BaRF1_Amin2")
peptido_BaRF1 <- unique (assays[assays$Gene == "BaRF1",1])


#BARF1
aln_BARF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BARF1/BARF1.2")
peptido_BARF1 <- unique (assays[assays$Gene == "BARF1",1])


#BcLF1
aln_BcLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BcLF1")
peptido_BcLF1 <- unique (assays[assays$Gene == "BcLF1",1])


#BDLF1 -ojo el alineamiento
aln_BDLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BDLF1")
peptido_BDLF1 <- unique (assays[assays$Gene == "BDLF1",1])


#BDLF2
aln_BDLF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BDLF2")
peptido_BDLF2 <- unique (assays[assays$Gene == "BDLF2",1])


#BFRF3
aln_BFRF3 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BFRF3")
peptido_BFRF3 <- unique (assays[assays$Gene == "BFRF3",1])


#BGLF3
aln_BGLF3 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BGLF3")
peptido_BGLF3 <- unique (assays[assays$Gene == "BGLF3",1])


#BGRF1-BDRF1
aln_BGRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BGRF1")
peptido_BGRF1 <- unique (assays[assays$Gene == "BGRF1",1])


#BHRF1
aln_BHRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BHRF1")
peptido_BHRF1 <- unique (assays[assays$Gene == "BHRF1",1])

#BILF2
aln_BILF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BILF2")
peptido_BILF2 <- unique (assays[assays$Gene == "BILF2",1])


#BLRF1
aln_BLRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BLRF1")
peptido_BLRF1 <- unique (assays[assays$Gene == "BLRF1",1])


#BMRF2
aln_BMRF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BMRF2")
peptido_BMRF2 <- unique (assays[assays$Gene == "BMRF2",1])


#BORF1
aln_BORF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BORF1")
peptido_BORF1 <- unique (assays[assays$Gene == "BORF1",1])


#BORF2
aln_BORF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BORF2")
peptido_BORF2 <- unique (assays[assays$Gene == "BORF2",1])


#BSLF2-BMLF1
aln_BSLF2<- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BSLF2-BMLF1")
peptido_BSLF2 <- unique (assays[assays$Gene == "BSLF2",1])


#BTRF1
aln_BTRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BTRF1")
peptido_BTRF1 <- unique (assays[assays$Gene == "BTRF1",1])

#BVRF1
aln_BVRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BVRF1")
peptido_BVRF1 <- unique (assays[assays$Gene == "BVRF1",1])


#BVRF2
aln_BVRF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BVRF2")
peptido_BVRF2 <- unique (assays[assays$Gene == "BVRF2",1])


#BXLF1
aln_BXLF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BXLF1")
peptido_BXLF1 <- unique (assays[assays$Gene == "BXLF1",1])

#LF2
aln_LF2 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/LF2")
peptido_LF2 <- unique (assays[assays$Gene == "LF2",1])


#BcRF1
aln_BcRF1 <- readAAStringSet("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/MSA/BcRF1_min")
peptido_BcRF1 <- unique (assays[assays$Gene == "BcRF1",1])


# Metadata
Geos <- read.delim("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Analisis con peptidos/Geos.txt")
TipoViral <- read.delim("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Analisis con peptidos/TipoViral.txt")
df <- merge(Geos, TipoViral, by= "SRA")
metadata <- df[, c("SRA", "Tipo", "Origen.Geografico.del.Aislamiento")]
anyNA(df)



#LUEGO DE CARGAR LOS DATOS ANALIZAMOS SI EL EPITOPE ESTA CONSERVADO! SE CONSIDERA CONSERVADO AQUELLOS EPITOPES CON UNA CONSERVACION MAYOR O IGUAL AL 95% ENTRE TODOS LOS GENOMAS.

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
  #BSLF1 = aln_BSLF1,
  #BTRF1 = aln_BTRF1,
  BVRF1 = aln_BVRF1,
  #BVRF2 = aln_BVRF2,
  #BXLF1 = aln_BXLF1,
  LF2 = aln_LF2,
  EBNA1 = aln_EBNA1,
  EBNA2 = aln_EBNA2,
  EBNA3A = aln_EBNA3A,
  EBNA3B = aln_EBNA3B,
  EBNA3C = aln_EBNA3C,
  LMP2 = aln_LMP2,
  LMP1  = aln_LMP1
)
seqs_a_borrar <- c("ERS1791209", "M26", "SRR9641888", "M14")
aln_lista <- lapply(aln_lista, function(aln) {
  aln[!names(aln) %in% seqs_a_borrar]
})


peptidos_lista<- list( #43 proteinas-Falta EBNALP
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
  #BTRF1 = peptido_BTRF1,
  BVRF1 = peptido_BVRF1,
  #BVRF2 = peptido_BVRF2,
  #BXLF1 = peptido_BXLF1,
  LF2 = peptido_LF2,
  EBNA1 = peptido_EBNA1,
  EBNA2 = peptido_EBNA2,
  EBNA3A = peptido_EBNA3A,
  EBNA3B = peptido_EBNA3B,
  EBNA3C = peptido_EBNA3C,
  LMP2 = peptido_LMP2,
  LMP1  = peptido_LMP1
)
names (peptidos_lista)
length(peptidos_lista$BFRF3)

for (i in names(peptidos_lista)) {
  print (i)
  print (length(peptidos_lista[[i]]))
}

#Funcion que voy a usar:
analizar_peptido <- function(peptido_ref, aln_prot, metadata, max_mismatch = 4) {
  aln_prot <- AAStringSet(aln_prot)
  peptidoAA <- AAString(peptido_ref)
  variantes <- sapply(aln_prot, function(s) {
    hit <- matchPattern(peptidoAA, s, max.mismatch = max_mismatch)
    if (length(hit) > 0) {
      as.character(hit)[1]   # devuelve la secuencia encontrada (puede tener 1 mismatch)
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
        Variante == PeptidoRef ~ "Conservado",
        TRUE ~ "Variable"
      )
    ) %>%
    group_by(PeptidoRef, Variante, Status, Tipo, Origen.Geografico.del.Aislamiento) %>%
    summarise(N = n(), .groups = "drop")
  
  return(df)
}

#Aplicar la funcion
resultados_totales <- imap(aln_lista, function(aln_actual, prot) {
  
  peptidos_actuales <- peptidos_lista[[prot]]
  
  # Si no hay péptidos para esta proteína, no analizarla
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

#Ver resultados
resultados_totales$BcRF1$tabla_larga
resultados_totales$EBNA1$frecuencias


#Unir las tablas de frecuencias de epitopes
tabla_larga_global <- map_dfr(resultados_totales, "tabla_larga")
#frecuencias_global <- map_dfr(resultados_totales, "frecuencias")
write.table(tabla_larga_global, file= "C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Nuevo analisis 11.08/Analisis de variabilidas_Ouput/tabla_larga_global.txt")

head (tabla_larga_global)
