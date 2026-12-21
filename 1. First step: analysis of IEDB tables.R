#### Load the required libraries
library(dplyr)
library(tidyr)


#### Load datasets downloaded from IEDB (data folder)
epitopes <- read.delim("data/Tabla_epitopes.txt")
antigenos <- read.delim("data/Tabla_antigenos.txt")

antigenos$Gene[antigenos$Gene == "BGRF1/BDRF1"] <- "BGRF1"
antigenos$Gene[antigenos$Gene == "BSLF2/BMLF1"] <- "BSLF2"

epitopes$Gene[epitopes$Gene == "BGRF1/BDRF1"] <- "BGRF1"
epitopes$Gene[epitopes$Gene == "BSLF2/BMLF1"] <- "BSLF2"

Tcell_table_IEDB <- read.delim("data/tcell_assays.txt")
MHC_table_IEDB <- read.delim("data/mhc_assays.txt")


#### Analysis 1: Number of epitopes and their distribution between lytic and latent antigens

dim(epitopes)
colnames(epitopes)

# Define latent antigens
LAT <- c("LMP1", "LMP2", "EBNA1", "EBNA2", "EBNA3A", 
         "EBNA3B", "EBNA3C", "EBNALP")

epitopes$Gene_class <- ifelse(epitopes$Gene %in% LAT, "LAT", "LYT")

head(epitopes, 10)

table(epitopes$Gene_class) # 151 latent and 175 lytic epitopes

length(unique(epitopes$Antigen.Name))

antigenos$Gene_class <- ifelse(antigenos$Gene %in% LAT, "LAT", "LYT")

head(antigenos, 10)

table(antigenos$Gene_class) # 8 latent and 32 lytic antigens

sum(antigenos[antigenos$Gene_class == "LAT", 4]) # 151
sum(antigenos[antigenos$Gene_class == "LYT", 4]) # 175

antigenos %>%
  group_by(Gene_class) %>%
  summarise(
    media   = mean(Epitopes, na.rm = TRUE),
    mediana = median(Epitopes, na.rm = TRUE),
    minimo  = min(Epitopes, na.rm = TRUE),
    maximo  = max(Epitopes, na.rm = TRUE),
    rango   = maximo - minimo,
    sd      = sd(Epitopes, na.rm = TRUE)
  )

wilcox.test(
  Epitopes ~ Gene_class,
  data = antigenos,
  exact = FALSE
) # Check whether the Wilcoxon test is appropriate


#### Analysis 2: Analysis of assay datasets

head(Tcell_table_IEDB, 10)
dim(Tcell_table_IEDB)
dim(unique(Tcell_table_IEDB))

Tcell_table_IEDB <- unique(Tcell_table_IEDB)

head(MHC_table_IEDB, 10)
dim(MHC_table_IEDB)
dim(unique(MHC_table_IEDB))

MHC_table_IEDB <- unique(MHC_table_IEDB)

# Identify epitopes with both T-cell and MHC assay records
Tcell_and_MHC <- inner_join(
  Tcell_table_IEDB,
  MHC_table_IEDB,
  by = c("Name", "HLA", "HLA.class")
)

dim(Tcell_and_MHC)

Tcell_and_MHC$assays <- rep("Tcell_and_MHC", 80)

head(Tcell_and_MHC)
tail(Tcell_and_MHC)


# Identify epitopes with T-cell assay records only
Tcell <- anti_join(
  Tcell_table_IEDB,
  MHC_table_IEDB,
  by = c("Name", "HLA", "HLA.class")
)

dim(Tcell)

Tcell$assays <- rep("Tcell", 102)

head(Tcell)
tail(Tcell)


# Identify epitopes with MHC assay records only
MHC <- anti_join(
  MHC_table_IEDB,
  Tcell_table_IEDB,
  by = c("Name", "HLA", "HLA.class")
)

dim(MHC)

MHC$assays <- rep("MHC", 440)

head(MHC)
tail(MHC)


# Combine all assay datasets
assays <- rbind(Tcell_and_MHC, Tcell, MHC)

head(assays)

table(assays$assays)
table(assays$HLA)

rm(Tcell_and_MHC, MHC, Tcell)


# Merge assay information with epitope and antigen data
epitopes_df <- epitopes[, c(1, 4, 5, 6)]

head(epitopes_df, 10)

assays <- left_join(
  assays,
  epitopes_df,
  by = "Name"
)

head(assays, 10)

rm(epitopes_df)


# Summarize assay distribution by antigen and HLA class
table(assays$assays)
table(assays$HLA.class)
table(assays$HLA.class, assays$Gene_class)

df <- data.frame(table(assays$Gene, assays$HLA.class))

df <- pivot_wider(
  df,
  names_from = Var2,
  values_from = Freq
)

colnames(df) <- c("Gene", "A", "B", "C")

antigenos <- left_join(antigenos, df, by = "Gene")

antigenos <- antigenos %>%
  mutate(Toltal_HLA = A + B + C)


# Compare the number of HLA associations between latent and lytic antigens
antigenos %>%
  group_by(Gene_class) %>%
  summarise(
    media   = mean(Toltal_HLA, na.rm = TRUE),
    mediana = median(Toltal_HLA, na.rm = TRUE),
    minimo  = min(Toltal_HLA, na.rm = TRUE),
    maximo  = max(Toltal_HLA, na.rm = TRUE),
    rango   = maximo - minimo,
    sd      = sd(Toltal_HLA, na.rm = TRUE)
  )

wilcox.test(
  Toltal_HLA ~ Gene_class,
  data = antigenos,
  exact = FALSE
) # Check whether the Wilcoxon test is appropriate
