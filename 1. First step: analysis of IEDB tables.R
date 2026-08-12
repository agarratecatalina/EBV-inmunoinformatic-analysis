####Cargamos las libreráis que vamos a usar
library (dplyr)
library(tidyr)


#Abrimos los set de datos descargados de IEDB - carpeta (data_IEDB)
epitopes <- read.delim("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Nuevo analisis 11.08/Analisis de Planillas IEDB/Data_IEDB/Tabla_epitopes.txt")
antigenos <- read.delim("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Nuevo analisis 11.08/Analisis de Planillas IEDB/Data_IEDB/Tabla_antigenos2.txt")
antigenos$Gene[antigenos$Gene == "BGRF1/BDRF1"] <- "BGRF1"
antigenos$Gene[antigenos$Gene == "BSLF2/BMLF1"] <- "BSLF2"
epitopes$Gene[epitopes$Gene == "BGRF1/BDRF1"] <- "BGRF1"
epitopes$Gene[epitopes$Gene == "BSLF2/BMLF1"] <- "BSLF2"

Tcell_table_IEDB <- read.delim("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Nuevo analisis 11.08/Analisis de Planillas IEDB/Data_IEDB/tcell_assays.txt")
MHC_table_IEDB <- read.delim("C:/Users/blazq/Desktop/Inmunoinformatica_Analisis de epitopes_Tablas IEDB/Nuevo analisis 11.08/Analisis de Planillas IEDB/Data_IEDB/mhc_assays.txt")

#Analisis 1: Número de epitopes y distribución entre antigenos Liticos y de Latencia
dim (epitopes)
colnames (epitopes)
LAT <- c("LMP1", "LMP2", "EBNA1", "EBNA2", "EBNA3A", "EBNA3B", "EBNA3C", "EBNALP") #Definimos antigenos Latentes

epitopes$Gene_class <- ifelse(epitopes$Gene %in% LAT, "LAT", "LYT")
head (epitopes, 10)
table (epitopes$Gene_class) #151 epitopes latentes y 175 liticos
length (unique (epitopes$Antigen.Name))

antigenos$Gene_class <- ifelse(antigenos$Gene %in% LAT, "LAT", "LYT")
head (antigenos, 10)
table (antigenos$Gene_class) #8 antigenos Latentes y 32 Liticos
sum (antigenos[antigenos$Gene_class == "LAT", 4]) #151
sum (antigenos[antigenos$Gene_class == "LYT", 4]) #175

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

wilcox.test(Epitopes ~ Gene_class,
            data = antigenos,
            exact = FALSE) #Chek si esta bien aplicar wilcoxon

#2. Analisis de tablas de ensayos
head (Tcell_table_IEDB, 10)
dim(Tcell_table_IEDB)
dim(unique (Tcell_table_IEDB))
Tcell_table_IEDB <-  unique (Tcell_table_IEDB)

head (MHC_table_IEDB, 10)
dim(MHC_table_IEDB)
dim(unique (MHC_table_IEDB))
MHC_table_IEDB <-  unique (MHC_table_IEDB)

Tcell_and_MHC <- inner_join(Tcell_table_IEDB, MHC_table_IEDB, by= c("Name", "HLA", "HLA.class"))
dim (Tcell_and_MHC)
Tcell_and_MHC$assays <- rep("Tcell_and_MHC", 80)
head (Tcell_and_MHC)
tail (Tcell_and_MHC)

Tcell <- anti_join(Tcell_table_IEDB, MHC_table_IEDB,
                   by= c("Name", "HLA", "HLA.class"))
dim (Tcell)
Tcell$assays <- rep("Tcell", 102)
head (Tcell)
tail (Tcell)

MHC <- anti_join(MHC_table_IEDB, Tcell_table_IEDB,
                 by= c("Name", "HLA", "HLA.class"))
dim (MHC)
MHC$assays <- rep("MHC", 440)
head (MHC)
tail (MHC)

assays <- rbind (Tcell_and_MHC, Tcell, MHC)
head (assays)
table (assays$assays)
table (assays$HLA)

rm (Tcell_and_MHC, MHC, Tcell)

epitopes_df <- epitopes[, c(1,4,5,6)]
head (epitopes_df, 10)
assays <- left_join(assays, 
                    epitopes_df, 
                    by = "Name")
head (assays, 10)
rm (epitopes_df)

table (assays$assays)
table (assays$HLA.class)
table (assays$HLA.class, assays$Gene_class)
df <- data.frame (table (assays$Gene, assays$HLA.class))
df <- pivot_wider(df,
                  names_from = Var2,
                  values_from = Freq)
colnames(df) <- c("Gene", "A", "B", "C")
antigenos <- left_join(antigenos, df, by = "Gene")
antigenos <- antigenos %>%
              mutate(Toltal_HLA = A + B + C)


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

wilcox.test(Toltal_HLA ~ Gene_class,
            data = antigenos,
            exact = FALSE) #Chek si esta bien aplicar wilcoxon
