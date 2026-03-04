setwd("C:/Users/lcartair/Documents/eDNA_FromWaterToBiodiversity/Databases")
Datas_path <- "C:/Users/lcartair/Documents/eDNA_FromWaterToBiodiversity/Databases/"
Images_path <- "C:/Users/lcartair/Documents/eDNA_FromWaterToBiodiversity/Databases/ResultsR/"

library(ggplot2)
library(dplyr)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

# BDD ListePoissonsPF
DB_PF <- read.csv("ListePoissonsPF_20170912.csv", sep = ";", header = T)

# M Marquises
# S Société
# Mo Moorea
# T Tuamotu
# G Gambier
# A Australes
# R Rapa (Iti)
# E Endémique
# D Deep
# P Pélagique
# F Freshwater

# Les espèces de listes PF qui sont présentes à Moorea:
DB_Mo <- subset(DB_PF,!is.na(DB_PF$Mo))

# Données AMP jusqu'à 2024
DB_MPA <- readxl::read_excel("C:/Users/lcartair/Documents/eDNA_FromWaterToBiodiversity/2403_AMP/20241012MPAMoorea_Fish.xlsx", sheet = "data_fish.csv")
which(!is.na(DB_MPA$Error))
# Les espèces des AMP en 2024 uniquement
DB_MPA_2024 <- subset(DB_MPA, Year == "2024")

# associer les familles
DB_MPA <- dplyr::left_join(DB_MPA, DB_PF[,c("FAMILY","GENUS.SPECIES")], by = c("Species" = "GENUS.SPECIES"))

# Changement dans le nom d'espèce
# Ne pas faire comme ça pour corriger les noms d'espèce mais via un csv (correction_taxonomy_species and family.csv)

#DB_MPA[which(DB_MPA$Species == "Chlorurus sordidus"), "Species"] <- "Chlorurus spilurus"
#DB_MPA[which(DB_MPA$Species == "Scarus spinus"), "Species"] <- "Chlorurus spilurus"
#DB_MPA[which(DB_MPA$Species == "Cantherhines pardalis"), "Species"] <- "Cantherhines sandwichiensis"
#DB_MPA[which(DB_MPA$Species == "Gymnothorax cf. formosus"), "Species"] <- "Gymnothorax formosus"
#DB_MPA[which(DB_MPA$Species == "Stethojulis strigiventer"), "Species"] <- "Stethojulis bandanensis"
#DB_MPA[which(DB_MPA$Species == "Chrysiptera leucopoma"), "Species"] <- "Chrysiptera brownriggii"
#DB_MPA[which(DB_MPA$Species == "Scarus juv."),"Species"] <- "Scarus sp" # On n'arrive pas à distinguer quelle espèce de scarus est le poisson lors qu'il est au stade juvénile.
#DB_MPA[which(DB_MPA$Species == "Scarus juv"),"Species"] <- "Scarus sp" # On n'arrive pas à distinguer quelle espèce de scarus est le poisson lors qu'il est au stade juvénile.
#DB_MPA[which(DB_MPA$Species == "Balitapus undulatus"),"Species"] <- "Balistapus undulatus" # Faute de frappe
#DB_MPA[which(DB_MPA$Species == "Coryphopterus neophytus"),"Species"] <- "Fusigobius neophytus" 
#DB_MPA[which(DB_MPA$Species == "Platybelone argalus"),"Species"] <- "Platybelone argala" 
#DB_MPA[which(DB_MPA$Species == "Himantura fai"),"Species"] <- "Pateobatis fai"
#DB_MPA[which(DB_MPA$Species == "Pseudojuloides cerasinus"),"Species"] <- "Pseudojuloides polynesica"
#DB_MPA[which(DB_MPA$Species == "Zebrasoma veliferum"),"Species"] <- "Zebrasoma velifer"
#DB_MPA[which(DB_MPA$Species == "Sufflamen fraenatus"),"Species"] <- "Sufflamen fraenatum"
#DB_MPA[which(DB_MPA$Species == "Coryphopterus duospilus"),"Species"] <- "Fusigobius duospilus"
#DB_MPA[which(DB_MPA$Species == "Apogon novemfasciatus"),"Species"] <- "Ostorhinchus novemfasciatus"
#DB_MPA[which(DB_MPA$Species == "Lethrinus microdon"),"Species"] <- "Lethrinus olivaceus"

# J'ai des doutes sur : 
#DB_MPA[which(DB_MPA$Species == "Stegastes fasciolatus"), "Species"] <- "Plectroglyphidodon fasciolatus"
#DB_MPA[which(DB_MPA$Species == "Fusigobius neophytus"), "Species"] <- "" # ??????????

# Changement de famille 

#DB_MPA[which(DB_MPA$Species == "Acanthurus nigroris"), "FAMILY"] <- "Acanthuridae"
#DB_MPA[which(DB_MPA$Species == "Zebrasoma velifer"),"FAMILY"] <- "Acanthuridae"
#DB_MPA[which(DB_MPA$Species == "Ostorhinchus novemfasciatus"),"FAMILY"] <- "Apogonidae"
#DB_MPA[which(DB_MPA$Species == "Sufflamen fraenatum"),"FAMILY"] <- "Balistidae"
#DB_MPA[which(DB_MPA$Species == "Platybelone argala"),"FAMILY"] <- "Belonidae"
#DB_MPA[which(DB_MPA$Species == "Caracanthus maculatus"), "FAMILY"] <- "Caracanthidae"
#DB_MPA[which(DB_MPA$Species == "Caracanthus unipinna"), "FAMILY"] <- "Caracanthidae"
#DB_MPA[which(DB_MPA$Species == "Platax orbicularis"), "FAMILY"] <- "Ephippidae"
#DB_MPA[which(DB_MPA$Species == "Nemateleotris magnifica"), "FAMILY"] <- "Gobiidae"
#DB_MPA[which(DB_MPA$Species == "Fusigobius neophytus"), "FAMILY"] <- "Gobiidae" # ?????????
#DB_MPA[which(DB_MPA$Species == "Fusigobius duospilus"), "FAMILY"] <- "Gobiidae"
#DB_MPA[which(DB_MPA$Species == "Chlorurus spilurus"), "FAMILY"] <- "Labridae"
#DB_MPA[which(DB_MPA$Species == "Lethrinus olivaceus"),"FAMILY"] <- "Lethrinidae"
#DB_MPA[which(DB_MPA$Species == "Cantherhines sandwichiensis"), "FAMILY"] <- "Monacanthidae"
#DB_MPA[which(DB_MPA$Species == "Gymnothorax formosus"), "FAMILY"] <- "Muraenidae"
#DB_MPA[which(DB_MPA$Species == "Centropyge loriculus"), "FAMILY"] <- "Pomacanthidae"
#DB_MPA[which(DB_MPA$Species == "Centropyge flavicauda"), "FAMILY"] <- "Pomacanthidae"
#DB_MPA[which(DB_MPA$Species == "Amphiprion chrysopterus"), "FAMILY"] <- "Pomacentridae"
#DB_MPA[which(DB_MPA$Species == "Stegastes fasciolatus"), "FAMILY"] <- "Pomacentridae"
#DB_MPA[which(DB_MPA$Species == "Dascyllus reticulatus"), "FAMILY"] <- "Pomacentridae" # n'est pas dans la LISTE POISSON PF. Dans Fish base :  Not found in the Hawaiian and Society islands and islands beyond.

# Tous les Scaridae sont maintenant une sous famille des Labridae
DB_MPA[which(DB_MPA$FAMILY == "Scaridae"), "FAMILY"]<- "Labridae"

#write.csv2(unique(DB_PF[which(DB_PF$FAMILY == "Scaridae"), "GENUS.SPECIES"]), "test.csv")


print( n= 40 , unique(DB_MPA[which(is.na(DB_MPA$FAMILY)), "Species"])) #Il ne doit rien y avoir ici pour que toutes les espèces soient associées à une famille

#12S barcode database :
DB250618 <- read.table("liste_lineage_DB250618.txt", sep = "|")
colnames(DB250618) <- c("tax_id","Species", "Other","Genus","Family","Order","Class","Phylum","Kingdom","Domain")


#Description DB :
# Espèces
dim(DB_PF)[1] #1301 espèces en PF
dim(DB_Mo) # 585 à Moorea
length(unique(DB_MPA$Species)) # 357 espèces dans les AMP de 2004 à 2024
dim(DB250618)[1] #412 espèces dans ma BDD

# Famille
length(unique(DB_PF$FAMILY)) #155 familles en PF
length(unique(DB_Mo$FAMILY)) # 80 à Moorea
length(unique(DB_MPA$FAMILY)) # 49 Familles dans les AMP de 2004 à 2024
length(unique(DB250618$Family)) #63 familles dans la bdd barcod


#remotes::install_github("ropensci/rfishbase")
#library("rfishbase") # https://ropensci.r-universe.dev/rfishbase/doc/manual.html#length_weight

#Fonction qui retourne un dataframe avec les moyennes a et b (avec ecart type) de chaque espèce de la liste donnée en argument
Length_Weigth <- function(fish_list)
{
  biomass <- rfishbase::length_weight(
    species_list = fish_list,
    fields = c("Species", "a", "b"), #NULL,  #pour récupérer toutes les colonnes 
    server = c("fishbase", "sealifebase"),
    version = "latest"
  )
  #parce qu'on a plusieurs valeurs par espèces, on moyenne le tout en groupant par espèce
  biomass <- biomass %>% 
    group_by(Species) %>%
    summarise(mean_a = mean(a), 
              mean_b = mean(b), 
              sd_a = sd(a), 
              sd_b = sd(b))
  return(biomass)
}

Species_MPA <- unique(DB_MPA$Species)
Species_MPA <- unique(DB_MPA[which(!is.na(DB_MPA$FAMILY)),]$Species)

# On récupére tous les autres noms qu'on peut avoir les espèces des AMP
## Sur fish base 
Synonyms <- rfishbase::synonyms(Species_MPA) 
#la colonne "synonym" étant la liste "SpeciesMPA" que j'ai donné et la colonne "Sunonyms$Species" étant le résultat de la requête (unique(Synonyms$synonym) == (Species_MPA))

## Via Gilles et Eyschemer database 
correction <- read.csv2("corrections_taxonomy_species.csv", header = T, sep = ";")
colnames(correction) <- c("synonym","Species")
Synonyms <- rbind(Synonyms[,c("synonym","Species")],correction[,c("synonym","Species")])
#Synonyms <- left_join(Synonyms,correction[,c("original_species","corrected_species")], by=c("synonym" = "original_species", "Species" = "corrected_species") ) 

# On cherche les valeurs a et b de toutes ces espèces
biomass_Syn <- rfishbase::length_weight(
  species_list = Synonyms$Species,
  fields = c("Species", "a", "b"), #NULL,  #pour récupérer toutes les colonnes 
  server = c("fishbase", "sealifebase"),
  version = "latest"
)

# On ré-assigne le nom d'"origine" à tous les synonymes
biomass_Syn2 <- left_join(biomass_Syn, Synonyms[,c("synonym","Species")], by = c("Species" = "Species"))

#on moyenne les valeurs 
biomass_Syn <- biomass_Syn2 %>% 
  group_by(synonym) %>%
  summarise(mean_a = mean(a), 
            mean_b = mean(b), 
            sd_a = sd(a), 
            sd_b = sd(b))

#Il reste x espèces issus des AMP dont aucune valeur n'est renseigné dans fishbase (même pour des homonymes)
setdiff(Species_MPA , biomass_Syn$synonym) # les espèces de MPA qui manquent à Fishbase

write.csv2(setdiff(Species_MPA , biomass_Syn$synonym),"fishbase_missing.csv")
write.csv2(biomass_Syn, "fishbase_biomass.csv")

# ajouter "à la main" des valeur a et b aux espèces manquantes à fishbase. Deux méthodes :
# 1 - Prendre un poisson de la même "morphologie" (indiqué par Gilles) 
# 2 - Récupérer la moyenne de toutes les espèces d'un même genre (indiqué par Gilles)
taxa <- rfishbase::load_taxa() # Récupérer toutes la taxo présente dans fishbase
specific_species <- taxa %>%
  filter(Genus %in% c("Synchiropus")) 

biomass_tmp <- rfishbase::length_weight(
  species_list = specific_species$Species, 
  # species_list = c("Zebrasoma scopas"),
  fields = c("Species", "a", "b"), #NULL,  #pour récupérer toutes les colonnes 
  server = c("fishbase", "sealifebase"),
  version = "latest"
)
#faire la moyenne des a et b de toutes les entrée de toutes les espcèes selectionnées
mean(biomass_tmp$a)
mean(biomass_tmp$b)
sd(biomass_tmp$a)
sd(biomass_tmp$b)
# Entrer les valeurs dans "fish_biomass_corrected.csv"

# lire le fichier 
biomass <- read.csv("fishbase_biomass_corrected.csv", sep = ";", dec = ",")
# on assigne les valeurs de biomass à toutes les espèces et leur synonymes
DB_MPA_wB <- left_join(DB_MPA, biomass, by = c("Species" = "synonym"))
#On ajoute les synonymes
#biomass <- left_join(Synonyms,biomass, by= c("Species" = "synonym"))
# on assigne les valeurs de biomasse à toutes les espèces d'AMP
#DB_MPA_wB <- left_join(DB_MPA_2024, biomass, by = c("Species" = "Species"))


# Les espèces de DB_MPA dont il manque encore les valeurs a et b 
unique(DB_MPA_wB[which(is.na(DB_MPA_wB$mean_a)),]$Species)






#Length_Weigth(fish_list = c("Zebrasoma scopas", "Salmo trutta"))
#biomass_MPA <- Length_Weigth(fish_list = unique(DB_MPA$Species))
#biomass_Mo <- Length_Weigth(fish_list = unique(DB_Mo$GENUS.SPECIES))
#biomass_PF <- Length_Weigth(fish_list = unique(DB_PF$GENUS.SPECIES))

#biomass_original <- Length_Weigth(fish_list = correction$original_species)
#biomass_corrected <- Length_Weigth(fish_list = correction$corrected_species)
#
##merger les dataframe pou récuperer le plus de valeur possible
#biomass <- rbind(biomass_original, biomass_corrected, biomass_MPA)
#biomass <- distinct(biomass)
#biomass
#
#ggplot(biomass_Mo, aes(x = mean_a, y = mean_b )) + geom_point()
#

#
#biomass_wC <- left_join(biomass, correction[,c("original_species","corrected_species")], by = c("Species" = "corrected_species"))
#biomass_wC <- left_join(biomass_wC, correction[,c("original_species","corrected_species")], by = c("Species" = "original_species"))
#biomass_wC <- left_join(biomass_wC,DB_PF[,c("GENUS.SPECIES","FAMILY")], by = c("Species"= "GENUS.SPECIES"))
#biomass_wC <- left_join(biomass_wC,DB_PF[,c("GENUS.SPECIES","FAMILY")], by = c("original_species"= "GENUS.SPECIES", "FAMILY" = "FAMILY"))
#biomass_wC <- left_join(biomass_wC,DB_PF[,c("GENUS.SPECIES","FAMILY")], by = c("corrected_species"= "GENUS.SPECIES", "FAMILY" = "FAMILY"))
#
#
#Species <- left_join(biomass, correction[,c("original_species","corrected_species")], by = c( "Species" = "original_species"))
#
##Species <- ifelse(!is.na(biomass_MPA_wC$corrected_species), biomass_MPA_wC$corrected_species,ifelse(!is.na(biomass_MPA_wC$original_species),biomass_MPA_wC$original_species, biomass_MPA_wC$Species ))
#Species <- c(biomass_wC$Species, biomass_wC$original_species, biomass_wC$corrected_species)
#Species <- Species[which(!is.na(Species))]
#setdiff(Species , Species_MPA) # Les espèces qui n'ont pas été trouvé dans fish base avec MPA tel quel mais qui ont pu être corrigé en cherchant d'autres noms (les espèces originales et corrigé ici)
#setdiff(Species_MPA , Species) # les espèces de MPA qui manquent à Fishbase
#
#write.csv2(setdiff(Species_MPA , Species),"fishbase_missing2.csv")
#write.csv2(biomass_wC, "fishbase_biomass.csv")
#
#DB_MPA_wB <- left_join(DB_MPA,biomass_Mo, by = c("Species" = "Species"))
#
#unique(DB_MPA_wB[which(is.na(DB_MPA_wB$mean_a )),c("FAMILY","Species")])
#group_by(DB_MPA_wB) %>%
#  mutate(valeur_a = ifelse(is.na(mean_a), mean(mean_a, na.rm = TRUE), mean_a)) %>%
#  ungroup()
#
#unique(DB_PF$FAMILY)[order(unique(DB_PF$FAMILY), decreasing = T)]




