# AUTHOR: Tim Staples & Valerio Tettamanti
# SCRIPT PURPOSE: clean and process eDNA data from
# restored oyster baskets in Moreton Bay, Australia

rm(list=ls())
library(tidyverse)

setwd("/Users/uqtstapl/Dropbox/Tim/DECRA/researchProjects/completedProjects/oysterReefs/oyster-rest-edna")
source("./tools/Relative Axis Point.R")

# load in species trait data from
# https://doi.org/10.6084/m9.figshare.27620676
load("./datasets/marineSpeciesTraits.RData")
speciesList$feedingType = as.factor(speciesList$feedingType)

# read data ####
df1 = readxl::read_xlsx('datasets/WLM606599_250311_oyster_primers_rd1.xlsx', sheet = 3)

df2 = readxl::read_xlsx('datasets/WLM607314_250112_roysterprimers_d2.xlsx', sheet = 3)

df1_metadata = readxl::read_xlsx('datasets/WLM606599_250311_oyster_primers_rd1.xlsx', sheet = 1, skip = 21)

df2_metadata = readxl::read_xlsx('datasets/WLM607314_250112_roysterprimers_d2.xlsx', sheet = 1, skip = 21)

metadata = as.data.frame(rbind(df1_metadata, df2_metadata))

# we want to keep only the ROB/CONTROL data
metadata = metadata[grepl("rob|control", tolower(metadata$ClientSampleID)),]

df1Long = pivot_longer(df1, cols=colnames(df1)[-(1:7)], names_to="sampleNumber", values_to="seqReads")

df2Long = pivot_longer(df2, cols=colnames(df2)[-(1:7)], names_to="sampleNumber", values_to="seqReads")

dfAll = rbind(df1Long, df2Long)

# merge in metdata
dfAll = merge(metadata, dfAll, by.x = "UID", by.y = "sampleNumber", all.x = F, all.y = T)

# add in ROB time

robMeta = data.frame(sort(unique(dfAll$robN)))
write.csv(robMeta, "./outputs/robList.csv")

# create ROB/control factor ####

dfAll$robN = dfAll$ClientSampleID
dfAll$robN[grepl("ROB400", dfAll$robN)] = gsub("ROB400-", "ROB", dfAll$robN[grepl("ROB400", dfAll$robN)])
isRob = grepl("-", dfAll$robN)
dfAll$robN[isRob] = substr(dfAll$robN[isRob],
                           1, 
                           regexpr("-", dfAll$robN[isRob])-1)
dfAll$robN[grepl("Control", dfAll$robN)] = "ControlRound2"
dfAll$robN[grepl("ROBCONTROL", dfAll$robN)] = "ControlRound1"
dfAll$robN[dfAll$robN == "ROB400"] = "ROB1"

# TAXONOMIC HARMONIZATION ####

library(worrms)
taxRef = unique(dfAll$TaxID)

if(!file.exists("./datasets/taxid_to_alphaid_v1.csv")){
  taxRefDF = do.call("rbind", lapply(taxRef, function(x){
    print(x)
    a = try(wm_record_by_external(id = x, type="ncbi"))
    
    if(class(a) == "try-error"){return(NULL)}
    
    a[sapply(a, is.null)] = NA
    a = as.data.frame(a)
    a$ncbiID = x
    return(a)
  }))
  write.csv(taxRefDF, "./datasets/taxid_to_alphaid_v1.csv")
  
} else {
  taxRefDF = read.csv("./datasets/taxid_to_alphaid_v1.csv")
}

taxRefDF$ncbiID = as.numeric(taxRefDF$ncbiID)

#           remove root entries ####

# how many with zero occurrences (from wide-to-long pivot)?
table(dfAll$seqReads > 0)

# remove absences
dfAll = droplevels(dfAll[dfAll$seqReads > 0,])

# how many root?
table(dfAll$ScientificName == "root") / nrow(dfAll)

tapply(nchar(dfAll$Sequence), dfAll$ScientificName == "root", summary)

sum(dfAll$seqReads[dfAll$ScientificName == "root"])

# remove the "root" that has no taxonomic information
dfAll = droplevels(dfAll[dfAll$ScientificName != "root",])

head(taxRefDF[!is.na(taxRefDF$genus) & is.na(taxRefDF$family),])

#           remove no worms entries ####

# how many NCBI IDs had an entry in WORMs?
length(unique(dfAll$TaxID[dfAll$TaxID %in% taxRefDF$ncbiID]))
summary(dfAll$TaxID %in% taxRefDF$ncbiID)
sum(dfAll$seqReads[dfAll$TaxID %in% taxRefDF$ncbiID]) / sum(dfAll$seqReads)

noWORMS = as.data.frame(table(dfAll$ScientificName[!dfAll$TaxID %in% taxRefDF$ncbiID],
                              dfAll$Rank[!dfAll$TaxID %in% taxRefDF$ncbiID]))
noWORMS = noWORMS[noWORMS$Freq > 0,]
noWORMS = noWORMS[order(noWORMS$Freq, decreasing=TRUE),]
colnames(noWORMS) = c("NCBItaxa", "NCBIrank", "occurrenceFrequency")
write.csv(noWORMS, "./outputs/noWORMSrecord.csv")

# INTEGRATE WORMS INTO ROB DATA ####

wormsMergeDF = taxRefDF[,c("ncbiID", "scientificname", "status", "rank", 
                           "kingdom", "phylum", "class",
                           "order", "family", "genus", "isMarine", "isBrackish", "match_type")]
colnames(wormsMergeDF)[c(2,4)] = c("wormsName", "wormsRank")

dfWorms = merge(dfAll, wormsMergeDF,
                by.x="TaxID", by.y="ncbiID", all.x=TRUE, all.y=FALSE, sort=FALSE)

#            remove non-marine/non-brackish taxa ####

# check for non-marine & non-brackish taxa. These records have NAs as well as 0s
taxBiome = as.data.frame(table(taxRefDF$isMarine,
                               taxRefDF$isBrackish,
                               taxRefDF$isFreshwater,
                               taxRefDF$isTerrestrial))
colnames(taxBiome) = c("isMarine", "isBrackish", "isFreshwater", "isTerrestrial", "count")
taxBiome = taxBiome[order(taxBiome$count, decreasing=TRUE),]

# there are also NAs, potentially for obligate parasites/ microbiome?
taxBiomeNA = as.data.frame(table(is.na(taxRefDF$isMarine),
                                 is.na(taxRefDF$isBrackish),
                                 is.na(taxRefDF$isFreshwater),
                                 is.na(taxRefDF$isTerrestrial)))
colnames(taxBiomeNA) = c("isMarine", "isBrackish", "isFreshwater", "isTerrestrial", "count")
taxBiomeNA = taxBiomeNA[order(taxBiomeNA$count, decreasing=TRUE),]

marineBrackish = (taxRefDF$isMarine & !is.na(taxRefDF$isMarine)) | (taxRefDF$isBrackish & !is.na(taxRefDF$isBrackish))
marineBrackish[is.na(taxRefDF$isMarine) & is.na(taxRefDF$isMarine)] = FALSE

nonMarineTaxa = as.data.frame(table(dfWorms$wormsName[dfWorms$wormsName %in% taxRefDF$scientificname[!marineBrackish]]))
colnames(nonMarineTaxa) = c("wormsTaxa", "occurrenceFrequency")
nonMarineTaxa <- nonMarineTaxa[order(nonMarineTaxa$occurrenceFrequency, decreasing=TRUE),]
write.csv(nonMarineTaxa, "./outputs/nonMarineTaxa.csv")

# now remove non-marine/non-brackish records

dfMarine = droplevels(dfWorms[dfWorms$wormsName %in% taxRefDF$scientificname[marineBrackish],])

# TAXA GROUPING ####

# pick multi-cellular, likely ROB-resident groups
taxaGroups = c("Cnidarians", "Crustaceans",
               "Fish", "Platyhelminthes", "Macroalgae",
               "Molluscs", "Nematodes", 
               "Sponges", "Annelids")

dfMarine$Group[dfMarine$Group == "Flatworms"] = "Platyhelminthes"
dfMarine$Group[dfMarine$Group == "Roundworms"] = "Nematodes"
dfMarine$Group[dfMarine$Group == "Worms"] = "Annelids"

taxCols =  c(
  "Bryozoans"     = "#1B9E77",  # Teal green
  "Cnidarians"    = "#E31A1C",  # Orange
  "Crustaceans"   = "#7570B3",  # Purple
  "Echinoderms"   = "#E7298A",  # Magenta pink
  "Fish"          = "#A6CEE3",  # Olive green
  "Platyhelminthes"     = "#E6AB02",  # Mustard yellow
  "Macroalgae"   = "#66A61E",  # Light blue
  "Molluscs"      = "#FC8D62",  # Salmon orange
  "Plants"        = "#B2DF8A",  # Light green
  "Red algae"     = "#D95F02",  # Vivid red
  "Ribbon worms"  = "#A6761D",  # Earthy brown
  "Nematodes"    = "#666666",  # Dark grey
  "Sponges"       = "#1F78B4",  # Rich blue
  "Tunicates"     = "#CAB2D6",  # Soft lavender
  "Annelids"         = "#FFD92F"   # Bright yellow
)


# separate macroalgae from microalgae
algae = sort(unique(dfMarine$genus[grepl("algae", dfMarine$Group)]))
macroAlgae = c("Caloglossa", "Cladophora", "Cladosiphon", "Leathesia",
               "Sargassum")
dfMarine$Group[dfMarine$genus %in% macroAlgae] = "Macroalgae"

#             Include only multicellular taxonomic groups ####

# add species for taxa that have it
dfMarine$speciesName = NA
dfMarine$speciesName[dfMarine$wormsRank %in% c("Species", "Sub-species")] = dfMarine$wormsName[dfMarine$wormsRank %in% c("Species", "Sub-species")]

dfMulti = droplevels(dfMarine[dfMarine$Group %in% taxaGroups,])

# Are there taxa in "Other" that are likely residents? Most are indistinguishable
# beyond kingdom/subkingdom, which is useless for us
table(dfMulti$wormsRank[dfMulti$Group == "Other"])
sort(table(dfMulti$class[dfMulti$wormsRank %in% c("Genus", "Family", "Species") & dfMulti$Group == "Other"]))

sort(table(dfMulti$wormsRank[dfMulti$Group == "Other"]), decreasing=TRUE)

# there's some ray-finned fish that aren't added to the Fish Group
dfMulti$Group[dfMulti$class == "Teleostei"] = "Fish"

taxCols = taxCols[taxaGroups]

pdf("./figures/taxonomicFidelity.pdf", height=9, width=6, useDingbats = FALSE)
par(mfrow=c(2,1), mar=c(3,3,0.5,0.5), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

# This is a "proportion of unique IDs" fidelity graph
plot(NULL, xlim=c(-0.5,7), ylim=c(0,1.05), xaxt="n", xlab="", ylab="")
abline(v=1:7, col="grey85", lty="31")
axis(side=1, at=1:7, labels=c("species", "genus", "family", "order", "class", "phylum", "kingdom"))
mtext(side=2, line=2, text="Proportion of unique IDs", las=0)
mapply(tax=taxaGroups, n=1:length(taxaGroups), function(tax, n){
  
a = droplevels(dfMulti[dfMulti$Group == tax & !duplicated(dfMulti$wormsName),])
aCumSum = colSums(!is.na(a[,c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")]))

# some groups (flatworms) that don't have IDs for class/order, mucking up the graph
# so let's make sure we exclude drops
plotDF = cbind(1:7, aCumSum)
plotDF = plotDF[c(1, which(diff(plotDF[,2]) >= 0)+1),]

points(y=plotDF[,2] / nrow(a), x=plotDF[,1], pch=16, col=taxCols[tax])
lines(y=plotDF[,2] / nrow(a), x=plotDF[,1],  col=taxCols[tax])
text(x=1, y=(aCumSum / nrow(a))[1], labels=tax, pos=2, col=taxCols[tax])
})
text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
     adj=0, labels=expression(bold("(A) ")*"Proportional fidelty of taxon IDs"))

# add overall
ovFid = colSums(!is.na(dfMulti[dfMulti$Group %in% taxaGroups & !duplicated(dfMulti$wormsName),
                             c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")]))
ovFid = cbind(1:7, ovFid)
ovFid = ovFid[c(1, which(diff(ovFid[,2]) >= 0)+1),]

points(y=ovFid[,2] / ovFid["kingdom",2], x=ovFid[,1], pch=16, col="black", cex=1.25)
lines(y=ovFid[,2] / ovFid["kingdom",2], x=ovFid[,1],  col="black", lwd=1.5)
text(x=1, y=(ovFid[1,2] / ovFid["kingdom",2]), labels="Overall", pos=2, col="black", font=2)

# This is a "proportion of presences" fidelity graph
plot(NULL, xlim=c(-1,7), ylim=c(0,1.05), xaxt="n", xlab="", ylab="")
abline(v=1:7, col="grey85", lty="31")
axis(side=1, at=1:7, labels=c("species", "genus", "family", "order", "class", "phylum", "kingdom"))
mtext(side=2, line=2, text="Proportion of occurrences", las=0)
mapply(tax=taxaGroups, n=1:length(taxaGroups), function(tax, n){
  a = droplevels(dfMulti[dfMulti$Group == tax,])
  aCumSum = colSums(!is.na(a[,c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")]))
  
  # some groups (flatworms) that don't have IDs for class/order, mucking up the graph
  # so let's make sure we exclude drops
  plotDF = cbind(1:7, aCumSum / nrow(a))
  plotDF = plotDF[c(1, which(diff(plotDF[,2]) >= 0)+1),]
  
  points(y=plotDF[,2], x=plotDF[,1], pch=16, col=taxCols[tax])
  lines(y=plotDF[,2], x=plotDF[,1],  col=taxCols[tax])
  text(x=1, y=plotDF[1,2], labels=tax, pos=2, col=taxCols[tax])
})

# add overall
ovFid = colSums(!is.na(dfMulti[dfMulti$Group %in% taxaGroups,
                             c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")]))
ovFid = cbind(1:7, ovFid)
ovFid = ovFid[c(1, which(diff(ovFid[,2]) >= 0)+1),]

points(y=ovFid[,2] / ovFid["kingdom",2], x=ovFid[,1], pch=16, col="black", cex=1.25)
lines(y=ovFid[,2] / ovFid["kingdom",2], x=ovFid[,1],  col="black", lwd=1.5)
text(x=1, y=(ovFid[1,2] / ovFid["kingdom",2]), labels="Overall", pos=2, col="black", font=2)


text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
     adj=0, labels=expression(bold("(B) ")*"Proportional fidelty of taxon occurrences"))

dev.off()

# next thing to do is to compare the identifiable fraction to the actual
# fidelity in terms of group richness (what % is identifiable to order vs how many
# orders are there?). There's no point using a 90% level that only has 2 or 3 groups.
pdf("./figures/resolvableVSrichness.pdf", height=5, width=8, useDingbats = FALSE)
par(mar=c(3,3,0.5,0.5), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

plot(NULL, xlim=log(c(1,400)), ylim=c(0,1), xaxt="n", xlab="", ylab="")
axis(side=1, at=log(c(1,10,100, 200, 300)), labels=c(1,10,100, 200, 300))
axis(side=1, at=log(c(seq(1,10,1), seq(10,150,10))), labels=NA, tcl=-0.125)

mtext(side=1, line=1.5, text="Group richness", las=0)
mtext(side=2, line=2, text="Proportion of unique IDs identifiable", las=0)
mapply(tax=taxaGroups, n=1:length(taxaGroups), function(tax, n){
  
  a = droplevels(dfMulti[dfMulti$Group == tax & !duplicated(dfMulti$wormsName),])
  aCumSum = colSums(!is.na(a[,c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")]))
  aRich = apply(a[,c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")], 2,
                function(x){length(unique(x))})
  
  # some groups (flatworms) that don't have IDs for class/order, mucking up the graph
  # so let's make sure we exclude drops
  plotDF = cbind(1:7, aCumSum, aRich)
  plotDF = plotDF[c(1, which(diff(plotDF[,2]) >= 0)+1),]
  
  points(y=plotDF[,2] / nrow(a), x=log(plotDF[,3]), pch=16, col=taxCols[tax])
  lines(y=plotDF[,2] / nrow(a), x=log(plotDF[,3]),  col=taxCols[tax])
  text(y=plotDF[,2] / nrow(a), x=log(plotDF[,3]), offset=0.25,
       labels=c("Sp", "Gn", "Fm", "Or", "Cl", "Ph", "Kn"), pos=4, col=taxCols[tax], cex=0.75)
  text(x=log(plotDF[1,3]), y=(plotDF[1,2] / nrow(a))[1], labels=tax, pos=1, col=taxCols[tax], font=2)
})

# overall patterns
a = droplevels(dfMulti[dfMulti$Group %in% taxaGroups & !duplicated(dfMulti$wormsName),])
aCumSum = colSums(!is.na(a[,c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")]))
aRich = apply(a[,c("speciesName", "genus", "family", "order", "class", "phylum", "kingdom")], 2,
              function(x){length(unique(x))})
plotDF = cbind(1:7, aCumSum, aRich)
plotDF = plotDF[c(1, which(diff(plotDF[,2]) >= 0)+1),]
points(y=plotDF[,2] / nrow(a), x=log(plotDF[,3]), pch=16, col="black", cex=1.25)
lines(y=plotDF[,2] / nrow(a), x=log(plotDF[,3]),  col="black", lwd=1.5)
text(y=plotDF[,2] / nrow(a), x=log(plotDF[,3]), 
     labels=c("Sp", "Gn", "Fm", "Or", "Cl", "Ph", "Kn"), pos=4, offset=0.25, col="black", cex=0.75)
text(x=log(plotDF[1,3]), y=(plotDF[1,2] / nrow(a))[1], labels="Overall", pos=1, col="black", font=2)

dev.off()

# CONTROL FILTERING ####

controlRecords = droplevels(dfMulti[grepl("control", tolower(dfMulti$ClientSampleID)),])

controlTaxa = as.data.frame(table(controlRecords$wormsName))
colnames(controlTaxa) = c("wormsName", "count")
controlTaxa$Group = dfMulti$Group[match(controlTaxa$wormsName, dfMulti$wormsName)]

controlTaxa = merge(controlTaxa, wormsMergeDF,
                    by.x="wormsName", by.y="wormsName", all.x=TRUE, all.y=FALSE)
controlTaxa[order(controlTaxa$count, decreasing=TRUE), c("wormsName", "count")]

controlFam = droplevels(controlTaxa[controlTaxa$wormsRank %in% c("Species", "Genus", "Family"),])
controlFamRecords = droplevels(controlRecords[controlRecords$wormsRank %in% c("Species", "Genus", "Family"),])

controlFamOcc = table(dfMulti$wormsName, dfMulti$ClientSampleID)#, controlFamRecords$CollectionDate)
#controlFamOcc[controlFamOcc > 0] = 1

controlTable = data.frame(taxa = rownames(controlFamOcc),
                          group = dfMulti$Group[match(rownames(controlFamOcc), dfMulti$wormsName)],
                          rank = dfMulti$Rank[match(rownames(controlFamOcc), dfMulti$wormsName)],
                          control1Count = rowSums(controlFamOcc[,grepl("ROBCONTROL", colnames(controlFamOcc))] > 0),
                          control2Count = rowSums(controlFamOcc[,grepl("Control", colnames(controlFamOcc))] > 0),
                          rob1Count = rowSums(controlFamOcc[,grepl("ROB400", colnames(controlFamOcc))] > 0),
                          rob2Count = rowSums(controlFamOcc[,!grepl("ROBCONTROL|Control|ROB400", colnames(controlFamOcc))] > 0))
rownames(controlTable) = NULL
controlTable = controlTable[rowSums(controlTable[,c("control1Count", "control2Count")]) > 0,]
controlTable = controlTable[order(controlTable$control1Count + controlTable$control2Count, decreasing=TRUE),]

controlTable$contamDecision = ifelse(controlTable$control1Count > 0 & controlTable$control2Count > 0,
                                     "exclude", "keep")
controlTable$contamDecision[controlTable$taxa == "Saccostrea"] = "keep"

write.csv(controlTable, "./outputs/controlContaminationTable.csv")

#             remove contamination taxa ####

controlTableFilled <- read.csv("./outputs/controlContaminationTableFilled.csv")

dfRob = droplevels(dfMulti[!dfMulti$ScientificName %in% controlTableFilled$taxa[controlTableFilled$keepExclude == "exclude"],])

#             remove control data from dataset ####

dfRob = dfRob[!grepl("control", tolower(dfRob$ClientSampleID)),]

#             save filtered data ####

write.csv(dfRob, "./datasets/filteredData.csv")