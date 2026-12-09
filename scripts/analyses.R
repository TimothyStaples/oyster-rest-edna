# AUTHOR: Tim Staples & Valerio Tettamanti
# SCRIPT PURPOSE: conduct analyses on eDNA data from
# restored oyster baskets in Moreton Bay, Australia

rm(list=ls())
library(tidyverse)
library(lme4)
library(performance)
library(DHARMa)

setwd("/Users/uqtstapl/Dropbox/Tim/DECRA/researchProjects/completedProjects/oysterReefs/oyster-rest-edna")
source("./tools/Relative Axis Point.R")

bayesSimulate = function(model){ createDHARMa(
  simulatedResponse = t(posterior_predict(model)),
  observedResponse = model$data[,1],
  fittedPredictedResponse = apply(t(posterior_epred(model)), 1, mean),
  integerResponse = TRUE)
}

# import data ####

dfRob <- read.csv("./datasets/filteredData.csv")

# taxon names & colours ####

taxaGroups = c("Cnidarians", "Crustaceans",
               "Fish", "Platyhelminthes", "Macroalgae",
               "Molluscs", "Nematodes", 
               "Sponges", "Annelids")

dfRob$Group[dfRob$Group == "Flatworms"] = "Platyhelminthes"
dfRob$Group[dfRob$Group == "Roundworms"] = "Nematodes"
dfRob$Group[dfRob$Group == "Worms"] = "Annelids"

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

# taxon trait data ####

load("./datasets/marineSpeciesTraits.RData")
speciesList$feedingType = as.factor(speciesList$feedingType)

# separate groups for filter-feeding vs grazing molluscs
molluscFeeding = t(sapply(sort(unique(dfRob$genus[dfRob$Group == "Molluscs"])),
                          function(x){table(speciesList$feedingType[speciesList$taxGenus == x])}))
molluscFeedingDominant = data.frame(totalCount = rowSums(molluscFeeding),
                                    dominantFeeding = as.factor(colnames(molluscFeeding)[apply(molluscFeeding, 1, which.max)]),
                                    dominantProp = apply(molluscFeeding, 1, max) / rowSums(molluscFeeding))
molluscFeedingDominant$feedingCat = molluscFeedingDominant$dominantFeeding
levels(molluscFeedingDominant$feedingCat) = list("Grazer" = c("DepositFeeder", "Grazer", "Herbivore",
                                                              "Grazer-OnAlgae", "DetritusFeeder"),
                                                 "Predator" = c("Carnivore", "Predator-OnMobilePrey",
                                                                "Predator-OnSessilePrey", "Scavenger"),
                                                 "FilterFeeder" = "FilterFeeder",
                                                 "Other" = c("Symbiotic", "Symbiotic-WithChemosymbionts"))
molluscFeedingDominant$feedingCat[rownames(molluscFeedingDominant) %in% c("Limecola", "Monia", "Nanostrea",
                                                                          "Nipponomysella", "Scintillula",
                                                                          "Trichomya")] = "FilterFeeder"

# diversity estimation ####
#                 genus ####

# just data with genus level observations
dfRobGenus = droplevels(dfRob[!is.na(dfRob$genus) & !is.na(dfRob$robN),])

write.csv(dfRobGenus, "./outputs/filteredGenusSequence.csv")

# calculate diversity from summed replicates. For each taxa group by sample combination
# count the number of unique gera observed
divDF = as.data.frame(tapply(dfRobGenus$genus,
                             list(dfRobGenus$Group, 
                                  dfRobGenus$ClientSampleID),
                             function(x){length(unique(x))}))

# NAs can be treated as zeros here
divDF[is.na(divDF)] = 0
divDF$Group = rownames(divDF)

# pivot to long-form for modelling
divDF = as.data.frame(pivot_longer(divDF, cols=1:(ncol(divDF)-1)))
divDF = droplevels(divDF[divDF$Group %in% taxaGroups,])
colnames(divDF) = c("group", "sampleID", "S")

# add in rob name and collection data
divDF$robN = dfRobGenus$robN[match(divDF$sampleID, dfRobGenus$ClientSampleID)]
divDF$collectionDate = dfRobGenus$CollectionDate[match(divDF$sampleID, dfRobGenus$ClientSampleID)]

# add in ROB ages from the csv.
robAge <- read.csv("./outputs/robListAge.csv")
divDF$age = robAge$age[match(divDF$robN, robAge$ClientSampleID)]

# convert 9 month age to 0
divDF$ageT = divDF$age - 6

#                 family ####

# just data with genus level observations
dfRobFamily = droplevels(dfRob[!is.na(dfRob$family) & !is.na(dfRob$robN),])

write.csv(dfRobFamily, "./outputs/filteredFamilySequence.csv")

# calculate diversity from summed replicates. For each taxa group by sample combination
# count the number of unique gera observed
famDiv = as.data.frame(tapply(dfRobFamily$family,
                              list(dfRobFamily$Group, 
                                   dfRobFamily$ClientSampleID),
                              function(x){length(unique(x))}))

# NAs can be treated as zeros here
famDiv[is.na(famDiv)] = 0
famDiv$Group = rownames(famDiv)

# pivot to long-form for modelling
famDiv = as.data.frame(pivot_longer(famDiv, cols=1:(ncol(famDiv)-1)))
famDiv = droplevels(famDiv[famDiv$Group %in% taxaGroups,])
colnames(famDiv) = c("group", "sampleID", "Sf")

divDF = merge(divDF, famDiv, by.x=c("group", "sampleID"), by.y=c("group", "sampleID"),
              all.x=TRUE, all.y=TRUE, sort=FALSE)

# compare family and genus richness estimates (per ROB sample)
plot(jitter(log(divDF$Sf+1), amount=0.1) ~ jitter(log(divDF$S+1), amount=0.1), col=taxCols[match(divDF$group, names(taxCols))], pch=16,
     xlab="Genus richness", ylab="Family richness")
abline(0,1, lty="31")
cor(divDF$S, divDF$Sf)

# diversity over time model ####

library(brms)
genusM3noAge <- brm(S ~ -1 + group + (1|robN), family=poisson, data = divDF,
                    iter=10000,
                    prior = prior(normal(0, 5), class = b) +
                      prior(cauchy(0, 2), class = sd))
genusM3 <- brm(S ~ -1 + ageT * group + (1|robN), family=poisson, data = divDF,
               iter=10000,
               prior = prior(normal(0, 5), class = b) +
                 prior(cauchy(0, 2), class = sd))
plot(bayesSimulate(genusM3))
performance(genusM3)
compare_performance(genusM3noAge, genusM3)

# intercept vs slope plot
pdf("./Figures/taxaIntSlope.pdf", height=5, width=6.5, useDingbats = FALSE)
par(mar=c(3,3,1,1), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

plot(NULL, xlim=c(-1.75,4), ylim=c(-0.08,0.05), xaxt="n", xlab="", ylab = "")
abline(h=0, lty="31")
axis(side=1, at=log(c(0.5,1,5,10, 20, 30)), labels=c(0.5,1,5,10, 20, 30))
axis(side=1, at=log(c(seq(0.1,1,0.1), seq(1,30,1))), labels=NA, tcl=-0.125)
mtext(side=1, line=1.5, text="Genus diversity at nine months (group intercept)")
mtext(side=2, line=2.25, text="Slope of genus diversity change over time", las=0)

hypText = c("ageT = 0",
            paste0("ageT + ageT:group", sort(unique(divDF$group))[-1], " = 0"))
brmSlope = hypothesis(genusM3, hypText)$hypothesis
brmInt = summary(genusM3)$fixed[!grepl("\\:|ageT", rownames(summary(genusM3)$fixed)),]

plotCols = taxCols[match(sort(unique(divDF$group)), names(taxCols))]

points(y=brmSlope$Estimate,
       x= brmInt$Estimate,
       pch=16, col=plotCols,
       cex = 1)
segments(x0 = brmInt$Estimate, x1 = brmInt$Estimate,
         y0 = brmSlope$CI.Lower, y1 = brmSlope$CI.Upper,
         col=plotCols)
segments(x0 = brmInt$`u-95% CI`, x1 = brmInt$`l-95% CI`,
         y0 = brmSlope$Estimate, y1 = brmSlope$Estimate,
         col=plotCols)

text(y=brmSlope$Estimate + 0.001,
     x= brmInt$Estimate,
     col=plotCols,
     labels=names(plotCols), pos=4)
dev.off()

# family level model ####

familyM3 <- brm(Sf ~ ageT * group + (1|robN), family=poisson, data = divDF,
                iter=10000,
                prior = brms::prior(normal(0, 5), class = b) +
                  brms::prior(cauchy(0, 2), class = sd))

brmIntFamily = summary(familyM3)$fixed[!grepl("\\:|ageT", rownames(summary(familyM3)$fixed)),]
brmSlopeFamily = hypothesis(familyM3, hypText)$hypothesis

# intercept vs slope plot
pdf("./Figures/taxaIntSlopeFamily.pdf", height=5, width=6.5, useDingbats = FALSE)
par(mar=c(3,3,1,1), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

plot(NULL, xlim=c(-4,4), ylim=c(-0.08,0.05), xaxt="n", xlab="", ylab = "")
abline(h=0, lty="31")
axis(side=1, at=log(c(0.5,1,5,10, 20, 30)), labels=c(0.5,1,5,10, 20, 30))
axis(side=1, at=log(c(seq(0.1,1,0.1), seq(1,30,1))), labels=NA, tcl=-0.125)
mtext(side=1, line=1.5, text="Family richness at nine months (group intercept)")
mtext(side=2, line=2.25, text="Slope of family richness change over time", las=0)

plotCols = taxCols[match(unique(divDF$group), names(taxCols))]

points(y=brmSlopeFamily$Estimate,
       x= brmIntFamily$Estimate,
       pch=16, col=plotCols,
       cex = 1)
segments(x0 = brmIntFamily$Estimate, x1 = brmIntFamily$Estimate,
         y0 = brmSlopeFamily$CI.Lower, y1 = brmSlopeFamily$CI.Upper,
         col=plotCols)
segments(x0 = brmIntFamily$`u-95% CI`, x1 = brmIntFamily$`l-95% CI`,
         y0 = brmSlopeFamily$Estimate, y1 = brmSlopeFamily$Estimate,
         col=plotCols)

text(y=brmSlopeFamily$Estimate + 0.001,
     x= brmIntFamily$Estimate,
     col=plotCols,
     labels=names(plotCols), pos=4)
dev.off()

# mollusc class diversity ####

dfMoll = droplevels(dfRobGenus[dfRobGenus$Group == "Molluscs",])
dfMollfam = droplevels(dfRobFamily[dfRobFamily$Group == "Molluscs",])

# calculate diversity from summed replicates. For each taxa group by sample combination
# count the number of unique gera observed
mollDiv = as.data.frame(tapply(dfMoll$genus,
                               list(dfMoll$class, 
                                    dfMoll$ClientSampleID),
                               function(x){length(unique(x))}))

# NAs can be treated as zeros here
mollDiv[is.na(mollDiv)] = 0
mollDiv$Group = rownames(mollDiv)

# pivot to long-form for modelling
mollDiv = as.data.frame(pivot_longer(mollDiv, cols=1:(ncol(mollDiv)-1)))
colnames(mollDiv) = c("class", "sampleID", "S")

# add in rob name and collection data
mollDiv$robN = dfRobGenus$robN[match(mollDiv$sampleID, dfRobGenus$ClientSampleID)]
mollDiv$collectionDate = dfRobGenus$CollectionDate[match(mollDiv$sampleID, dfRobGenus$ClientSampleID)]

mollDiv$age = robAge$age[match(mollDiv$robN, robAge$ClientSampleID)]

# convert 6 month age to 0
mollDiv$ageT = mollDiv$age - 6

# add family diversities
mollFam = as.data.frame(tapply(dfMollfam$family,
                               list(dfMollfam$class, 
                                    dfMollfam$ClientSampleID),
                               function(x){length(unique(x))}))

# NAs can be treated as zeros here
mollFam[is.na(mollFam)] = 0
mollFam$Group = rownames(mollFam)

# pivot to long-form for modelling
mollFam = as.data.frame(pivot_longer(mollFam, cols=1:(ncol(mollFam)-1)))
colnames(mollFam) = c("class", "sampleID", "Sfam")
mollFam = mollFam[mollFam$class %in% c("Gastropoda", "Bivalvia"),]

mollDiv = merge(mollDiv, mollFam, by.x=c("class", "sampleID"), by.y=c("class", "sampleID"))

mollDivM <- brm(S ~ ageT * class + (1|robN), family=poisson, data = mollDiv,
                iter=10000,
                prior = prior(normal(0, 5), class = b) +
                  prior(cauchy(0, 2), class = sd))

hypText = c("ageT = 0",
            paste0("ageT + ageT:class", sort(unique(mollDiv$class))[-1], " = 0"))
mollSlope = hypothesis(mollDivM, hypText)$hypothesis
mollInt = summary(mollDivM)$fixed[!grepl("\\:|ageT", rownames(summary(mollDivM)$fixed)),]

mollDivMFam <- brm(Sfam ~ ageT * class + (1|robN), family=poisson, data = mollDiv,
                   iter=10000,
                   prior = prior(normal(0, 5), class = b) +
                     prior(cauchy(0, 2), class = sd))

predDF = expand.grid(ageT = seq(0,42, len=200),
                     class=unique(mollDiv$class))
mollPred = log(posterior_epred(mollDivM, newdata=predDF, re_formula=NA))
mollPred = cbind(predDF, data.frame(fit = exp(colMeans(mollPred)),
                                    uci = exp(apply(mollPred, 2, quantile, probs=c(0.975))),
                                    lci = exp(apply(mollPred, 2, quantile, probs=c(0.025)))))
mollPredFam = log(posterior_epred(mollDivMFam, newdata=predDF, re_formula=NA))
mollPredFam = cbind(predDF, data.frame(fit = exp(colMeans(mollPredFam)),
                                       uci = exp(apply(mollPredFam, 2, quantile, probs=c(0.975))),
                                       lci = exp(apply(mollPredFam, 2, quantile, probs=c(0.025)))))
mollCol = c("grey50", "black")
mollrgb = t(col2rgb(mollCol)/255)

pdf("./Figures/molluscDivOverTime.pdf", height=7, width=5, useDingbats = FALSE, bg="white")
par(mfrow=c(2,1), mar=c(0,0,0,0), oma=c(2,3,0.5,0.5), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)
plot(NULL, xlim=c(5,60), ylim=c(0,20), xaxt="n", xlab="", ylab="")
points(y=jitter(mollDiv$S, amount=0.2), x=mollDiv$age + c(-1,1)[as.factor(mollDiv$class)], 
       pch=c(16,1)[as.factor(mollDiv$class)],
       col=mollCol[as.factor(mollDiv$class)])
axis(side=1, at=c(9,21,42), labels=NA)
mtext(side=2, line=1.5, text="Genus richness", las=0)

legend(x=relative.axis.point(0.35,"x"), y=relative.axis.point(0.15,"y"), y.intersp=0.75,
       pch=c(16,1), col = mollCol, legend=c("Bivalvia", "Gastropoda"))

mapply(x=split(mollPred, f=mollPred$class), n=1:2, function(x,n){
  polygon(x=c(x$ageT, rev(x$ageT))+6,
          y=c(x$lci, rev(x$uci)), col=rgb(mollrgb[n,1], mollrgb[n,2], mollrgb[n,3],0.3), border=NA)
  lines(y=x$fit, x=x$ageT+6, lwd=2, col=mollCol[n])
  text(y=rev(x$fit)[1], x=rev(x$ageT)[1]+6, labels=x$class[1], pos=4, offset=1.25, col=mollCol[n])
})
text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
     labels="(A)", font=2, adj=0)

plot(NULL, xlim=c(5,60), ylim=c(0,15), xaxt="n", xlab="", ylab="")
points(y=jitter(mollDiv$Sfam, amount=0.2), x=mollDiv$age + c(-1,1)[as.factor(mollDiv$class)], pch=c(16,1)[as.factor(mollDiv$class)],
       col=mollCol[as.factor(mollDiv$class)])
axis(side=1, at=c(9,21,42), mgp=c(3,0.2,0))
mtext(side=1, line=1, text="Age of restored oyster reef (months)")
mtext(side=2, line=1.5, text="Family richness", las=0)

mapply(x=split(mollPredFam, f=mollPredFam$class), n=1:2, function(x,n){
  polygon(x=c(x$ageT, rev(x$ageT))+6,
          y=c(x$lci, rev(x$uci)), col=rgb(mollrgb[n,1], mollrgb[n,2], mollrgb[n,3],0.3), border=NA)
  lines(y=x$fit, x=x$ageT+6, lwd=2, col=mollCol[n])
  text(y=rev(x$fit)[1], x=rev(x$ageT)[1]+6, labels=x$class[1], pos=4, offset=1.25, col=mollCol[n])
})
text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
     labels="(B)", font=2, adj=0)
dev.off()

# quick compositional decomposition (ha!) of taxa groups ####

# this is a distance-based redundancy analysis, which takes compositional data
# and decomposes it into constrained axes along fixed effects of our choice,
# with the leftover variation getting binned into nMDS axes (like an ordination).
# the % of variation in the constrained axis tells us how much composition
# changes along the variable. In this case, our variable is ROB age.

# the below code loops through each taxa group, runs the distance-based RDA and
# makes a plot. To really see what's going on you'll need to open the PDFs
# in Illustrator etc and move the labels around.

library(vegan)
library(shape)
taxAgeEigen = do.call("rbind", lapply(taxaGroups, function(tax){
  
  print(tax)
  crust = droplevels(dfRobGenus[dfRobGenus$Group == tax,])
  crust$age = robAge$age[match(crust$robN, robAge$ClientSampleID)]
  crust$genus = as.factor(crust$genus)
  
  if(length(unique(crust$genus)) == 1){return(NULL)}
  
  crustComp = t(sapply(split(crust, f=crust$robN), function(x){
    a = table(x$genus, x$ClientSampleID)
    a[a>0] = 1
    rowSums(a) / 6
  }))
  
  crustAge = divDF$age[match(rownames(crustComp), divDF$robN)]
  crustDate = as.factor(divDF$collectionDate[match(rownames(crustComp), divDF$robN)])
  
  crustRDA <- dbrda(crustComp ~ crustAge, distance="bray")
  sppscores(crustRDA) <- wisconsin(crustComp)
  rdaEigen = eigenvals(crustRDA)
  
  crustScores = scores(crustRDA)
  
  a = anova.cca(crustRDA, permutations = 999, model="full", by="terms", returnF=TRUE)
  
  returnDF = data.frame(Group = tax,
                        obs = eigenvals(crustRDA)[1],
                        obsProp = summary(eigenvals(crustRDA))[2,1],
                        psuedoF = a[1,3],
                        p = a$`Pr(>F)`[1])
  
  pdf(paste0("./figures/taxaRDA/", tax, ".pdf"), height=5, width=5)
  par(mar=c(3,3,1,1), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)
  
  plot(rbind(crustScores$sites, crustScores$species) *1.25, type="n", axes=FALSE, xlab="", ylab="")
  abline(h=0, lty="31")
  abline(v=0, lty="31")
  points(crustScores$sites, cex=2)
  text(crustScores$sites, labels=crustAge, cex=0.75)
  
  axis(side=1)
  axis(side=2)
  mtext(side=1, line=1.5, text=paste0("RDA1 (", sprintf("%.2f", rdaEigen[1]*100), "%)"))
  mtext(side=2, line=2, text=paste0("MDS1 (", sprintf("%.2f", rdaEigen[2]*100), "%)"), las=0)
  
  arrows(x0=0, y0=0, 
         x1=crustScores$biplot[1], 
         y1=crustScores$biplot[2],
         lwd=2, col="red")
  text(crustScores$biplot, labels="Age", pos=2, col="red")
  
  if(tax == "Molluscs"){
    feedMatch = match(rownames(crustScores$species), rownames(molluscFeedingDominant))
    labelCol = c("darkgreen", "red", "blue", "grey")[as.factor(molluscFeedingDominant$feedingCat[feedMatch])]
  } else {
    labelCol = "black"
  }
  
  points(crustScores$species, pch=16, cex=0.5, col=labelCol)
  
  text(crustScores$species, labels=rownames(crustScores$species), font=3,
       pos=ifelse(crustScores$species[,1] > 0, 4, 2), cex=0.75, col=labelCol)
  
  text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
       adj=0, labels = tax)
  box()
  dev.off()
  
  return(returnDF)
  
}))

write.csv(taxAgeEigen, "./outputs/rdaEigenTable.csv")

# while we want to report the RDA-age importance for each taxa, I only want to show
# the top couple of taxa, augmented by some trait data.

load("./datasets/marineSpeciesTraits.RData")

pdf("./Figures/RDAtimeSignalAndBreakdowns.pdf", height=11, width=5.7, useDingbats = FALSE, bg="white")
par(mar=c(3,3,0,0), oma=c(2,1,1,1), mfrow=c(4,2), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

mapply(tax=c("Cnidarians", "Crustaceans", "Fish", "Flatworms", "Molluscs", "Worms", "Sponges"), 
       n=1:7,
       function(tax, n){
         print(tax)
         crust = droplevels(dfRobGenus[dfRobGenus$Group == tax,])
         crust$age = robAge$age[match(crust$robN, robAge$ClientSampleID)]
         crust$genus = as.factor(crust$genus)
         
         if(length(unique(crust$genus)) == 1){return(NULL)}
         
         crustComp = t(sapply(split(crust, f=crust$robN), function(x){
           a = table(x$genus, x$ClientSampleID)
           a[a>0] = 1
           rowMeans(a)
         }))
         
         crustAge = divDF$age[match(rownames(crustComp), divDF$robN)]
         crustDate = as.factor(divDF$collectionDate[match(rownames(crustComp), divDF$robN)])
         crustRDA <- dbrda(crustComp ~ crustAge, distance='bray')
         sppscores(crustRDA) <- wisconsin(crustComp)
         rdaEigen = eigenvals(crustRDA) / sum(eigenvals(crustRDA))
         crustScores = scores(crustRDA)
         
         taxaTotal = colSums(crustComp)
         
         plot(rbind(crustScores$sites, crustScores$species) * 1.75, type="n", axes=FALSE, xlab="", ylab="")
         abline(h=0, lty="31")
         abline(v=0, lty="31")
         points(crustScores$sites, pch=21, bg="white", cex=2)
         text(crustScores$sites, labels=crustAge, cex=0.75)
         
         axis(side=1, mgp=c(3,0.2,0))
         axis(side=2)
         mtext(side=1, line=1.5, text=paste0("RDA1 (", sprintf("%.2f", rdaEigen[1]*100), "%)"), cex=0.8)
         mtext(side=2, line=2, text=paste0("MDS1 (", sprintf("%.2f", rdaEigen[2]*100), "%)"), las=0, cex=0.8)
         
         Arrows(x0=0, y0=0, 
                x1=crustScores$biplot[1], 
                y1=crustScores$biplot[2],
                lwd=2, col="red", arr.type="triangle", arr.width=0.15, arr.length = 0.15)
         text(crustScores$biplot, labels="Age", pos=2, col="red", cex=0.8)
         
         catPoint=16
         catPointBase = 16
         catFont=rep(1, nrow(crustScores$species))
         catFontBase =1
         catCol=rep("black", nrow(crustScores$species))
         catColBase = "black"
         catSplit=rep(1, nrow(crustScores$species))
         
         # Molluscs are just split into bivalves vs gastropods
         if(tax == "Molluscs"){
           catPointBase = c(16,1)
           catFontBase = c(4,3)
           catColBase = c("black", "grey")
           
           catSplit = as.factor(dfRobGenus$class[match(rownames(crustScores$species), dfRobGenus$genus)])
           catPoint = catPointBase[catSplit]
           catFont = catFontBase[catSplit]
           catCol = catColBase[catSplit]
         }
         
         # Crustaceans are split by swimming vs walking
         if(tax == "Crustaceans"){
           
           habType = sapply(rownames(crustScores$species), function(x){
             a = speciesList$habitatType[speciesList$taxGenus == x]
             a = a[!is.na(a)]
             if(length(a) == 0){return(NA)}
             b = table(ifelse(grepl("Benthic", a), "Benthic", "Non-benthic"))
             return(names(b)[which.max(b)])
           })
           
           habType[c("Arenallianassa", "Phycomenes")] = "Benthic"
           habType[is.na(habType)] = "Non-benthic"
           catSplit = as.factor(habType)
           
           catPointBase = c(16,1)
           catFontBase = c(4,3)
           catColBase = c("black", "grey")
           
           catPoint = catPointBase[catSplit]
           catFont = catFontBase[catSplit]
           catCol = catColBase[catSplit]
           
         }
         
         # Fish we split by maximum size
         if(tax == "Fish"){
           
           maxSize = sapply(rownames(crustScores$species), function(x){
             a = speciesList$morphologySize[speciesList$taxGenus == x]
             return(mean(a, na.rm=TRUE))
           })
           catSplit = as.factor(maxSize < 30)
           levels(catSplit) = c("< 30cm", "≥ 30cm") 
           
           catPointBase = c(16,1)
           catFontBase = c(4,3)
           catColBase = c("black", "grey")
           
           catPoint = catPointBase[catSplit]
           catFont = catFontBase[catSplit]
           catCol = catColBase[catSplit]
           
         }
         
         if(tax == "Flatworms"){
           a = crust[!duplicated(crust$genus), c("genus", "order", "class")]
           a = a[order(a$genus),]
           
           type = c("Parasitic", "Parasitic", "Free-living", "Free-living")[as.factor(a$order)]
           type[a$genus %in% c("Archimacrostomum", "Paracatenula")] = "Free-living"
           catSplit = as.factor(type)
           
           catPointBase = c(16,1)
           catFontBase = c(4,3)
           catColBase = c("black", "grey")
           
           catPoint = catPointBase[catSplit]
           catFont = catFontBase[catSplit]
           catCol = catColBase[catSplit]
           
         }
         
         points(crustScores$species, pch=catPoint, cex=1, col=catCol)
         
         # only label taxa that were found in multiple ROBS
         genMat = rowSums(table(crust$genus, crust$robN) > 0)
         crustScores$species = crustScores$species[rownames(crustScores$species) %in% 
                                                     names(genMat)[genMat>2],]
         
         # do you want labels?
         if(FALSE){
           text(crustScores$species * 2.5, labels=rownames(crustScores$species), font=catFont[genMat>2],
                cex=0.5, col=catCol[genMat>2])
           segments(x0=crustScores$species[,1], x1=crustScores$species[,1] * 2.5,
                    y0=crustScores$species[,2], y1=crustScores$species[,2] * 2.5, lwd=0.5, col=catCol[genMat>2])
         }
         
         if(tax == "Molluscs"){legendFont = c(4,3)} else {legendFont = c(2,1)}
         
         legend(x=relative.axis.point(0, "x"), y=relative.axis.point(0.12, "y"),
                pch=catPointBase, col=catColBase, text.font = legendFont,
                legend=levels(as.factor(catSplit)),
                y.intersp=0.7, x.intersp=0.7, bty='n', cex=0.8)
         
         text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
              adj=0, labels = paste0("(",LETTERS[n],")"), font=2)
         text(x=relative.axis.point(0.1, "x"), y=relative.axis.point(0.955, "y"),
              adj=0, labels = tax, font=1)
         box()
         close.screen(n)
         
         return(rdaEigen[1])
         
       })

dev.off()

#       compositional change at family level ####

library(vegan)
library(shape)
taxAgeEigenFamily = do.call("rbind", lapply(taxaGroups, function(tax){
  
  print(tax)
  crust = droplevels(dfRobFamily[dfRobFamily$Group == tax,])
  crust$age = robAge$age[match(crust$robN, robAge$ClientSampleID)]
  crust$family = as.factor(crust$family)
  
  if(length(unique(crust$genus)) == 1){return(NULL)}
  
  crustComp = t(sapply(split(crust, f=crust$robN), function(x){
    a = table(x$family, x$ClientSampleID)
    a[a>0] = 1
    rowSums(a) / 6
  }))
  
  crustAge = divDF$age[match(rownames(crustComp), divDF$robN)]
  crustDate = as.factor(divDF$collectionDate[match(rownames(crustComp), divDF$robN)])
  
  crustRDA <- dbrda(crustComp ~ crustAge, distance="bray")
  sppscores(crustRDA) <- wisconsin(crustComp)
  rdaEigen = eigenvals(crustRDA)
  
  crustScores = scores(crustRDA)
  
  a = anova.cca(crustRDA, permutations = 999, model="full", by="terms", returnF=TRUE)
  
  returnDF = data.frame(Group = tax,
                        obs = eigenvals(crustRDA)[1],
                        obsProp = summary(eigenvals(crustRDA))[2,1],
                        psuedoF = a[1,3],
                        p = a$`Pr(>F)`[1])
  
  pdf(paste0("./figures/taxaRDA/", tax, ".pdf"), height=5, width=5)
  par(mar=c(3,3,1,1), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)
  
  plot(rbind(crustScores$sites, crustScores$species) *1.25, type="n", axes=FALSE, xlab="", ylab="")
  abline(h=0, lty="31")
  abline(v=0, lty="31")
  points(crustScores$sites, cex=2)
  text(crustScores$sites, labels=crustAge, cex=0.75)
  
  axis(side=1)
  axis(side=2)
  mtext(side=1, line=1.5, text=paste0("RDA1 (", sprintf("%.2f", rdaEigen[1]*100), "%)"))
  mtext(side=2, line=2, text=paste0("MDS1 (", sprintf("%.2f", rdaEigen[2]*100), "%)"), las=0)
  
  arrows(x0=0, y0=0, 
         x1=crustScores$biplot[1], 
         y1=crustScores$biplot[2],
         lwd=2, col="red")
  text(crustScores$biplot, labels="Age", pos=2, col="red")
  
  if(tax == "Molluscs"){
    feedMatch = match(rownames(crustScores$species), rownames(molluscFeedingDominant))
    labelCol = c("darkgreen", "red", "blue", "grey")[as.factor(molluscFeedingDominant$feedingCat[feedMatch])]
  } else {
    labelCol = "black"
  }
  
  points(crustScores$species, pch=16, cex=0.5, col=labelCol)
  
  text(crustScores$species, labels=rownames(crustScores$species), font=3,
       pos=ifelse(crustScores$species[,1] > 0, 4, 2), cex=0.75, col=labelCol)
  
  text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
       adj=0, labels = tax)
  box()
  dev.off()
  
  return(returnDF)
  
}))

write.csv(taxAgeEigenFamily, "./outputs/rdaEigenTable.csv")

# while we want to report the RDA-age importance for each taxa, I only want to show
# the top couple of taxa, augmented by some trait data.

load("./datasets/marineSpeciesTraits.RData")

pdf("./Figures/RDAtimeSignalAndBreakdownsFamily.pdf", height=11, width=5.7, useDingbats = FALSE, bg="white")
par(mar=c(3,3,0,0), oma=c(2,1,1,1), mfrow=c(4,2), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

mapply(tax=c("Cnidarians", "Crustaceans", "Fish", "Flatworms", "Molluscs", "Worms", "Sponges"), 
       n=1:7,
       function(tax, n){
         print(tax)
         crust = droplevels(dfRobFamily[dfRobFamily$Group == tax,])
         crust$age = robAge$age[match(crust$robN, robAge$ClientSampleID)]
         crust$family = as.factor(crust$family)
         
         if(length(unique(crust$family)) == 1){return(NULL)}
         
         crustComp = t(sapply(split(crust, f=crust$robN), function(x){
           a = table(x$family, x$ClientSampleID)
           a[a>0] = 1
           rowMeans(a)
         }))
         
         crustAge = divDF$age[match(rownames(crustComp), divDF$robN)]
         crustDate = as.factor(divDF$collectionDate[match(rownames(crustComp), divDF$robN)])
         crustRDA <- dbrda(crustComp ~ crustAge, distance='bray')
         sppscores(crustRDA) <- wisconsin(crustComp)
         rdaEigen = eigenvals(crustRDA) / sum(eigenvals(crustRDA))
         crustScores = scores(crustRDA)
         
         taxaTotal = colSums(crustComp)
         
         plot(rbind(crustScores$sites, crustScores$species) * 1.75, type="n", axes=FALSE, xlab="", ylab="")
         abline(h=0, lty="31")
         abline(v=0, lty="31")
         points(crustScores$sites, pch=21, bg="white", cex=2)
         text(crustScores$sites, labels=crustAge, cex=0.75)
         
         axis(side=1, mgp=c(3,0.2,0))
         axis(side=2)
         mtext(side=1, line=1.5, text=paste0("RDA1 (", sprintf("%.2f", rdaEigen[1]*100), "%)"), cex=0.8)
         mtext(side=2, line=2, text=paste0("MDS1 (", sprintf("%.2f", rdaEigen[2]*100), "%)"), las=0, cex=0.8)
         
         Arrows(x0=0, y0=0, 
                x1=crustScores$biplot[1], 
                y1=crustScores$biplot[2],
                lwd=2, col="red", arr.type="triangle", arr.width=0.15, arr.length = 0.15)
         text(crustScores$biplot, labels="Age", pos=2, col="red", cex=0.8)
         
         points(crustScores$species, pch=16, cex=1)
         
         # only label taxa that were found in multiple ROBS
         genMat = rowSums(table(crust$family, crust$robN) > 0)
         crustScores$species = crustScores$species[rownames(crustScores$species) %in% 
                                                     names(genMat)[genMat>2],]
         
         if(tax == "Molluscs"){legendFont = c(4,3)} else {legendFont = c(2,1)}
         
         text(x=relative.axis.point(0.02, "x"), y=relative.axis.point(0.95, "y"),
              adj=0, labels = paste0("(",LETTERS[n],")"), font=2)
         text(x=relative.axis.point(0.1, "x"), y=relative.axis.point(0.955, "y"),
              adj=0, labels = tax, font=1)
         box()
         close.screen(n)
         
         return(rdaEigen[1])
         
       })

dev.off()


# beta diversity by age ####

# successional convergence would be indicated by reductions in spatial
# beta diversity among equal-aged ROBS across different taxa groups
robBdiv = do.call("rbind", lapply(taxaGroups, function(tax){
  
  print(tax)
  crust = droplevels(dfRobGenus[dfRobGenus$Group == tax,])
  crust$age = robAge$age[match(crust$robN, robAge$ClientSampleID)]
  crust$genus = as.factor(crust$genus)
  
  if(length(unique(crust$genus)) == 1){return(NULL)}
  
  crustComp = t(sapply(split(crust, f=factor(crust$robN, levels=levels(as.factor(dfRobGenus$robN)))), function(x){
    a = table(x$genus, x$ClientSampleID)
    a[a>0] = 1
    rowMeans(a)
  }))
  crustComp[is.na(crustComp)] = 0
  
  crustAge = divDF$age[match(rownames(crustComp), divDF$robN)]
  crustDate = as.factor(divDF$collectionDate[match(rownames(crustComp), divDF$robN)])
  
  crustBeta = as.data.frame(do.call("rbind", lapply(split(as.data.frame(crustComp), f=crustAge), nestedbetajac)))
  crustBeta$age = as.numeric(rownames(crustBeta))
  crustBeta$Group = tax
  
  return(crustBeta)
  
}))

robBdiv$ageT = robBdiv$age - 6

# model?
bDivM <- brm(turnover ~ ageT + (ageT|Group), data = robBdiv,
             iter=10000,
             prior = prior(normal(0, 5), class = b) +
               prior(cauchy(0, 2), class = sd))
performance(bDivM)

predDF = expand.grid(ageT = seq(0,42, len=200),
                     Group = unique(robBdiv$Group))
bDivPred = posterior_epred(bDivM, newdata=predDF)
bDivPred = cbind(predDF, data.frame(fit = colMeans(bDivPred),
                                    uci = apply(bDivPred, 2, quantile, probs=c(0.975)),
                                    lci = apply(bDivPred, 2, quantile, probs=c(0.025))))

plot(robBdiv$turnover ~ robBdiv$age, col=taxCols[robBdiv$Group], pch=16,
     xlim=c(-10,48))

sapply(split(bDivPred, f=bDivPred$Group), function(x){
  lines(y=x$fit, x=(x$ageT+6), col=taxCols[as.character(x$Group[1])])
  text(y=x$fit[1], x=(x$ageT[1]+6), labels=x$Group[1], col=taxCols[as.character(x$Group[1])], pos=2)
})

lines(y=bDivPred$fit, x=(bDivPred$ageT+6), lwd=2)

# oyster breakdown figure ####

tax = "Molluscs"
library(shape)

crust = droplevels(dfRobGenus[dfRobGenus$Group == tax & dfRobGenus$class == "Bivalvia",])
crust$age = robAge$age[match(crust$robN, robAge$ClientSampleID)]
crust$genus = as.factor(crust$genus)

crustComp = t(sapply(split(crust, f=crust$robN), function(x){
  a = table(x$genus, x$ClientSampleID)
  a[a>0] = 1
  rowMeans(a)
}))

crustAge = divDF$age[match(rownames(crustComp), divDF$robN)]
crustDate = as.factor(divDF$collectionDate[match(rownames(crustComp), divDF$robN)])
crustRDA <- dbrda(crustComp ~ crustAge)
sppscores(crustRDA) <- wisconsin(crustComp)
rdaEigen = eigenvals(crustRDA) / sum(eigenvals(crustRDA))
crustScores = scores(crustRDA)

taxaTotal = colSums(crustComp)

oysters = crustScores$species[rownames(crustScores$species) %in% 
                                dfRobGenus$genus[dfRobGenus$class == "Bivalvia"],1]

oysterRep = colSums(crustComp > 0)
oysterAbund = colSums(crustComp)
oysterAbund = oysterAbund / (9)

oysterFam = data.frame(genus = names(oysters),
                       family = dfRobGenus$family[match(names(oysters), dfRobGenus$genus)])

oysterCat = data.frame(family = sort(unique(oysterFam$family)),
                       cat = "Other bivalve")
oysterCat$cat[oysterCat$family == "Ostreidae"] = "True oyster"
oysterCat$cat[oysterCat$family == "Mytilidae"] = "Sea mussel"
oysterCat$cat[oysterCat$family == "Isognomonidae"] = "Tree oyster"
oysterCat$cat[oysterCat$family == "Gryphaeidae"] = "Foam oyster"
oysterCat$cat[oysterCat$family == "Malleidae"] = "Hammer oyster"
oysterCat$cat = factor(oysterCat$cat, levels=c("True oyster", "Foam oyster", "Hammer oyster",
                                               "Sea mussel", "Other bivalve"))
oysterCat$cat[oysterCat$family == "Isognomonidae"] = "Other bivalve"

oysterFamCat = merge(oysterFam, oysterCat, all.x=TRUE, all.y=FALSE)
oysterFamCat = oysterFamCat[order(oysterFamCat$genus),]

pdf("./Figures/OysterRDAbyOccurrence.pdf", height=5, width=8, useDingbats = FALSE, bg="white")
par(mar=c(3,3,0.5,0.5), ps=10, tcl=-0.25, mgp=c(3,0.5,0), las=1)

oysterCols <- c("#ef4444","#2563eb", "#10b981", "#f59e0b", "#8b5cf6")

plot(oysterAbund ~ oysters, cex=1.5, pch=(21:25)[oysterFamCat$cat], bg=oysterCols[oysterFamCat$cat],
     xlim=c(0.6,-0.9), ylim=c(-0.05, 1), xlab="", ylab="")
axis(side=2, at=1:9, tcl=-0.125, labels=NA)
text(oysterAbund ~ oysters, col=oysterCols[oysterFamCat$cat],
     labels=names(oysters), pos=c(2,4), font=3)
mtext(side=2, line=2, las=0, text="eDNA sample occurrence proportion (n = 54)", las=0)
mtext(side=1, line=1.5, las=0, text="RDA1")

Arrows(x0=0, y0=relative.axis.point(0.02, "y"),
       x1=c(-0.15, 0.15), y1=relative.axis.point(0.02, "y"),
       arr.type="triangle", arr.width=0.15, arr.length=0.15,
       lwd=2, col="grey")
text(x=c(-0.15, 0.15), y=relative.axis.point(0.02, "y"),
     labels=c("Observed more in older reefs",
              "Observed more in younger reefs"), pos=c(4,2),
     col="grey")

legend("topright", pch=21:25, pt.bg = 1:length(levels(oysterFamCat$cat)),
       legend = levels(oysterFamCat$cat))

dev.off()
