#Install packages
install.packages(c("ggplot2","tidyverse", "FSA","car","lme4","MuMIn","emmeans","openxlsx","tidyverse","DHARMa"))
library(ggplot2)
library(tidyverse)
library(dplyr)
library(FSA)
library(lme4)
library(MuMIn)
library(emmeans)
library(openxlsx)
library(DHARMa)
library(car)

#Clean environment
rm(list = ls())

#Data from simultaneous microbial community for conjugation efficiencies (CE)
library(readxl)
SimultaneousCE <- read_excel("RawData/SimultaneousCE.xlsx", 
                             col_types = c("text", "text", "numeric", 
                                           "numeric", "numeric", "text", "text", 
                                           "text", "text", "text"))
View(SimultaneousCE)
#Create log10 conjugation efficiency
SimultaneousCE$log10CE <- log10(SimultaneousCE$Transconjugants/SimultaneousCE$Recipients)
View(SimultaneousCE)

DH5pDSU <- subset(SimultaneousCE, Figure == "3A&SupFig4A")
FigS4D <- subset(SimultaneousCE, Figure == "SupFig4D")

#####pDSU Transfer into DH5, Figure 3A and Supp.Fig4A####
DH5pDSU #Solid and Liquid together

#Means and SE Fig3A
Fig3A <- subset(DH5pDSU, Mating == "Solid")
#Mean and SE
summary_data <- Fig3A %>%
  group_by(Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )
summary_data

#Means and SE SuppFig4A
DH5pDSU
FigS4A <- subset(DH5pDSU, Mating == "Liquid")
#Mean and SE
summary_data <- FigS4A %>%
  group_by(Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )
summary_data

#Log10CE mean and SE
summary_DH5LD <- DH5pDSU %>%
  group_by(Mating, Plasmid) %>%
  summarise(
    mean_log10CE = mean(log10CE, na.rm = TRUE),
    sem_log10CE = sd(log10CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_DH5LD

#STATS liquid and solid together#
#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Mating*Plasmid, data = DH5pDSU)
m0 <- lm(log10(Transconjugants/Recipients) ~ Mating+Plasmid, data = DH5pDSU)

anova(m1,m0) #Interaction has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #No significant problems.
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance 
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid*Mating,
  data = DH5pDSU) #Homogeneity of variances
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1))#Normal distribution of the residues

emmeans(m1, pairwise ~  Plasmid | Mating  , adjust = "tukey") 
  
##### pKJK5 transfer into K.pneumoniae, SupFig4D ####
FigS4D
#CE mean and SE
summary_data <- FigS4D %>%
  group_by(Mating,Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_data

#Log10CE mean and SE
summary_datalog10 <- FigS4D %>%
  group_by(Mating,Plasmid) %>%
  summarise(
    mean_log10CE = mean(log10CE, na.rm = TRUE),
    sem_log10CE = sd(log10CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_datalog10

#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Mating*Plasmid, data = FigS4D)
m0 <- lm(log10(Transconjugants/Recipients) ~ Mating+Plasmid, data = FigS4D)

anova(m1,m0) #Interaction has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #No significant problems
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance 
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid*Mating,
  data = FigS4D) #Homogeneity of variances
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1)) #Normal distribution

emmeans(m1, pairwise ~  Plasmid | Mating  , adjust = "tukey") 
