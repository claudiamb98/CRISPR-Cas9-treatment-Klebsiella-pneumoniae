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

#Data from the sequential microbial community experiment for conjugation efficiencies (CE)
library(readxl)
SequentialCE <- read_excel("RawData/SequentialCE.xlsx", 
                           col_types = c("text", "numeric", "numeric", 
                                         "numeric", "numeric", "text", "text", 
                                         "text", "text","text"))
View(SequentialCE)
#Create log10 conjugation efficiency
SequentialCE$log10CE <- log10(SequentialCE$Transconjugants/SequentialCE$Recipients)
View(SequentialCE)

FigS1 <- subset(SequentialCE, Figure == "SupFig1")
FigS2 <- subset(SequentialCE, Figure == "SupFig2")
DH5pDSU <- subset(SequentialCE, Figure == "2B&SupFig3A")
FigS3D <- subset(SequentialCE, Figure == "SupFig3D")

#####pDSU Transfer into DH5, Figure 2B and Supp.Fig3A####
DH5pDSU #Solid and Liquid together

#Fig2B - Solid mating
Fig2B <- subset(DH5pDSU, Mating == "Solid")

#Mean and SE
summary_data <- Fig2B %>%
  group_by(Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )
summary_data

#Means and SE SuppFig3A - Liquid mating
DH5pDSU
FigS3A <- subset(DH5pDSU, Mating == "Liquid")
#Mean and SE
summary_data <- FigS3A %>%
  group_by(Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )
summary_data

#STATS liquid and solid together 
#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Mating*Plasmid, data = DH5pDSU)
m0 <- lm(log10(Transconjugants/Recipients) ~ Mating+Plasmid, data = DH5pDSU)

anova(m1,m0) #The interaction has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #No significant problems, one potential outlier.
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid*Mating,
  data = DH5pDSU) #Homogeneity of variances
shapiro.test(residuals(m1)) #No normality of the residues
hist(residuals(m1)) #No normal distribution of the residues
testOutliers(m1) #1 outliers
plot(m1, which = 4) # Cook's distance - datapoint 5 outlier. Empty treatment in solid where no transconjugants were recovered and the LD was used instead.

###Discard replicate 5 No plasmid Solid,  no transconjugants. 
DH5pDSU <- subset(DH5pDSU,
                  !(Replicate == 5 &
                      Plasmid == "Noplasmid" &
                      Mating == "Solid"))

m1 <- lm(log10(Transconjugants/Recipients) ~ Mating*Plasmid, data = DH5pDSU)
m0 <- lm(log10(Transconjugants/Recipients) ~ Mating+Plasmid, data = DH5pDSU)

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
plot(m1, which = 4) 
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid*Mating,
  data = DH5pDSU) #Homogeneity of variances
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1)) #Normal distribution of the residues

emmeans(m1, pairwise ~  Plasmid | Mating  , adjust = "tukey") 

##### 2h pKJK5 into DH5, SuppFig1#####
FigS1

#Mean and SE
summary_data <- FigS1 %>%
  group_by(Mating, Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_data

#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Mating*Plasmid, data = FigS1)
m0 <- lm(log10(Transconjugants/Recipients) ~ Mating+Plasmid, data = FigS1)

anova(m1,m0) #Interaction has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #Significant problems.
par(mfrow = c(2, 2))
plot(m1) #Deviation of residuals in liquid much higher than in solid. 
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid*Mating,
  data = FigS1) #Homogeneity of variances
shapiro.test(residuals(m1)) #No normality of the residues
hist(residuals(m1))

emmeans(m1, pairwise ~  Plasmid|Mating, tukey = "adjust") 

###### pDSU Transfer into E. coli K12 + pKJK5, SuppFig2 #####
FigS2
#Mean and SEM of CE
summary_data <- FigS2 %>%
  group_by(Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_data

#Mean and SEM of log10CE
summary_datalog10 <- FigS2 %>%
  group_by(Plasmid) %>%
  summarise(
    mean_log10CE = mean(log10CE, na.rm = TRUE),
    sem_log10CE = sd(log10CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_datalog10

m1 <- lm(log10(Transconjugants/Recipients) ~ Plasmid, data = FigS2)
m0 <- lm(log10(Transconjugants/Recipients) ~ 1, data = FigS2)

anova(m1,m0) #Plasmid has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #Not enough data to do DHARMa
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid,
  data = FigS2) #Homogeneity of variances
shapiro.test(residuals(m1)) #No normality of the residues
hist(residuals(m1)) #No normal distribution of the residues

#Although there is no significant outliers, observation 8 (replicate 3 of the targeting treatment) could be impacting the results since differs from the rest.
#This is because transconjugants were assessed at 10-1 dilution instead of non-diluted and therefore, the limit of detection is higher.  
#Excluding observation 8, does not change the outcome (Plasmid impacts significantly log10CE) while improves model assumptions.
FigS2no8 <- subset(FigS2,
                      !(Replicate == 3 &
                          Plasmid == "CTX" &
                          Mating == "Solid"))

m1 <- lm(log10(Transconjugants/Recipients) ~ Plasmid, data = FigS2no8)
m0 <- lm(log10(Transconjugants/Recipients) ~ 1, data = FigS2no8)

anova(m1,m0) #Plasmid has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid,
  data = FigS2no8) #Homogeneity of variances
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1)) # More similar to a normal distribution than before

emmeans(m1, pairwise ~  Plasmid) 

##### pKJK5 transfer into Klebsiella, SuppFig3D#####
FigS3D

#Mean and SE
summary_data <- FigS3D %>%
  group_by(Mating,Plasmid) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_data

#Mean and SE log10
summary_datalog10 <- FigS3D %>%
  group_by(Mating,Plasmid) %>%
  summarise(
    mean_log10CE = mean(log10CE, na.rm = TRUE),
    sem_log10CE = sd(log10CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_datalog10

#STATS
#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Plasmid*Mating, data = FigS3D)
m0 <- lm(log10(Transconjugants/Recipients) ~ Plasmid+Mating, data = FigS3D)

anova(m1,m0) #Interaction not significant. However, it is biologically relevant. 

    #Check that both Plasmid and Mating are significant
m2 <- lm(log10(Transconjugants/Recipients) ~ Plasmid, data = FigS3D)
m3 <- lm(log10(Transconjugants/Recipients) ~ 1, data = FigS3D)
anova(m2,m3) #Plasmid is significant

m4 <- lm(log10(Transconjugants/Recipients) ~ Mating, data = FigS3D)
m5 <- lm(log10(Transconjugants/Recipients) ~ 1, data = FigS3D)
anova(m4,m5) #Mating is significant

#m1 the best model with Plasmid*Mating

summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #No significant problems.
par(mfrow = c(2, 2))
plot(m1)  #Residual diagnostics to assess normality, homoscedasticity and model fit
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Plasmid*Mating,
  data = FigS3D) #Homogeneity of variances
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1)) #Follows normal distribution

emmeans(m1, pairwise ~  Plasmid | Mating  , adjust = "tukey") 


