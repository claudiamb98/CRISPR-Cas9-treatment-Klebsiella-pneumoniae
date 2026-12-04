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
library(stats)
packageVersion("lme4")
packageVersion("stats")
packageVersion("ggplot2")
packageVersion("tidyverse")
packageVersion("emmeans")
packageVersion("DHARMa")
rstudioapi::versionInfo()
RStudio.Version()

#Clean environment
rm(list = ls())

#Fig1 data
library(readxl)
Fig1 <- read_excel("RawData/Fig1.xlsx", col_types = c("text", 
                                              "text", "numeric", "numeric", "text", 
                                              "text","text"))
View(Fig1)

#Create conjugation efficiency column
Fig1$CE<- Fig1$Transconjugants / Fig1$Recipients
#Create log10 conjugation efficiency
Fig1$log10CE<- log10(Fig1$Transconjugants / Fig1$Recipients)

View(Fig1)

Fig1A <- subset(Fig1, Figure == "1A")
Fig1B <- subset(Fig1, Figure == "1B")

####Figure 1A, pDSU transfer into E.coli DH5a ####
#Mean and SEM of CE
summary_data <- Fig1A %>%
  group_by(Mating) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_data

#Mean and SEM of log10CE
summary_datalog10 <- Fig1A %>%
  group_by(Mating) %>%
  summarise(
    mean_log10CE = mean(log10CE, na.rm = TRUE),
    sem_log10CE = sd(log10CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_datalog10

####Figure1A - STATS#####
#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Mating, data = Fig1A)
m0 <- lm(log10(Transconjugants/Recipients) ~ 1, data = Fig1A)
anova(m1,m0) # Mating has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #Not enough data for DHARMa
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance - No influential residues.
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Mating,
  data = Fig1A) #Homogeneity of variances
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1)) #Does not show clear normal distribution.
#Given the small sample size (n=6) we considered the normality assumption acceptable and retained the model. 

emmeans(m1, pairwise ~  Mating) # pDSU CE in liquid significantly higher than solid (0.0001, ***)

######## Figure 1B, pKJK5::csgc[NT] transfer into E.coli DH5a ######
#Mean and SEM
summary_data <- Fig1B %>%
  group_by(Mating) %>%
  summarise(
    mean_CE = mean(CE, na.rm = TRUE),
    sem_CE = sd(CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_data

summary_datalog10 <- Fig1B %>%
  group_by(Mating) %>%
  summarise(
    mean_log10CE = mean(log10CE, na.rm = TRUE),
    sem_log10CE = sd(log10CE, na.rm = TRUE)/sqrt(n()),
    .groups = "drop"
  )

summary_datalog10

####Figure 1B - STATS ##### 
#Linear model log10CE (log10(Transconjugants/Recipients))
m1 <- lm(log10(Transconjugants/Recipients) ~ Mating, data = Fig1B)
m0 <- lm(log10(Transconjugants/Recipients) ~ 1, data = Fig1B)

anova(m1,m0) # Mating has a significant effect
summary(m1)  
testDispersion(m1) # No under or over dispersion
deviance(m1)/df.residual(m1) 
simulationOutput <- simulateResiduals(fittedModel = m1, plot = F)
residuals(simulationOutput, quantileFunction = qnorm, outlierValues = c(-7,7))
plot(simulationOutput)  #Not enough data for DHARMa
par(mfrow = c(2, 2))
plot(m1) #Residual diagnostics to assess normality, homoscedasticity and model fit. 
car::leveneTest(
  log10(Transconjugants/Recipients) ~ Mating,
  data = Fig1B) #Homogeneity of variances. 
#Although diagnostic plots suggest higher residual variability in Liquid than in Solid
#Levene's test did not detect statistically significant differences in variance between Matings.
shapiro.test(residuals(m1)) #Normality of the residues
hist(residuals(m1)) #Residues follow a normal distribution
testOutliers(m1) #No outliers
plot(m1, which = 4) # Cook's distance - No influential residues.

emmeans(m1, pairwise ~  Mating) # pDSU CE in liquid significantly higher than solid (0.0002, ***)

