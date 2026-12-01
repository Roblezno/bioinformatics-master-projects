##################################################################################################
# Statistic modeling for differencial expression of sly-miRNA156a from tomato. It serves 
# as a template for the rest of analysis of this kind I did during this project
##################################################################################################

require(lmerTest)
library(readxl)
library(tidyverse)
library(ggplot2)
library(car)

d = MicrotomR_agrupado <- read_excel("./datasets/MoneyMakerR.xlsx", sheet = "miRNA156a")


View(d)
d <- within(d, {replica <- as.factor(replica)})

##### MODELOS 156a #####
#Intercepts aleatorios
modelo_156a = lm(conc156a ~ 1 + grupo156a , data=d)
ranova(modelo_156a)
anova(modelo_156a)
summary(modelo_156a)

#definir residuos y variables predictoras para las gráficas de diagnóstico
d$resid <- resid(modelo_156a)
d$predi <- predict(modelo_156a)

#Normalidad
shapiro.test(resid(modelo_156a))
qqnorm(resid(modelo_156a))
qqline(resid(modelo_156a))
hist(resid(modelo_156a))
#No se cumple
#si se cumple con logaritmos

#Homocedasticidad
plot(lm(resid~predi, data=d))
leveneTest(resid ~ grupo156a , data=d, center="mean")
#se cumple con transformación logaritmica

graph_miR164b <- d %>%
  ggplot(aes(x = grupo156a, y = conc156a, color = replica)) +
  stat_boxplot(geom = "errorbar", width=0.5, size=0.8)+
  geom_boxplot(outlier.colour="black", fill="white", size=0.6, width=0.5)+
  labs(title = "Variación de la concentración de miRNA en función del riego")
graph_miR164b


