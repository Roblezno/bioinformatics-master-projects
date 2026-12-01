##################################################################################################
# Statistic modeling for differencial growth of tomato roots and leaves treated 
# with different miRNA. It serves  as a template for the rest of analysis of this kind 
# I did during this project.
##################################################################################################

require(lmerTest)
library(readxl)
library(ggplot2)
library(tidyverse)

d = MicrotomR_Raices <- read_excel("./datasets/MoneyMakerR_raices.xlsx")

View(d)
d <- within(d, {replica <- as.factor(replica)})

modelo_raiz = lmer(loglongraiz ~ 1 + grupo + (1 | replica), data=d)
summary(modelo_raiz)
anova(modelo_raiz)
ranova(modelo_raiz)


#definir residuos y variables predictoras para las gráficas de diagnóstico
d$resid <- resid(modelo_raiz)
d$predi <- predict(modelo_raiz)


#Normalidad
shapiro.test(resid(modelo_raiz))
qqnorm(resid(modelo_raiz))
qqline(resid(modelo_raiz))
hist(resid(modelo_raiz))
#no cumple normalidad, p-value = 0,01893 -> transformación log10
#con log10 tampoco la cumple, me quedo con el modelo normal y hago kruskal

#librería para levene
library(car)
plot(lm(resid~predi, data=d))
leveneTest(resid ~ grupo , data=d, center="mean")


#visualizar modelo
graph_raices <- d %>%
  ggplot(aes(x = grupo, y = loglongraiz, group = replica, color = replica)) +
  geom_jitter(show.legend=FALSE, width=0.25, geom="crossbar")+
  geom_line(aes(y = predi), size=1.5) +
  labs(title = "Variación del tamaño de la raíz en función del grupo")


graph_raices 

#TALLOS
modelo_tallo = lmer(longtallo ~ 1 + grupo + (1 | replica), data=d)
summary(modelo_tallo)
anova(modelo_tallo)
ranova(modelo_tallo)
#fijo y aleatorio con efecto
#tienen efecto significativo 6027, 171a con 0.05
#tiene efecto significativo 164b con .01

d$residtallo <- resid(modelo_tallo)
d$preditallo <- predict(modelo_tallo)

#Normalidad
shapiro.test(resid(modelo_tallo))
qqnorm(resid(modelo_tallo))
qqline(resid(modelo_tallo))
hist(resid(modelo_tallo))
#cumple normalidad

#librería para levene
library(car)
plot(lm(resid~predi, data=d))
leveneTest(resid ~ grupo , data=d, center="mean")
#cumple homocedasticidad

#visualizar el modelo
graph_tallos <- d %>%
  ggplot(aes(x = grupo, y = longtallo, group = replica, color = replica)) +
  geom_jitter(show.legend=FALSE, width=0.25, geom="crossbar")+
  geom_line(aes(y = preditallo), size=1.5) +
  labs(title = "Variación del tamaño del tallo en función del grupo")


graph_tallos +
  geom_text(data=tibble(x=c(4,5), y=2.5),
            aes(x=x, y=y, label="*"), size=10,
            inherit.aes=FALSE)+
  geom_text(data=tibble(x=c(3), y=2.5),
            aes(x=x, y=y, label="**"), size=10,
            inherit.aes=FALSE)



 

