##################################################################################################
# Statistics for flowering differences due to miRNA treatment on tomato
##################################################################################################

library(readxl)
library(lmerTest)
require(ggplot2)
library(tidyverse)


d = MicrotomR_agrupado <- read_excel("./FloracionEstadistica.xlsx", sheet = "statnumflor")

View(d)


#mixtos
d <- within(d, {replica <- as.factor(replica)})
spl6r1 = lmer(concentracion ~ 1 + grupo + (1|replica), data=d)
anova(spl6r1)
ranova(spl6r1)
summary(spl6r1)

#simples
spl6r1 = lm(numflor ~ 1 + grupo, data=d)
anova(spl6r1)
summary(spl6r1)


d$resid <- resid(spl6r1)
d$predi <- predict(spl6r1)

shapiro.test(d$resid)
qqnorm(resid(spl6r1))
qqline(resid(spl6r1))
hist(resid(spl6r1))
#Se cumple

library(car)
leveneTest(resid ~ grupo, data=d, center="mean")


graph_spl6r1 <- d %>%
  ggplot(aes(x = grupo, y = numflor, color = grupo)) +
  stat_boxplot(geom = "errorbar", width=0.5, size=0.8)+
  geom_boxplot(size=0.6, width=0.5)+
  scale_color_brewer(palette="Set1")+
  labs(title = "Variación del número de flores en función del tratamiento")


graph_spl6r1 +
  geom_text(data=tibble(x=c(2.5), y=0.0000015),
            aes(x=x, y=y, label="B"), size=10,
            inherit.aes=FALSE)+
  geom_text(data=tibble(x=c(2), y=0.0000035),
            aes(x=x, y=y, label="*"), size=10,
            inherit.aes=FALSE)
