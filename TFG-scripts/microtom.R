##################################################################################################
# Statistical analysis exploration for 2 miRNA (sly-miR156a and sly-miR171a). The idea behind this
# was to learn different approaches to computing the models when I was exploring the data
# and trying to discover how different variables interacted with each other and affected
# the model.
##################################################################################################

require(lme4)
library(readxl)
require(flexplot)

d = MicrotomR_agrupado <- read_excel("./datasets/MicrotomR_agrupado.xlsx", 
                                     sheet = "Rformato")

View(d)

d <- within(d, {replica <- as.factor(replica)})
d <- within(d, {grupo171a <- as.factor(grupo171a)})

##### MODELOS DEL 171a #####

#modelo base de intercept aleatorio, pendiente fija ###
modelo_171a = lmer(conc171a ~ 1 + grupo171a + (1 | replica), data=d)
icc(modelo_171a)
visualize(modelo_171a, plot="model", formula = conc156a~grupo171a | replica)
summary(modelo_171a)

# Modelo de pendientes aleatorias, intercepts fijos ###
mod171a_randslope = lmer(conc171a~1 + grupo171a + (-1 + grupo171a| replica), data=d)
icc(mod171a_randslope)
visualize(mod171a_randslope, plot="model", formula = conc171a~grupo171a | replica)
summary(modelo_171a)


# Comparación de los dos modelos
model.comparison(modelo_171a, mod171a_randslope)
compare.fits(conc171a~grupo171a | replica, data=d, modelo_171a, mod171a_randslope)

model.comparison(mod171a_randslope, modelo_171a)
#El p-valor dice que los dos modelos son diferentes
#El AIC, BIC y bayes dicen que es mejor el mod171a_randslope

#Modelo de pendientes aleatorias e intercepts aleatorios

d$grupo171a <- with(Dataset, factor(grupo171a, levels=c('CTmiR171a','miR171a')))

    
mod171a_allrand = lmer(conc171a~1 + grupo171a + (1 + grupo171a | replica), data=d)
summary(mod171a_allrand)
icc(mod171a_allrand)
visualize(mod171a_allrand, formula = conc171a~grupo171a | replica)
estimates(mod171a_allrand)


model.comparison(modelo_171a, mod171a_allrand )
compare.fits(conc171a~grupo171a | replica, data=d, modelo_171a, mod171a_allrand)



##### MODELOS 156a #####
#Intercepts aleatorios
modelo_156a = lmer(conc156a ~ 1 + grupo156a + (1 | replica), data=d)
#Pendientes aleatorias
mod156a_randslope = lmer(conc156a~1 + grupo156a + (-1 + grupo156a| replica), data=d)
#todo aleatorio
mod156_allrand = lmer(conc156a~1 + (grupo156a | replica), data=d)
plot(mod156_allrand)

model.comparison(modelo_156a, mod156_allrand )
compare.fits(conc156a~grupo156a | replica, data=d, modelo_156a, mod156_allrand)



#ver y comparar los modelos
visualize(mod156_allrand, formula = conc156a~grupo156a | replica)
model.comparison(modelo_156a, mod156_allrand)
#Nos quedamos con el de todo aleatorio
estimates(mod156_allrand)
icc(mod156_allrand)
#si el icc > 0 o el design.effect > 1 (sobretodo si es mucho) indica que está bien usar modelos mixtos
#en este caso icc = 1.155373 y el desig.effect = 5.332649


#El grupo control tiene de media 0.027658428 de miPEP y el riego con miPEP lo reduce en -0.009080554
#El grupo control se desvía de la media general 0.0305907 y el de riego con miPEP 0.0204835
d$resid <- resid(mod156_allrand)
d$predi <- predict(mod156_allrand)
editDataset(d)
normalityTest(~resid, test="shapiro.test", data=d)
qqnorm(resid(modelo_156a))
qqline(resid(modelo_156a))

kruskal.test(conc156a ~ grupo156a, data=d)

with(d, qqPlot(resid, dist="norm", id=list(method="y", n=2, labels=rownames(d)), groups=grupo156a))
