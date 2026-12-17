library(INLA)
library(INLAtools)

cgfl <- paste0(find.package("INLA"), "/cgeneric/cgeneric-demo.c")
system(paste("gcc -Wall -fpic -g3 -O -c -o cgeneric-demo.o", cgfl))
system("gcc -shared -o cgeneric-demo.so cgeneric-demo.o")

n <- 5

cmodel <- INLA::inla.cgeneric.define(
    model = "inla_cgeneric_ar1_model",
    n = n, shlib = "cgeneric-demo.so")


## convert inla.cgeneric to the cgeneric from INLAtools
cg <- INLAtools::cgeneric(model=cmodel)

cg

cgeneric_graph(cg)
cgeneric_initial(cg)
cgeneric_Q(cg, theta = c(-1,1))

cgeneric_prior(cg, c(0, 0))
cgeneric_prior(cg, rbind(0, -1:1))

par(mfrow = c(1, 2), mar = c(3,3,1,1),  mgp = c(2,1,0), bty = "n")
plot(function(x) cgeneric_prior(cg, rbind(x, 0)), -3, 2, lwd = 3)
plot(function(x) -exp(x)+x-0.5*log(2*pi), -3, 2,
     add = TRUE, lty = 3, lwd = 3, col = 2)
plot(function(x) cgeneric_prior(cg, rbind(0, x)), -3, 3, lwd = 3)
plot(function(x) -1+0-0.5*log(2*pi) -0.5*x^2, -3, 3,
     add = TRUE, lty = 3, lwd = 3, col = 2)

cmode <- list(theta = c(0, 2), fixed = TRUE)
cfam <- list(hyper = list(prec = list(initial = 10, fixed = TRUE)))
ccomp <- list(config = TRUE)

fdat <- data.frame(i = 1:n, y = NA)

fit1 <- inla(
    y ~ 0 + f(i, model = cg),
    data = fdat,
    control.family = cfam,
    control.mode = cmode,
    control.compute = ccomp)

Q1 <- fit1$misc$config$config[[1]]$Q

fit2 <- inla(
    y ~ 0 + f(i, model = 'ar1'),
    data = fdat,
    control.family = cfam,
    control.mode = cmode,
    control.compute = ccomp)

Q2 <- fit1$misc$config$config[[1]]$Q

all.equal(Q1, Q2)
