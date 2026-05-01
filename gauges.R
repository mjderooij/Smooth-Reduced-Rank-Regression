# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
# %%%%%%%%%%%%%%%%%%%%%%% SOME SIMULATED GAUGES %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------


#-----------------------------------------------
# Two non-linear transformation functions
#-----------------------------------------------
biloop = function(x){
  # see RICA paper
  u = v = rep(NA, length(x))
  
  for(i in 1:length(x)){
    if(x[i] >= 0) u[i] = 4 * (1 + cos(2 * pi * tanh(x[i]/4) + pi))
    if(x[i] < 0) u[i] = -4 * (1 + cos(2 * pi * tanh(x[i]/4) - pi))
    v[i] = sin( 2 * pi * tanh( x[i]/4 ) )
  }
  U = cbind(u,v)
  return(U)
}
bowl <- function(X) {
  # Calculates the bowl transformation.
  #
  # Args:
  #   X: numeric matrix (input data)
  #
  # Returns:
  #   numeric matrix (transformed data)
  
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  
  # Compute Euclidean norm per row
  xnorm <- sqrt(rowSums(X^2))
  
  # Quantile of chi-square distribution
  q <- sqrt(qchisq(0.9975, df = ncol(X)))
  
  # Transformation
  u <- tanh(xnorm / q)
  XX <- (10 * (u^2) * ((1 - u)^2)) * X
  
  # Response variable
  y <- 10 * (u^6) * ((1 - u)^2)
  
  # Combine transformed X and y into one matrix
  U <- cbind(XX, y)
  
  return(U)
}

#-----------------------------------------------
# plots to illustrate the transformations
#-----------------------------------------------
library(ggplot2)
library(ggpubr)

x = seq(-5, 5, by = 0.01)

Udf = as.data.frame(cbind(x, scale(biloop(x)), scale(bowl(x))))
colnames(Udf) = c("x", "biloop1", "biloop2", "bowl1", "bowl2")
plt1 = ggplot(data = Udf) + 
  geom_point(aes(x = biloop1, y = biloop2, colour = x)) + 
  geom_label(data = Udf[seq(1, nrow(Udf), by = 100), ], aes(x = biloop1, y = biloop2, colour = x, label = x), fontface = "bold") + 
  scale_colour_continuous(palette = "RdYlBu") + 
  JOPS_theme() + theme(legend.position="none") + coord_fixed(xlim = c(-1.75, 1.75), ylim = c(-1.75, 1.75)) + 
  xlab("Dimension 1") + ylab("Dimension 2")

plt1

plt2 = ggplot(data = Udf) + 
  geom_point(aes(x = bowl2, y = bowl1, colour = x)) + 
  geom_label(data = Udf[seq(1, nrow(Udf), by = 100), ], aes(x = bowl2, y = bowl1, colour = x, label = x), fontface = "bold") +   
  scale_colour_continuous(palette = "RdYlBu") + 
  JOPS_theme() + theme(legend.position="none") + coord_fixed(xlim = c(-1.75, 1.75), ylim = c(-1.75, 1.75)) + 
  xlab("Dimension 1") + ylab("") # + ylab("Dimension 2")

plt2

transformplts = ggarrange(plt1, plt2, ncol = 2)
transformplts

ggsave("~/Nextcloud/LogitMDA/smooth-rrr/transformplts.pdf", 
       plot = transformplts, width = 297, height = 200, units = "mm", limitsize = FALSE)

# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GAUGE 1 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------

# load functions
source("~/Nextcloud/LogitMDA/smooth-rrr/pspliner3.R")

#-----------------------------------------------
# get V from real data example
#-----------------------------------------------
library(rrr)
data(tobacco)
V = rrr(tobacco[,4:9], tobacco[,1:3], rank = 2)$A
R = nrow(V)
rownames(V) = c("Y1", "Y2", "Y3") 

#-----------------------------------------------
# some data generation - N = 100
#-----------------------------------------------
set.seed(1234)

N = 100
x1 = rnorm(N, mean = 0, sd = 1.5)
x2 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(cbind(x1, x2), ncol = 2)
colnames(X) = c("Biloop", "Bowl")
U1 = scale(biloop(x1))
U2 = scale(bowl(x2))
U = U1 + U2[, c(2,1)]

#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------
out = pspliner3(Y = Y, X = X, select = "BIC")
myplots = plot.sr3(out, xcol = c("darkblue", "lightskyblue3"))
gauge1_100 = myplots$biplot+ ggtitle("Sample size equals 100")
gauge1_100

#-----------------------------------------------
# some data generation - N = 1000
#-----------------------------------------------

N = 1000
x1 = rnorm(N, mean = 0, sd = 1.5)
x2 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(cbind(x1, x2), ncol = 2)
colnames(X) = c("Biloop", "Bowl")
U1 = scale(biloop(x1))
U2 = scale(bowl(x2))
U = U1 + U2[, c(2,1)]

#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------
out = pspliner3(Y = Y, X = X, select = "BIC")
myplots = plot.sr3(out, xcol = c("darkblue", "lightskyblue3"))

gauge1_1000 = myplots$biplot+ ggtitle("Sample size equals 1000")

gauge1 = ggarrange(gauge1_100, gauge1_1000, ncol = 2)
gauge1

ggsave("~/Nextcloud/LogitMDA/smooth-rrr/gauge1result.pdf", 
       plot = gauge1, width = 297, height = 200, units = "mm", limitsize = FALSE)


# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GAUGE 2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------

#-----------------------------------------------
# some data generation - N = 100
#-----------------------------------------------
set.seed(1234)
N = 100
x1 = rnorm(N, mean = 0, sd = 1.5)
x2 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(cbind(x1, x2), ncol = 2)
colnames(X) = c("Biloop", "Linear")
U1 = scale(biloop(x1))
U2 = scale(outer(x2, c(.5, -.7)))
U = U1 + U2


#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

# look at data
# head(cbind(X, Y))

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------
out = pspliner3(Y = Y, X = X, select = "BIC")

myplots = plot.sr3(out, xcol = c("darkblue", "lightskyblue3"))


gauge2_100 = myplots$biplot+ ggtitle("Sample size equals 100")

#-----------------------------------------------
# some data generation - N = 1000
#-----------------------------------------------
N = 1000
x1 = rnorm(N, mean = 0, sd = 1.5)
x2 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(cbind(x1, x2), ncol = 2)
colnames(X) = c("Biloop", "Linear")
U1 = scale(biloop(x1))
U2 = scale(outer(x2, c(.5, -.7)))
U = U1 + U2


#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

# look at data
# head(cbind(X, Y))

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------
out = pspliner3(Y = Y, X = X, select = "BIC")

myplots = plot.sr3(out, xcol = c("darkblue", "lightskyblue3"))


gauge2_1000 = myplots$biplot+ ggtitle("Sample size equals 1000")
gauge2 = ggarrange(gauge2_100, gauge2_1000, ncol = 2)
gauge2

ggsave("~/Nextcloud/LogitMDA/smooth-rrr/gauge2result.pdf", 
       plot = gauge2, width = 297, height = 200, units = "mm", limitsize = FALSE)

# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GAUGE 3 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------

#-----------------------------------------------
# some data generation - N = 100
#-----------------------------------------------
set.seed(1234)
N = 100
x1 = rnorm(N, mean = 0, sd = 1.5)
x2 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(cbind(x1, x2), ncol = 2)
colnames(X) = c("Linear1", "Linear2")
U1 = scale(outer(x1, c(.7, .4)))
U2 = scale(outer(x2, c(.5, -.7)))
U = U1 + U2


#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------
out = pspliner3(Y = Y, X = X, select = "BIC")

myplots = plot.sr3(out, xcol = c("darkblue", "lightskyblue3"))

gauge3_100 = myplots$biplot+ ggtitle("Sample size equals 100")


#-----------------------------------------------
# some data generation - N = 1000
#-----------------------------------------------
N = 1000
x1 = rnorm(N, mean = 0, sd = 1.5)
x2 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(cbind(x1, x2), ncol = 2)
colnames(X) = c("Linear1", "Linear2")
U1 = scale(outer(x1, c(.7, .4)))
U2 = scale(outer(x2, c(.5, -.7)))
U = U1 + U2


#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------
out = pspliner3(Y = Y, X = X, select = "BIC")

myplots = plot.sr3(out, xcol = c("darkblue", "lightskyblue3"))

gauge3_1000 = myplots$biplot+ ggtitle("Sample size equals 1000")

gauge3 = ggarrange(gauge3_100, gauge3_1000, ncol = 2, heights = c(1,1))
gauge3

ggsave("~/Nextcloud/LogitMDA/smooth-rrr/gauge3result.pdf", 
       plot = gauge3, width = 297, height = 200, units = "mm", limitsize = FALSE)

# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
# %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% GAUGE 4 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
# ------------------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------

#-----------------------------------------------
# some data generation: N = 100
#-----------------------------------------------

set.seed(1234)
N = 100
x1 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(x1, ncol = 1)
colnames(X) = c("Biloop")
U1 = scale(biloop(x1))
U = U1 



#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------

out = pspliner3(Y = Y, X = X, select = "BIC")

myplots = plot.sr3(out, xcol = "darkblue")

gauge4_100 = myplots$biplot + ggtitle("Sample size equals 100")

#-----------------------------------------------
# some data generation: N = 1000
#-----------------------------------------------

N = 1000
x1 = rnorm(N, mean = 0, sd = 1.5)
X = matrix(x1, ncol = 1)
colnames(X) = c("Biloop")
U1 = scale(biloop(x1))
U = U1 



#-----------------------------------------------
# Response variables
#-----------------------------------------------
YHAT = U %*% t(V)
ERROR = matrix( rnorm(N * R, mean = 0, sd = 1), N ,R)
sum(YHAT^2) / N
sum(ERROR^2) / N
stderror = sum(YHAT^2) / sum(ERROR^2) 
ERROR = sqrt(stderror) * ERROR
Y = YHAT + ERROR

#-----------------------------------------------
# Fit smooth-r3
#-----------------------------------------------

out = pspliner3(Y = Y, X = X, select = "BIC")

myplots = plot.sr3(out, xcol = "darkblue")

gauge4_1000 = myplots$biplot + ggtitle("Sample size equals 1000")

gauge4 = ggarrange(gauge4_100, gauge4_1000, ncol = 2)
gauge4

ggsave("~/Nextcloud/LogitMDA/smooth-rrr/gauge4result.pdf", 
       plot = gauge4, width = 297, height = 200, units = "mm", limitsize = FALSE)

