
# -------------------------------------------------------------------------------------------------------
# -------------------------------------------------------------------------------------------------------
# Analysis 
# -------------------------------------------------------------------------------------------------------
# -------------------------------------------------------------------------------------------------------
library(ggplot2)
library(ggpubr)

load("WARND-subset.RData")
source("pspliner3.groups.R")

# which data to analyze/plot
# persons = sample(sid,2) 
persons = c(1,5)
xlist = list(); xlist[[1]] = iddata[[sid[persons[1]]]][, 2]; xlist[[2]] = iddata[[sid[persons[2]]]][, 2]
ylist = list(); ylist[[1]] = iddata[[sid[persons[1]]]][ , -c(1,2)]; ylist[[2]] = iddata[[sid[persons[2]]]][ , -c(1,2)]

# 

out = pspliner3.groups(Y = ylist, X = xlist, pord = 3)
mplots = plot.sr3g(out, xcol = c("darkblue", "lightskyblue2"))
ema1 = mplots$biplot + ggtitle(paste("Persons: A = ", persons[1], "and B = ", persons[2]))
mplots$Rplots


ema2 = ggarrange(mplots$Rplots[[3]], mplots$Rplots[[8]], ncol = 2)



