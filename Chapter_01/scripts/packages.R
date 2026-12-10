# Package installation and loading examples from Course 12.

install.packages("ggplot2")
install.packages("ggplot2", lib = "/home/mydir/Rpackages/")

ap <- available.packages()
row.names(ap)

library(ggplot2)

# Historical Bioconductor installation commands used in the course:
# source("http://bioconductor.org/biocLite.R")
# biocLite("edgeR")
library(edgeR)
