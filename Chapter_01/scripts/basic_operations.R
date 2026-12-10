# Basic calculations, vectors, data import, and plotting from Course 12.

4 + 7
6 * 2

my.data <- 5
my.data <- 5 + 3
my.other.data <- my.data * 2

my.data
my.other.data

a <- 5
a + 3
b <- c(5, 6, 7)
b + 3

furin.file <- "/path/to/your/file/furin_data.csv"
my.data <- read.csv(furin.file, sep = "\t")
plot(my.data$Naive.KO.1)
plot(my.data)
