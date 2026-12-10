# Reading spreadsheet and delimited data examples from Course 12.

library(gdata)

my.data <- read.xls("data_file.xlsx", sheet = 1)
my.data <- read.csv("fdata_file.csv", sep = "\t", row.names = 1)

furin.file <- "/path/to/your/file/furin_data.csv"
my.data <- read.csv(furin.file, sep = "\t")
str(my.data)
