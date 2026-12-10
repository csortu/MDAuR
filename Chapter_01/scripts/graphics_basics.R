# Basic graphics and JPEG output examples from Course 12.

b <- rnorm(1000)
hist(b)

# Set the working directory before writing the output file, for example:
# setwd("/home/path/to/your/files")       # Linux/Unix
# setwd("/Users/User Name/Documents/FOLDER") # macOS
# setwd("c:/path/to/my/directory/")       # Windows

jpeg(filename = "my_first_plot.jpg")
hist(b)
dev.off()

jpeg(filename = "my_first_plot.jpg", width = 640, height = 480, res = 100, quality = 100)
hist(b)
dev.off()
