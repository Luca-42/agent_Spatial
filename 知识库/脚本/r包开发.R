#r包开发spc，使用环境spc-package
library(usethis)
library(devtools)
library(roxygen2)
# 检查
has_devel()


first_row = "r-lib/devtools"
first_row
remotes::install_github (first_row,dependencies = TRUE,upgrade = 'never') 
