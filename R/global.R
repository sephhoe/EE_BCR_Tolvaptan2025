# install once if not already installed
if (!requireNamespace("librarian", quietly = TRUE)) {
  install.packages("librarian")
}

# load librarian
library(librarian)

# Install (if missing) + Load all in one call
librarian::shelf(
  renv,
  tidyverse,
  readxl,
  openxlsx,
  pROC,
  doParallel,
  foreach,
  ggpubr,
  here,
  scales,
  knitr,
  quarto,
  Hmisc,
  lubridate,
  stringr,
  truncnorm,
  gtools
)

options(scipen = 999)
save <- "Output/"

chooseCRANmirror(graphics = FALSE, ind = 1)

#### ==== Global Functions ==== ####

# : Function to render quarto document
quarto_render_move <- function(input, output_file, output_format, output_dir, reportParams){
  
  # Rendering quarto document
  quarto_render(input = input,
                output_file = output_file,
                output_format = output_format,
                execute_dir = here(),
                execute_params = list(reportParams = reportParams)
  ) # end
  
  # # Moving output
  # 
  # if(output_dir == "none"){
  #   
  #   file.remove(output_file)
  #   
  # }else{
  #   
  #   file.rename(output_file, paste0(output_dir,"/",output_file))
  #   
  # }
}
