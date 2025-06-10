library(dplyr)
library(readxl)
library(readr)
library(tidyverse)
library(lubridate)
library(ggplot2)
library(openxlsx)
library(pROC)
library(doParallel)
library(foreach)
library(ggpubr)
library(here)
library(scales)
library(knitr)
library(quarto)
library(Hmisc)

options(scipen = 999)
save <- "Output/"

# chooseCRANmirror(graphics = FALSE, ind = 1)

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
  
  # Moving output
  
  if(output_dir == "none"){
    
    file.remove(output_file)
    
  }else{
    
    file.rename(output_file, paste0(output_dir,"/",output_file))
    
  }
}
