# ---- Tornado plot ----
plot_tornado <- function(df, parameter_names, outcome_name, base_outcome){
  
  # names  
  param_names <- parameter_names
  
# df: generating the df    
  df <- df %>% 
    select(parameter, level, all_of(outcome_name)) %>%
    pivot_wider(names_from = level, values_from = all_of(outcome_name)) %>%
    rename(Parameter=parameter,
           Lower_Bound = low,
           Upper_Bound = high) %>% 
    mutate(UL_Difference = abs(Upper_Bound - Lower_Bound))
  
  base.value <- base_outcome # value of base outcome
  
  # get order of parameters according to size of intervals
  order.parameters <- df %>% arrange(UL_Difference) %>%
    mutate(Parameter=factor(x=Parameter, levels=Parameter)) %>%
    select(Parameter) %>% unlist() %>% levels()
  
  # width of columns in plot (value between 0 and 1)
  width <- 0.95
  
# df.2: Formating dataframe for ggplot
  df.2 <- df %>% 
    # gather columns Lower_Bound and Upper_Bound into a single column using gather
    gather(key='type', value='output.value', Lower_Bound:Upper_Bound) %>%
    # just reordering columns
    select(Parameter, type, output.value, UL_Difference) %>%
    # create the columns for geom_rect
    mutate(Parameter=factor(Parameter, levels=order.parameters),
           ymin=pmin(output.value, base.value),
           ymax=pmax(output.value, base.value),
           xmin=as.numeric(Parameter)-width/2,
           xmax=as.numeric(Parameter)+width/2,
           type = recode(type, Lower_Bound = "Lower Bound", Upper_Bound = "Upper Bound"))
  
# Tornado Plot  
  p <- ggplot() + 
    geom_rect(data = df.2, 
              aes(ymax=ymax, ymin=ymin, xmax=xmax, xmin=xmin, fill=type)) +
    theme_bw() + 
    theme(#axis.title.y=element_blank(), 
      legend.position = 'bottom',
      legend.title = element_blank(),
      legend.text = element_text(size = 11),
      axis.text.x = element_text(size = 9),  # Adjust the font size as needed
      axis.text.y = element_text(size = 9),
      axis.title.x = element_text(margin = margin(r = 10), size = 11),
      axis.title.y = element_text(margin = margin(r = 10), size = 11)) + 
    geom_hline(yintercept = base.value) +
    scale_x_continuous(breaks = c(1:length(order.parameters)), 
                       labels = order.parameters) +
    scale_y_continuous(labels = dollar_format()) + # change this to comma to remove dollars
    labs(y ="Incremental Cost-Effectiveness Ratio (ICER)") +
    coord_flip() +
    scale_fill_viridis_d(option = "cividis")
  
  
# Output   
  output = list(
    table = df,
    plot = p)
  
  return(output)
  
  
}    
