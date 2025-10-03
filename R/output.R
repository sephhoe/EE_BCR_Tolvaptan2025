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
    table = df %>% arrange(desc(UL_Difference)),
    plot = p)
  
  return(output)
  
  
}    

# ---- Cost-effectiveness Plane Plot ----
plot_cea_plane <- function(df, x, y, wtp = 150000){

# Arguments
  # df: dataframe with incremental costs and incremental QALYs
  # x: name of the column with incremental QALYs
  # y: name of the column with incremental costs
  # wtp: willingness to pay threshold (default = 150000)
  
  
# p1: cea plot  
  p1 <- ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(shape = 1, color = "#232B2B") +
    stat_ellipse() +
    geom_hline(yintercept = 0, color = "darkgray") +
    geom_vline(xintercept = 0, color = "darkgray") +
    geom_abline(intercept = 0, slope = wtp, color = "blue", linetype = "dashed") +
    
  # Theme of the plot
    theme_bw() +
    
    theme(
      panel.border = element_blank(),
      # panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(colour = "darkgray"),
      plot.title = element_text(size = 22),
      legend.position = 'top',
      legend.title = element_blank(),
      legend.text = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 45, hjust = 1),  # Adjust the font size as needed
      axis.text.y = element_text(size = 16),
      axis.title.x = element_text(margin = margin(r = 10), size = 22),
      axis.title.y = element_text(margin = margin(r = 10), size = 22)
    ) + 
    labs(y = "Incremental Costs (CAD)", x = "Incremental QALYs") +
    scale_y_continuous(labels = dollar_format())
  
  p1
  
  return(p1)
}



# ---- Cost-effectiveness Acceptability Curve (CEAC) ----
plot_ceac <- function(df, risk_col, benefit_col, wtp_max, wtp_by, n_sim){

# Arguments
  # df: dataframe with incremental costs and incremental QALYs
  # risk: name of the column with incremental costs
  # benefit: name of the column with incremental QALYs
  # wtp_max: maximum willingness to pay threshold 
  # wtp_by: increment of willingness to pay threshold 

# risk: risk column name from dataframe   
  risk = df[[risk_col]]
  
# benefit: benefit column name from dataframe  
  benefit = df[[benefit_col]]

# WTP: WTP sequence    
  WTP <- seq(from=0, to = wtp_max, by=wtp_by)


# ceac.m: Matrix
  ceac.m <- data.frame(matrix(nrow=n_sim, ncol=length(WTP)))
  for(i in 1:length(WTP)){
    ceac.m[,i] <- benefit*WTP[i] - risk
  }

# ceac.prop: CEAC proportions
 
## ceac.m is a matrix of net benefit results (rows = simulations, columns = WTP values).
## colsums(ceac.m > 0) returns a logical matrix: TRUE if a given simulation favors the intervention, FALSE otherwise.
  
  ceac.prop <- data.frame(matrix(nrow=1, ncol=length(WTP)))
  for(i in 1:length(WTP)){
    ceac.prop[,i] <- sum(ceac.m[,i]>0)
  }

  ceac.prop <- (colSums(ceac.m > 0) / n_sim) %>%
    as_tibble() %>%
    rename(prop = value) %>%
    mutate(WTP = WTP)
  
  ceac.prop$WTP <- WTP

  
# ceac.plot: 
  ceac.plot <- ggplot(ceac.prop, aes(x = WTP, y = prop)) +
    geom_line() + #linetype="dashed", position=position_jitter(w=50000,h=0))+
    ylim(0,1) +
    theme_bw() +
    theme(
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.major.y = element_line(color = "gray"),
      panel.grid.minor = element_blank(),
      axis.line = element_line(colour = "black"),
      plot.title = element_text(size = 22),
      legend.position = 'top',
      legend.title = element_blank(),
      legend.text = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 45, hjust = 1),  # Adjust the font size as needed
      axis.text.y = element_text(size = 16),
      axis.title.x = element_text(margin = margin(r = 10), size = 22),
      axis.title.y = element_text(margin = margin(r = 10), size = 22)) +
    labs(y = "Proportion Cost-efective", x = "Willingness to pay threshold (CAD)") +
    scale_x_continuous(labels = dollar_format())
  

# Output  
  ceac.l <- list(matrix = ceac.m, prop = ceac.prop, plot = ceac.plot)
  
  return(ceac.l)
  
}






