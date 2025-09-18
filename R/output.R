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

# ---- Cost-effectiveness Plane Plot ----
# Plotting

CEA_plot <- function(df, x, y){
  
  p1 <- ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point(shape = 1) +
    stat_ellipse() +
    geom_hline(yintercept = 0) +
    geom_vline(xintercept = 0) +
    # geom_abline(slope = 1, intercept = 0, color = "gray") +  # Add a line with slope 1
    # geom_abline(slope = 2, intercept = 0, color = "gray") +  # Add a line with slope 1
    # geom_abline(slope = 4, intercept = 0, color = "gray") +  # Add a line with slope 1
    # geom_abline(slope = 1/8, intercept = 0, color = "gray") +  # Add a line with slope 1
    # geom_abline(slope = 1/16, intercept = 0, color = "gray") +  # Add a line with slope 1
    # geom_abline(slope = 1/32, intercept = 0, color = "gray") +  # Add a line with slope 1
    # geom_abline(slope = 1/64, intercept = 0, color = "gray") +  # Add a line with slope 1
    scale_x_continuous(limits = c(-1, 1)) +  
    scale_y_continuous(limits = c(-1, 1)) +  
    theme_bw() +
    theme(
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      # panel.grid.major.y = element_line(color = "gray"),
      panel.grid.minor = element_blank(),
      axis.line = element_line(colour = "black"),
      plot.title = element_text(size = 22),
      legend.position = 'top',
      legend.title = element_blank(),
      legend.text = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 45, hjust = 1),  # Adjust the font size as needed
      axis.text.y = element_text(size = 16),
      axis.title.x = element_text(margin = margin(r = 10), size = 22),
      axis.title.y = element_text(margin = margin(r = 10), size = 22)
    ) 
  
  return(p1)
}


base_plot <- CEA_plot(base, x = "Benefit", y = "Risk") + coord_cartesian(ylim = c(-0.01, 0.03), xlim = c(0,0.5)) +
  ylab("Incremental Risk") + xlab("Incremental Benefit")




PSA_plot <- CEA_plot(PSA, x = "Benefit", y = "Risk") + coord_cartesian(ylim = c(-0.01, 0.03), xlim = c(0,0.5)) +
  ylab("Incremental Risk") + xlab("Incremental Benefit")




# CEAC function
CEAC_dfgen.fxn <- function(risk, benefit){
  
  WTP <- seq(from=0, to=1, by=0.001)
  
  
  #IRBR matrix
  ceac.m <- data.frame(matrix(nrow=1000, ncol=length(WTP)))
  for(i in 1:length(WTP)){
    ceac.m[,i] <- benefit*WTP[i] - risk
  }
  
  #CEAC proportions
  ceac.prop <- data.frame(matrix(nrow=1, ncol=length(WTP)))
  for(i in 1:length(WTP)){
    ceac.prop[,i] <- sum(ceac.m[,i]>0) 
  }
  
  ceac.prop <- as_tibble(t(ceac.prop/1000)) %>% rename(prop = V1)
  ceac.prop$WTP <- WTP
  
  l<-list(matrix = ceac.m, prop = ceac.prop)
}

# CEAC list
CEAC_list <- CEAC_dfgen.fxn(PSA$Risk, PSA$Benefit)


CEAC_plot.fxn <- function(df, x, y){
  
  #Plotting 
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_line() + #linetype="dashed", position=position_jitter(w=50000,h=0))+
    ylim(0,1) +
    theme_bw() +
    theme(
      panel.border = element_blank(),
      panel.grid.major = element_blank(),
      # panel.grid.major.y = element_line(color = "gray"),
      panel.grid.minor = element_blank(),
      axis.line = element_line(colour = "black"),
      plot.title = element_text(size = 22),
      legend.position = 'top',
      legend.title = element_blank(),
      legend.text = element_text(size = 16),
      axis.text.x = element_text(size = 16, angle = 45, hjust = 1),  # Adjust the font size as needed
      axis.text.y = element_text(size = 16),
      axis.title.x = element_text(margin = margin(r = 10), size = 22),
      axis.title.y = element_text(margin = margin(r = 10), size = 22))
  
  return(p)     
}

PSA_CEAC_plot <- CEAC_plot.fxn(CEAC_list[["prop"]], x = "WTP", y = "prop") + ylab("Proportion where Benefit > Risk") + xlab("Threshold µ") + coord_cartesian(ylim = c(0, 1), xlim = c(0,0.08))

#+
# geom_vline(xintercept = 0.435, linetype = "dashed", color = "red") +
# annotate("text", x = 0.60, y = 0.5, label = "(0.44, 0.50)", color = "black", size = 6)

ggsave(save("IRBR-CEACPlot_PSA_v2.png"), height = 7, width = 11, plot = PSA_CEAC_plot, dpi=300)

