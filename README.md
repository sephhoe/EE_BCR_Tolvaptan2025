# Cost Effectiveness Analysis: Tolvaptan in Autosomal Dominant Polycystic Kidney Disease (ADPKD)

Project evalautes the cost-effectiveness of tolvaptan in ADPKD

## Table of Content (FIX)

- [Overview](#overview)
- [Installation](#installation)
- [Usage](#usage)
  - [Input](#input)
  - [R](#r)
  - [Output](#output)
  - [Reports](#reports)
  - [Targets](#targets)
  - [Testing](#testing)
  - [Shiny](#shiny)

## Overview

The goal of this project is to:
- Examine semaglutide as a weight loss agent resulting in access to renal transplantation
- Compare the treatment group to the standard of care (continued dialysis)

## Installation
```
# 1: Clone the repository
  git clone https://sephhoe@dev.azure.com/sephhoe/EE_BCR_Tolvaptan2025/_git/EE_BCR_Tolvaptan2025

# 2: Open project directory

# 3: Run pipeline with:
  testing-master.qmd
```

## Usage
- Project utilizes a targets-like approach
- Testing/testing-master.qmd runs the entire pipeline 


### Input
- adpkd_tolvaptan_parameters.xlsx : input parameters for economic model  
- mortality_2023.csv : age-related mortality from Canadian life tables
- cpi2000_2025.csv : consumer price index for cost adjustments
- esrd_mortality.xlsx : alternatve mortality rates for endstage renal disease -- kidney transplant (KT) and dialysis (HD) 

### R
- global.R : Library, global functions, and save
- data-processing: functions to process raw data
  - f_costAdj: adjusting for current costs
  - f_cycleAdj: adjusting parameters for cycle length
- input-generation.R : generation of input parameters for economic model
- models.R : cost-analysis models
  - m_markov: core markov model
  - f_wrapper: wrapper function to run markov model for sensitivity analyses
  - m_MicroSim: microsimulation model to run markov probabilities for individual patients
- analysis-core.R : conducts analyses
- output.R : produces outputs 

### Output
Output classified by "Population" (representing the entire cohort) or as cost per individual
- CEA Plane Plot.png: Cost-effectiveness plane 
- CEAC Plot.png: cost-effectiveness acceptability curve
- report: R environment for all outputs to be used in the report


### Reports
- rmdReferenceDoc: reference doc to be used for quarto document
- Tolvaptan Report.qmd: code to generate report
- Tolvaptan Report.docx: report word document

### Targets
- _targets.R : pipeline structure
- _targets: meta data and targets objects

### Testing
- testing-master.R : runs the entire project without targets pipeline tool
