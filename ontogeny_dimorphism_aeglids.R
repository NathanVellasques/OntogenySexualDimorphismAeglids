####                                                          #####
#                                                                 #
#             Ontogeny of Sexual Dimorphism in Aeglids            #
#    by Nathan HR Vellasques, Luddy C Searom, Setuko Masunari,    #
#                Sandro Santos and Alexandre V palaoro            #
#                                                                 #
#          Special Thanks to Zack Graham, Mayara P Neves and      #
#         Christian Klunk for helping with the writing and        #
#  Érico AFMO Teodósio and all of the undergraduate and graduate  #
#     researchers of the laboratory of carcinology of the UFSM    #
#             responsible for collecting and measuring            #
#                  the animals used in this study                 #
#                                                                 #
####                                                           ####

## loading packages
library(openxlsx)
library(tidyverse)
library(mcp)
library(brms)
library(gridExtra)
library(grid)
library(loo)

############################# LOADING THE DATA #################################
## Setting the directory, remember you have to change it for your own PC
setwd("C:/Users/natha/OneDrive/Área de Trabalho/Aegla/Dados")

## loading the data

# we're working here with linear measures of carapace and claw length of male  #
# and females of three species of the family Aeglidae (Decapoda:Anomura) these #
# species are: Aegla schmitti, Aegla platensis and Aegla longirostri           #

# get species names
species <- getSheetNames("data_aeglids_github.xlsx")

# create a list that stores the data frames of each species
data <- lapply(species, function(sheet) {
  read.xlsx("data_aeglids_github.xlsx", sheet = sheet, colNames = TRUE) 
})

#name the dataframes
names(data) <- species

# these dataframes have different strucutres, Nas, non numerical columns etc. #
# besides, to study allometry it is recommended to log transform the data in  #
# order to linearize the relationship between the variables, so let's do it!  #

## remove missing data, standardize dataframe and log transform 
# removing NAs
data <- lapply(data, function(x) drop_na(x))

# longirostri has data of two different populations which can be different
# so, for now we'll work with only one population, the one with more specimens

# this is the one with the most specimens
data[["longirostri"]] <- filter(data[["longirostri"]], Population == "Graciano")

# now delete the Population column so it doesn't cause problems ahead
data[["longirostri"]]$Population <- NULL

#platensis has a MPH (major propodus height) column, we're excluding it as we 
# won't use this measure
data[["platensis"]]$MPH <- NULL

# let's male sure all the columns are numerical except for the sex column 
data <- lapply(data, function(df) {
  df[, -1] <- lapply(df[, -1, drop = FALSE], as.numeric)
  return(df)
})

# many species of aeglids present heterochely (one claw larger than the other)
# in this analysis, we're focusing in the major claw as it is the one supposed 
# to be the most important in intraspecific conflicts

# so, now let's create a column for the major claw! 
data <- lapply(data, function(df) {
  # schmitti has only a column for Major claw, so it is not included
  if(all(c("LPL", "RPL") %in% names(df))) {
    df$MPL <- pmax(df$LPL, df$RPL)
    # removing original columns
    df <- df[, !names(df) %in% c("LPL", "RPL")]
  }
  return(df)
})

# log transform
data <- lapply(data, function(df) {
  df[, -1] <- lapply(df[, -1, drop = FALSE], log)
  return(df)
})

# now, we are going to divide males and females of each species
log_data <- list(
  males = lapply(data, function(df) df[df$Sex == "Male", ]),
  females = lapply(data, function(df) df[df$Sex == "Female", ])
)

# as you can see, there's two extreme outliers in the data of A. longirostri
ggplot(log_data[["males"]][["longirostri"]], aes(x = CL, y = MPL)) +
  geom_point() +
  theme_classic()

# the problem with these, specially the one with extreme low CL
# is that the priors for one of the parameters we want to estimate is a uniform
# distribution across the range of our data, but the range is highly sensitive 
# to outliers, and as you can see, there's nothing
# among that point and the bulk of the data, so it artificially expands 
# the range of the data without adding information
# if you want, you can run the analysis with them, but to avoid complications 
# we'll simply exclude them
log_data[[1]][[1]] <- log_data[[1]][[1]][-which.min(log_data[[1]][[1]]$MPL),]
log_data[[1]][[1]] <- log_data[[1]][[1]][-which.min(log_data[[1]][[1]]$CL),]

# now take a look
ggplot(log_data[["males"]][["longirostri"]], aes(x = CL, y = MPL)) +
  geom_point() +
  theme_classic()

# finally, we're ready to run the analysis itself

######################### MODEL SELECTION #####################################
# the whole thing can last up to 2 hours and use about 10 GB of space
# so you can skip this and go to the next session if you want

# We'll be using the package mcp to run a linear and a piecewise 
# linear regression mcp is bayesian and runs on JAGS, 
# so we'll start declaring priors and the formulas

## Declaring priors and formulas

# priors
# we don't have information on the intercept position nor the breakpoint 
# position so we'll be using the default priors of the mcp package
# however, for the slopes, the default is not great
# this is because the default for the slopes is a t distribution with mean 0
# however, slopes smaller than 0 have never been found in crustacean claws
# and slopes smaller than 1 but larger than 3 are very very very rare
# so, we'll use a uniform distribution from 1.0 to 3.0 as our prior

prior <- list(
  CL_1   = "dunif(1.0, 3.0)", # slope of the first segment
  CL_2   = "dunif(1.0, 3.0)" # slope of the second segment
)

# the formulas 
# we'll test what's the best model that describes
# the allometric relationship whether it is linear, piecewise linear with
# one or two variances and with joint or disjoint lines

# a linear regression
mono_model = list(
  MPL ~ 1 + CL
)

# piecewise with a joined lines and one variance
seg_model = list(
  MPL ~ 1 + CL,
  MPL ~ 1 ~ 0 + CL
)

# piecewise with joined lines and two variances
het_seg_model = list(
  MPL ~ 1 + CL,
  MPL ~ 1 ~ 0 + CL + sigma(1)
)

# piecewise with disjoint lines and one variance
homo_jump_seg_model = list(
  MPL ~ 1 + CL,
  MPL ~ 1 ~ 1 + CL
)

# piecewise with disjoint lines and two variances
het_jump_seg_model = list(
  MPL ~ 1 + CL,
  MPL ~ 1 ~ 1 + CL + sigma(1)
)

# now we define the number of generations of burnin and sampling
burnin <- 10000
samples <- 30000

# finally, we define initial values

##  Let's run these models at last

# linear models
male_linear <- lapply(log_data[["males"]], function(x) {
  mcp(data = x, model = mono_model, chains = 4, cores = 4, 
      prior = list(CL_1 = "dunif(1.0, 3.0)"), 
      adapt = burnin, iter = samples)}) 

female_linear <- lapply(log_data[["females"]], function(x) {
  mcp(data = x, model = mono_model, chains = 4, cores = 4, 
      prior = list(CL_1 = "dunif(1.0, 3.0)"), 
      adapt = burnin, iter = samples)}) 

# piecewise joint one variance
male_seg <- lapply(log_data[["males"]], function(x) {
  mcp(data = x, model = seg_model, chains = 4, cores = 4,
      prior = prior, adapt = burnin, iter = samples,
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

female_seg <- lapply(log_data[["females"]], function(x) {
  mcp(data = x, model = seg_model, chains = 4, cores = 4,
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

# piecewise joint two variances
male_seg_two <- lapply(log_data[["males"]], function(x) {
  mcp(data = x, model = het_seg_model, chains = 4, cores = 4, 
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

female_seg_two <- lapply(log_data[["females"]], function(x) {
  mcp(data = x, model = het_seg_model, chains = 4, cores = 4,
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

# piecewise disjoint one variance
male_seg_d <- lapply(log_data[["males"]], function(x) {
  mcp(data = x, model = homo_jump_seg_model, chains = 4, cores = 4, 
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

female_seg_d <- lapply(log_data[["females"]], function(x) {
  mcp(data = x, model = het_jump_seg_model, chains = 4, cores = 4, 
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

# piecewise disjoint two variances
male_seg_d_two <- lapply(log_data[["males"]], function(x) {
  mcp(data = x, model = homo_jump_seg_model, chains = 4, cores = 4,
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

female_seg_d_two <- lapply(log_data[["females"]], function(x) {
  mcp(data = x, model = het_jump_seg_model, chains = 4, cores = 4,
      prior = prior, adapt = burnin, iter = samples, 
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))})

## Hopefully, everything worked, now, we'll check the convergence 
# of these models
## trace plots
# linear
lapply(male_linear, plot_pars)
lapply(female_linear, plot_pars)

# piecewise one variance joint
lapply(male_seg, plot_pars)
lapply(female_seg, plot_pars)

# piecewise two variances joint
lapply(male_seg_two, plot_pars)
lapply(female_seg_two, plot_pars)

# piecewise one variance disjoint
lapply(male_seg_d, plot_pars)
lapply(female_seg_d, plot_pars)

# piecewise two variances disjoint
lapply(male_seg_d_two, summary)
lapply(female_seg_d_two, summary)

## summary
# linear
lapply(male_linear, summary)
lapply(female_linear, summary)

# piecewise one variance joint
lapply(male_seg, summary)
lapply(female_seg, summary)

# piecewise two variances joint
lapply(male_seg_two, summary)
lapply(female_seg_two, summary)

# piecewise one variance disjoint
lapply(male_seg_d, summary)
lapply(female_seg_d, summary)

# piecewise two variances disjoint
lapply(male_seg_d_two, summary)
lapply(female_seg_d_two, summary)

## Taking a look at the regressions
# linear
lapply(male_linear, plot)
lapply(female_linear, plot)

# piecewise one variance joint
lapply(male_seg, plot)
lapply(female_seg, plot)

# piecewise two variances joint
lapply(male_seg_two, plot)
lapply(female_seg_two, plot)

# piecewise one variance disjoint
lapply(male_seg_d, plot)
lapply(female_seg_d, plot)

# piecewise two variances disjoint
lapply(male_seg_d_two, plot)
lapply(female_seg_d_two, plot)

## Ok! Now, we'll use leave one out cross validation to choose the best model
# we'll make this using the function loo of the loo package
# linear
loo_male_linear <- lapply(male_linear, loo)
loo_female_linear <- lapply(female_linear, loo)

# piecewise one variance joint
loo_male_seg <- lapply(male_seg, loo)
loo_female_seg <- lapply(female_seg, loo)

# piecewise two variances joint
loo_male_seg_two <- lapply(male_seg_two, loo)
loo_female_seg_two <- lapply(female_seg_two, loo)

# piecewise one variance disjoint
loo_male_seg_d <- lapply(male_seg_d, loo)
loo_female_seg_d <- lapply(female_seg_d, loo)

# piecewise two variances disjoint
loo_male_seg_d_two <- lapply(male_seg_d_two, loo)
loo_female_seg_d_two <- lapply(female_seg_d_two, loo)

# great! now, we'll compare the estimated log pointwise predictive density 
# (elpd) of each model our criterion for chooshing the best model is the one 
# with the lowest elpd, if the difference between the elpd of the best model 
# and the second best model (elpd diff) is larger than 4 and the ratio between 
# elpd diff and the standard deviation of elpd diff (se_diff) is larger than 
# 1.96 else the best model is the one with the lowest number of 
# degrees of freedom 
# we'll compare it by species and sex

## males
# models to be compared
loo_objects_male <- list(
  loo_male_linear,
  loo_male_seg,
  loo_male_seg_two,
  loo_male_seg_d,
  loo_male_seg_d_two
)

# Aegla longirostri
# combining the models
longirostri_male_loo <- lapply(loo_objects_male, `[[`, "longirostri")
# model selection
loo_compare(longirostri_male_loo)

# Aegla schmitti
schmitti_male_loo <- lapply(loo_objects_male, `[[`, "schmitti")
loo_compare(schmitti_male_loo)

# Aegla platensis
platensis_male_loo <- lapply(loo_objects_male, `[[`, "platensis")
loo_compare(platensis_male_loo)

## females
loo_objects_female <- list(
  loo_male_linear,
  loo_male_seg,
  loo_male_seg_two,
  loo_male_seg_d,
  loo_male_seg_d_two
)
# Aegla longirostri
longirostri_female_loo <- lapply(loo_objects_female, `[[`, "longirostri")
loo_compare(longirostri_female_loo)

# Aegla schmitti
schmitti_female_loo <- lapply(loo_objects_female, `[[`, "schmitti")
loo_compare(schmitti_female_loo)

# Aegla platensis
platensis_female_loo <- lapply(loo_objects_female, `[[`, "platensis")
loo_compare(platensis_female_loo)

# So, for the females the best model is the linear one, and for the males
# any of the piecewise ones with one variance are equally good
# we're choosing then for the males the one with one variance and joined lines
# this is because joined lines makes more biological sense, as the only thing
# happening is a change in allometry level, while the disjoint means there's 
# some kind of jump

########### START HERE IF YOU SKIPPED THE MODEL SELECTION PART ###############

# run these priors and formulas

# we don't have information on the intercept position nor the breakpoint 
# position so we'll be using the default priors of the mcp package
# however, for the slopes, the default is not great
# this is because the default for the slopes is a t distribution with mean 0
# however, slopes smaller than 0 have never been found in crustacean claws
# and slopes smaller than 1 but larger than 3 are very very very rare
# so, we'll use a uniform distribution from 1.0 to 3.0 as our prior

prior <- list(
  CL_1   = "dunif(1.0, 3.0)", # slope of the first segment
  CL_2   = "dunif(1.0, 3.0)" # slope of the second segment
)


# linear regression
mono_model = list(
  MPL ~ 1 + CL
)

# piecewise regression
seg_model = list(
  MPL ~ 1 + CL,
  MPL ~ 1 ~ 0 + CL
)

# number of generations of burnin and sampling
burnin <- 10000
samples <- 30000

# running the models you'll need ahead
female_linear <- lapply(log_data[["females"]], function(x) {
  mcp(data = x, model = mono_model, chains = 4, cores = 4, 
      prior = list(CL_1 = "dunif(1.0, 3.0)"), 
      adapt = burnin, iter = samples)})

male_seg <- lapply(log_data[["males"]], function(x) {
  mcp(data = x, model = seg_model, chains = 4, cores = 4, 
      prior = prior, adapt = burnin, iter = samples,
      inits = list(cp_1 = mean(c(min(x$CL), max(x$CL))), 
                   CL_1 = 1.0, CL_2 = 1.0))}) 

# checking convergence

lapply(female_linear, plot_pars)
lapply(male_seg, plot_pars)

lapply(male_seg, summary)
lapply(female_linear, summary)

######################## PLOTTING THE MODELS ###################################

## Let's extract the parameters of the chosen models then
lapply(male_seg, summary)
lapply(female_linear, summary)

### Now, let's plot!
# mcp has a built in function to plot mcp objects:

plot(male_seg[["schmitti"]])

# but as you can see, that's a bit raw
# we could just write the ggplot ourselves, but the mcp plot already has some
# nice features like drawing 50 random posterior lines and the density curves
# that show the breakpoint position so, we'll only modify the layers

str(plot(male_seg[["schmitti"]])) 

# layer two controls the fitted posterior lines
# layer 4 controls the aes of the density curve
# layer 6 controls the aes of the predictive interval
# this almost feels illegal, but in order for the cp density to be plotted 
# with the right y scale, we must create this fake point. Without it the
# density curve stays weirdly high or low in the graph. you can run it without
# this point and see it by yourself. What it does is force the y range 
# to be the one we stablished. Then, we paint it white so it does not show in 
# the graphics it does not interfere in any analysis, we just use it to 
# correct the scale

# in which line we'll add the point
# note this value is just the nrow of each species
insert <- c(schmitti = 774, platensis = 459, longirostri = 275)

# now, insert the point
male_seg <- map2(male_seg, insert, function(x, idx) {
  x$data <- x$data %>% add_row(MPL = -0.25, CL = 2.5, .before = idx)
  x
})

## now, let's make the graphics

# the title of the graphics
full_names <- c(
  schmitti    = "Aegla schmitti",
  platensis   = "Aegla platensis",
  longirostri = "Aegla longirostri"
)

# males

male_plot <- imap(male_seg, function(species_data, short_name) {
  
  # Get the full name for the title
  full_name <- full_names[[short_name]]
  
  # Making the plot
  p <- plot(species_data, q_predict = TRUE) +
    coord_cartesian(ylim = c(-0.25, 3.25), xlim = c(1.5, 3.5)) +
    theme_classic() +
    geom_point(color = "#5D3A9B", alpha = 0.8) +
    geom_point(data = subset(species_data$data, MPL == -0.25), 
               color = "white") +
    geom_abline(slope = 1, intercept = -2.0, 
                linetype = "dashed", linewidth = 1.0) +
    labs(title = full_name) +   
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.title = element_text(face = "italic"),
      text = element_text(size = 24)
    )
  
  # Remove y‑axis for all but the first species, this will make sense later
  if (short_name != names(male_seg)[1]) {
    p <- p + theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    )
  }
  
  p
})

female_plot <- imap(female_linear, function(species_data, short_name) {
  
  p <- plot(species_data, q_predict = TRUE) +
    coord_cartesian(ylim = c(-0.25, 3.25), xlim = c(1.5, 3.5)) +
    theme_classic() +
    geom_point(color = "#E66100") +
    geom_abline(slope = 1, intercept = -2.0, linetype = "dashed", 
                linewidth = 1.0) +
    theme(
      axis.title.x = element_text(color = "transparent"),    
      axis.title.y = element_blank(),
      text = element_text(size = 24),
    ) 
  
  if (short_name != names(female_linear)[1]) {
    p <- p + theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    )
  }
  
  p
  
})

# let's change the color of the posterior lines, their width and the order of
# the layers, so that the lines stay in front of the points
male_plot <- map(male_plot, function(x) {
  x[["layers"]][[2]][["aes_params"]][["colour"]] <- "black"
  x[["layers"]][[2]][["aes_params"]][["linewidth"]] <- 1.0
  x$layers <- x$layers[c(1, 5, 6, 2, 3, 4, 7)]
  
  x
})

female_plot <- map(female_plot, function(x) {
  x[["layers"]][[2]][["aes_params"]][["colour"]] <- "black"
  x[["layers"]][[2]][["aes_params"]][["linewidth"]] <- 1.0
  x$layers  <- x$layers[c(1, 4, 2, 3, 5)]
  
  x
})
  
# Good! now, we'll organize these graphs to print all of them together
# Top row with male label
top_row <- arrangeGrob(
  male_plot$longirostri, male_plot$schmitti, male_plot$platensis,
  nrow = 1, ncol = 3,
  right  = textGrob("Male", 
                    rot = 90,                    
                    gp = gpar(fontsize = 24,   
                              fontfamily = "sans"),
                    vjust = 0.5,                  
                    hjust = 0.5)                  
)

# Bottom row with female label
bottom_row <- arrangeGrob(
  female_plot$longirostri, female_plot$schmitti, female_plot$platensis,
  nrow = 1, ncol = 3,
  right = textGrob("Female", 
                   rot = 90,
                   gp = gpar(fontsize = 24,
                             fontfamily = "sans"),
                   vjust = 0.5,
                   hjust = 0.5)
)

# Behold! The result of the sweat of our brow!
grid.arrange(top_row, bottom_row, nrow = 2)

########################### Hypothesis testing ################################

# As you can see, in all species only males
# have a breakpoint and in all species the male increases the slope after the
# breakpoint. We want now to investigate whether the slope before and after 
# the break is equal or different of the slope of the females. If the slope 
# is the same before the break and different after, it could mean that the 
# sexes are not yet differentiated before the break, meaning tha the breakpoint 
# is the main driver of dimorphism

# To test this idea, we'll extract the posterior distribution of the slope of 
# males and females before and after the breakpoint, and then compare them with 
# the function hypothesis of the brms() package

# combining the posterior distributions of the chains of each species
slope_posterior_males <- map(male_seg, function(x) {
  df <- bind_rows(lapply(x$mcmc_post, as.data.frame))
  df <- df %>% mutate(Sex = "Male")
})

slope_posterior_females <- map(female_linear, function(x) {
  df <- bind_rows(lapply(x$mcmc_post, as.data.frame))
  df <- df %>% mutate(Sex = "Female")})

# now, we combine male and female of each species
slope_posterior <- map2(slope_posterior_males, slope_posterior_females, 
                        function(x,y) {
                          list(
                          first = data.frame(Male = x$CL_1, Female = y$CL),
                          second = data.frame(Male = x$CL_2, Female = y$CL)
                          )
})

# note that we kept the same column for the females because they don't have two 
# slopes, so we cannot compare the "second" slope of males and females, what did 
# then, was to repeat the first slope as the second, because our question is if 
# males and females differ in this segment

## now we can test our hypothesis!
# significance is decided based on the posterior probability that the slope
# of the male is larger than the female exceeds 95%, Post.Prob > 0.95
# it is marked with a * in the Star column

# first segment
map(slope_posterior, function(x) {
  brms :: hypothesis(x$first, "Male > Female")
})

# second segment
map(slope_posterior, function(x) {
  brms :: hypothesis(x$second, "Male > Female")
})

# great! now we can illustrate better the hypothesis by plotting the posterior
# distribution of the slopes


# the title of the graphics
full_names <- c(
  schmitti    = "Aegla schmitti",
  platensis   = "Aegla platensis",
  longirostri = "Aegla longirostri"
)

# first segment
plot_first <- imap(slope_posterior, function(df, short_name) {
  
  full_name <- full_names[[short_name]]  
  
  p <- ggplot() +
    geom_density(data = data.frame(x = df$first$Male), aes(x = x), fill = "#5D3A9B") +
    geom_density(data = data.frame(x = df$first$Female), aes(x = x), fill = "#E66100") +
    theme_classic() +
    theme(
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        plot.title = element_text(face = "italic"),
        text = element_text(size = 24)
      ) +
    labs(title = full_name) +
    coord_cartesian(ylim = c(2.127, 45), xlim = c(0.75, 3.25)) +
    geom_vline(xintercept = 1.0, linetype = "dashed")
  
  if (short_name != names(slope_posterior)[1]) {
    p <- p + theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    )
  }
  
  p
  
})

# second segment
plot_second <- imap(slope_posterior, function(df, short_name) {
  
  p <- ggplot() +
    geom_density(data = data.frame(x = df$second$Male), aes(x = x), fill = "#5D3A9B") +
    geom_density(data = data.frame(x = df$second$Female), aes(x = x), fill = "#E66100") +
    theme_classic() +
    theme(
      axis.title.y = element_blank(),
      axis.title.x = element_blank(),
      text = element_text(size = 24)
    ) +
    coord_cartesian(ylim = c(2.127, 45), xlim = c(0.75, 3.25)) +
    geom_vline(xintercept = 1.0, linetype = "dashed")
  
  if (short_name != names(slope_posterior)[1]) {
    p <- p + theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    )
  }
  
  p
  
})

# organize graphics of the top row
top_row <- arrangeGrob(
  plot_first$longirostri, plot_first$schmitti, plot_first$platensis,
  nrow = 1, ncol = 3,
  left = textGrob("First \n segment \n Density", 
                  gp = gpar(fontsize = 24,     
                            fontfamily = "sans"), 
                  vjust = 0.25,                  
                  hjust = 0.5)
  
)

# organize graphics of the bottom row
bottom_row <- arrangeGrob(
  plot_second$longirostri, plot_second$schmitti, plot_second$platensis,
  nrow = 1, ncol = 3,
  left = textGrob("Second \n segment \n Density", 
                  gp = gpar(fontsize = 24,
                            fontfamily = "sans"),
                  vjust = 0.25,
                  hjust = 0.5)
)

# now plot!
grid.arrange(top_row, bottom_row, nrow = 2)

# just as our hypothesis tests showed, in all species except A. platensis
# the male and female already have different slopes before the breakpoint
# and in all species the slope difference becomes much larger
# this raises the question: what's the effect of this increase in slope in 
# dimorphism? If the wasn't a break, how dimorphic would they be? 
# If the dimorphism is amplified by the break, how much we would need to extend
# the first allometric line to reach the same degree of dimorphism?
# If we changed the size at which the breakpoint takes place, would it affect
# dimorphism? this is what we're going to investigate in the next session!

#################### DIMORPHISM THROUGHOUT GROWTH #############################

## first, let us visualize how dimorphism behaves along ontogeny
# to do this, we need to compare males and females of the same size and compute
# how much they differ in claw length, however, we do not have males and females
# of the exact same size, so, what we'll do is generate some random x values
# across the range of the data, then use the models we fitted to predict the
# values of claw length at that size and then compare them

# generate x values
x <- map2(log_data$males, log_data$females, function(m,f) {
  data.frame(CL = runif(100, min(c(m$CL, f$CL)), max(c(m$CL, f$CL))))
})

# now we'll predict the claw length at these x values
pred_males <- map2(male_seg, x, function(df, xv) {
  predict(df, newdata = xv, summary = FALSE)
})

pred_females <- map2(female_linear, x, function(df, xv) {
  predict(df, newdata = xv, summary = FALSE)
})

# now, we'll join the predicts of each sex into one dataframe and calculate the
# difference between the predicted claw length values

diff <- map2(pred_males, pred_females, function(m,f) {
  m %>%
    # we're selecting only these columns as they're the ones that matter
    select(.draw, data_row, CL, pred_m = predict) %>%
    # now, we join male and female predictions base on CL 
    inner_join(
      f %>%
        select(.draw, data_row, pred_f = predict),
      by = c(".draw", "data_row")
    ) %>%
    # now, we calculate the difference
    mutate(diff = pred_m - pred_f)
})

# Now we calculate the mean dimorphism and the predictive interval for each x
# we're calculating three intervals: 30%, 60% and 90% predictive intervals so
# we can visualize the concentration of the posterior density around the mean

contrast <- map(diff, function(df) {
  df %>%
    group_by(data_row, CL) %>%
    tidybayes :: mean_qi(diff, .width = c(0.3, 0.6, 0.9))
})

# now let's plot!
# we want the density curve of the cp to be plotted together in our graphs
# but now we can't use the plot of the mcp, so we'll use this function from the 
# github of mcp, a function to get and draw the cp density

geom_cp_density = function(fit, facet_by, limits_y) {
  dens_scale = 0.2  # Proportion of plot height
  dens_cut = 0.05 + 0.007  # How much to move density down. 5% is ggplot default. Move a bit further.
  
  # Get varying and population change point parameter names
  if (!is.null(facet_by)) {
    cp_matches_facet = fit$.other$ST$cp_group_col == facet_by  # Varies by this column
    cp_not_facet = cp_matches_facet == FALSE | is.na(cp_matches_facet)
    varying = stats::na.omit(fit$.other$ST$cp_group[cp_matches_facet])  # The rest
    population = stats::na.omit(fit$.other$ST$cp_name[cp_not_facet][-1])  # [-1] to remove cp_0
  } else {
    varying = NULL
    population = fit$.other$ST$cp_name[-1]
  }
  
  # Get samples in long format
  samples = mcp ::: tidy_samples(fit, population = population, varying = varying, absolute = TRUE) %>%
    tidyr::pivot_longer(cols = tidyselect::starts_with("cp_"), names_to = "cp_name", values_to = "value")
  
  return(samples)
}

dens <- map(male_seg, function(df) geom_cp_density(df, NULL, c(-0.50, 0.75)))
names(dens)

# now plot!

# the title of the graphics
full_names <- c(
  schmitti    = "Aegla schmitti",
  platensis   = "Aegla platensis",
  longirostri = "Aegla longirostri"
)

cont_plot <- imap(contrast, function(df, short_name) {
  
  full_name <- full_names[[short_name]]
  
  # these are some graphical parameters that we need to define
  limits_y = c(-0.50, 0.75)
  limits_x = c(1.0, 4.0)
  dens_scale = 0.2  
  dens_cut = 0.05 + 0.007 

  p <- ggplot(df, aes(x = CL, y = diff)) +
      coord_cartesian(ylim = limits_y, xlim = limits_x) +
      theme_classic() +
      theme(
        plot.title = element_text(face = "italic"),
        text = element_text(size = 28),
        axis.title.y = element_blank(),
      ) + 
      labs(title = full_name, x = "log(Carapace length) (mm)") +
      geom_ribbon(data = subset(df, .width == 0.9),
                  aes(ymin = .lower, ymax = .upper),
                  fill = "gray85", alpha = 1.0) +
      geom_ribbon(data = subset(df, .width == 0.6),
                  aes(ymin = .lower, ymax = .upper),
                  fill = "gray65", alpha = 2.25) +
      geom_ribbon(data = subset(df, .width == 0.3),
                  aes(ymin = .lower, ymax = .upper),
                  fill = "gray45", alpha = 3.25) +
      stat_density(aes(
        x = value,
        y = after_stat(!!str2lang("scaled")) * diff(limits_y) * dens_scale +  
          limits_y[1] -  
          diff(limits_y) * dens_cut,  
        group = paste0(.chain, cp_name),  
        color = .chain
      ),
      data = dens[[short_name]],
      position = "identity",
      geom = "line",
      show.legend = FALSE
      ) +
      geom_hline(yintercept = 0, linetype = "dashed", linewidth = 1.25) +
      geom_line(linewidth = 1.25)
  
  if (short_name != names(slope_posterior)[1]) {
    p <- p + theme(
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank()
    )
  }
  
  if (short_name != names(slope_posterior)[2]) {
    p <- p + theme(axis.title.x = element_text(color = "transparent"),
)
  }
  
  p
  })

difference_graphs <- arrangeGrob(
  cont_plot[[1]], cont_plot[[2]], cont_plot[[3]],
  nrow = 1, ncol = 3,
  left = textGrob("Sexual dimorphism in\n major claw length (male - female)", 
                  rot = 90,
                  gp = gpar(fontsize = 28,
                            fontfamily = "sans"),
                  vjust = 0.5,
                  hjust = 0.5)
)
view(pred_females$schmitti)

grid.arrange(difference_graphs)

# now we can see that, in A. schmitti and A. longirostri, dimorphism already
# starts to increase before the breakpoint, while in A. platensis there's no
# dimorphism untill the breakpoint happens
# however, in every species, dimorphism begins to accrue at a much larger
# pace than before after the breakpoint
# so, the breakpoint is crucial to dimorphism, but how much?
# looking at these graphics, you can see that, as a thought experiment, we could
# extrapolate the first segment untill it reaches the same y value as the 
# extremity of the second segment, and then look for the x value that
# corresponds to that y value
# this way, we'd be estimating how long the first segment would have to be
# to reach the same degree of dimorphism that the we see as the result of the
# breakpoint
# let's do that for A. schmitti!

# what's the maximum value of dimorphism that A. schmitti reaches?
maxd <- max(contrast$schmitti$diff)

# if we exponentiate it, we can see how many times the claw of the males is
# larger than the claw of the females
exp(maxd)

# so the maximum dimorphism that A. schmitti reaches is 1.44, which means
# that males have claws that are about 1.4 times larger than the females
# at what size does it happen?

md <- contrast$schmitti %>% 
  filter(diff == max(contrast$schmitti$diff)) %>% 
  select(CL) %>%
  unique() %>%
  as.numeric()

# let's exponentiate this value
exp(md)

# about 36 mm! that's quite big for an aeglid, but it makes sense:
# we found that dimorphism accumulates throughout ontogeny, so it reaches
# a high value when the animals are large

# now, we need to invert the equations we used before to find the x value
# that corresponds to that y, we'll denote the intercept by a and the
# slope by b, so b_m is the slope of the males and 
# a_f is the intercept of the females
# be y = (a_m + b_m*x) - (a_f + b_f*x)
# then y = x*(b_m-b_f) + (a_m-a_f), knowing y we can calculate x as
# x = (y-(a_m-a_f))/(b_m-b_f)
# so now we have to extract the values of the intercept and slope
# of males and females of that dimorphism value

r <- contrast$schmitti %>%
  filter(diff == max(contrast$schmitti$diff)) %>%
  select(data_row) %>%
  unique() %>%
  as.numeric()

# let's get the values of this row in the pred_males and pred_females
view(pred_females)
female_params <- pred_females$schmitti %>% 
     filter(data_row == r) %>%
     select(CL_1, int_1)

male_params <- pred_males$schmitti %>% 
  filter(data_row == r) %>%
  select(CL_1, int_1) %>%

# now, let's calculate the difference in slopes and intercepts

int_diff <- male_params$int_1-female_params$int_1
slope_diff <- male_params$CL_1-female_params$CL_1

# now we can calculate x! let's exponentiate it already so it can be
# readily interpretable

mean(exp((maxd-int_diff)/slope_diff))
quantile(exp((maxd-int_diff)/slope_diff))


################ THE EFFECT OF CHANGING BREAKPOINT POSITION ###################
# So, it is clear that the break is crucial for dimorphism to be generated
# we can then ask one last question: what is the effect of changing the size
# at which the breakpoint happens on dimorphism?
# this is important for the evolution of dimorphism, because if it is possible
# to change dimorphism by varying this parameter, then it becomes a possible
# mechanism to modulate dimorphism!
# To verify this, we will use simulations where we vary the size at which the
# breakpoints happen but conserve all the other parameters

# maximum size of each species
max_size <- map2_vec(log_data[[1]], log_data[[2]], function(m,f) {
  max(c(m$CL,f$CL))
})

# let's now generate random values of breakpoint size, the exact range of each
# species doesn't really matter now, but we'll set our random numbers between
# 0 and 5, this is because 0 is a null value of carapace and 5 is much larger
# than the largest value found in our sample (you can verify in max_size above)
# this way, we ensure that we're covering all the range of variation in our
# data and even beyond that

# we'll be drawing 1000 random numbers

cps <- runif(1000, min = 0, max = 5.0)

# let's get the parameters we need
# combining the posterior distributions of the chains of each species
slope_posterior_males <- map(male_seg, function(x) {
  df <- bind_rows(lapply(x$mcmc_post, as.data.frame))
  df <- df %>% mutate(Sex = "Male")
})

slope_posterior_males
slope_posterior_females <- map(female_linear, function(x) {
  df <- bind_rows(lapply(x$mcmc_post, as.data.frame))
  df <- df %>% mutate(Sex = "Female")})

mparams <- map2(slope_posterior_males, max_size, function(df, mx) {
  # keeping the columns we are interested in
  df %>%
    select(CL_1, CL_2, int_1, Sex)
  # adding a column of max size
  df$max_size <- mx
  
  df
})

fparams <- map2(slope_posterior_females, max_size, function(df, mx) {
  df %>%
    select(CL_1, int_1, Sex)
  
  df$max_size <- mx
  
  df
})

# because the segments of the males are joined, we need to calculate
# an intercept that joints them, which is pretty straightforward
# for the lines to be joined, they must be the same y at the breakpoint, so
# being a1 and b1 the intercept and the slope of the first segment and a2 and b2
# the intercept and slope of the second segment, being y = a1+b1x and y = a2+b2x
# then: a1 + b1x = a2 + b2x, at the same x  (the breakpoint) we isolate a2:
# a2 = a1 + b1x - b2x, thus a2 = a1+x(b1-b2)
# we'll make this each time for each value of breakpoint 


simulations <- map2(mparams, fparams, function(m,f) {
  
  sim <- map(cps, function(n) {
    # calculate the intercept for this cp value 
    m$int_2 <- m$int_2 <- m$int_1+(n*(m$CL_1-m$CL_2))
  
    # now, for each line of parameters, we'll calculate the claw length it will
    # produce at maximum size
    m$max_claw <- ifelse(max_size < n,
                            yes = (m$CL_1*m$max_size)+m$int_1,
                            no = (m$CL_2*m$max_size)+m$int_2)
    f$max_claw <- (f$CL_1*f$max_size)+f$int_1
  
    # now, we contrast these two
    contrast_sim <- m$max_claw-f$max_claw
  
    # now, to avoid exploding our memory, we'll summarise the value we found for
    # this simulated breakpoint size
    sim_dim <- tidybayes :: mean_qi(contrast_sim, .width = c(0.3, 0.6, 0.9))
    # let's record what was the value of cp used in this simulation
    sim_dim$cp <- n
  
    sim_dim
  }) %>%
    list_rbind()
  
  sim
  
})

# so now we can plot!

# the title of the graphics
full_names <- c(
  schmitti    = "Aegla schmitti",
  platensis   = "Aegla platensis",
  longirostri = "Aegla longirostri"
)

plot_sims <- imap(simulations, function(df, short_name) {
  
  # the title
  full_name <- full_names[[short_name]]
  
   p <- ggplot(df, aes(x = exp(cp), y = exp(y))) +
    theme_classic() +
    labs(title = full_name) +
    theme(
      text = element_text(size = 24),
      plot.title = element_text(face = "italic"),
      axis.title.x = element_blank(), 
      axis.title.y = element_blank()
    ) +
    coord_cartesian(xlim = c(0, 50), ylim = c(0, 12)) +
    scale_y_continuous(breaks = c(1, 4.0, 8.0, 12.0)) + 
     geom_ribbon(data = subset(df, .width == 0.9),
                 aes(ymin = exp(ymin), ymax = exp(ymax)),
                 fill = "gray85", alpha = 1.0) +
     geom_ribbon(data = subset(df, .width == 0.6),
                 aes(ymin = exp(ymin), ymax = exp(ymax)),
                 fill = "gray65", alpha = 2.25) +
     geom_ribbon(data = subset(df, .width == 0.3),
                 aes(ymin = exp(ymin), ymax = exp(ymax)),
                 fill = "gray45", alpha = 3.25) +
    geom_hline(yintercept = 1, linetype = "dotted", color = "black", 
               linewidth = 0.8) +
     geom_point(show.legend = FALSE)
   
   p
})

# now, we'll add a grey area to indicate the range of the data

plot_sims <- map2(plot_sims, log_data$males, function(j,k) {
  # calculate the range of each species
  r <- range(k$CL) 
  p <- j+ annotate("rect", 
                xmin = exp(r[2]), xmax = Inf, 
                ymin = -Inf, ymax = Inf, 
                fill = "grey", alpha = 0.5) +
    annotate("rect", 
             xmax = exp(r[1]), xmin = -Inf, 
             ymin = -Inf, ymax = Inf, 
             fill = "grey", alpha = 0.5)
  p
})

# lastly, a vertical line that shows the original breakpoint position
plot_sims <- map2(plot_sims, slope_posterior_males, function(j,k) {
  
  p <- j + geom_vline(xintercept = exp(mean(k$cp_1)), linetype = "dashed", 
                      linewidth = 1.0) 
 
  p
})

# let's take a look!
sim_dim_graphs <- arrangeGrob(
  plot_sims$schmitti, plot_sims$platensis, plot_sims$longirostri, 
  nrow = 1, ncol = 3,
  left = textGrob("Dimorphism at maximum \nobserved size (male/female)", 
  rot = 90,
  gp = gpar(fontsize = 24,
  fontfamily = "sans"),
  vjust = 0.5,
  hjust = 0.5),
  bottom = textGrob("Simulated size at onset of morphological maturity (mm)", 
  gp = gpar(fontsize = 24,
  fontfamily = "sans"),
  vjust = 0.5,
  hjust = 0.5))

grid.arrange(sim_dim_graphs)

# so, as you can see, changing the size at which the breakpoint takes place
# has a deep effect on dimorphism

#### finally, it's over, but I still have a last message to you: 
#### reject monkey, evolve into crab ####
