
# Package loading ---------------------------------------------------------

library(tidyverse)
library(gtsummary)
library(ggcorrplot)
library(psych) #For tetrachoric correlations

# Read in data ------------------------------------------------------------
  #For Sarah
setwd("C:/Users/sarah/OneDrive - McGill University/Bayesian With Lowe/Data")
  
  #For Sammy
#Sammy put your file path to One Drive here

peru_2000 <- readRDS("Peru/PE2000DHS_clean.rds")
peru_2007 <- readRDS("Peru/PE2007DHS_clean.rds")
peru_2009 <- readRDS("Peru/PE2009DHS_clean.rds")
#peru_2010 <- readRDS("Peru/PE2010DHS_clean.rds")
peru_2011 <- readRDS("Peru/PE2011DHS_clean.rds")
peru_2012 <- readRDS("Peru/PE2012DHS_clean.rds")


moz_2003 <- readRDS("Mozambique/MZ2003DHS_clean.rds")
moz_2005 <- readRDS("Mozambique/MZ2009AIS_clean.rds")
moz_2010 <- readRDS("Mozambique/MZ2011DHS_clean.rds")
moz_2015 <- readRDS("Mozambique/MZ2015AIS_clean.rds")

keep_vars <- c("surveyID", "age", "sex", "residenceType", "education",
               "sex", "wealth", "careForFamilyHIVAIDS_binary", 
               "teacherHIVAIDS_any_binary", "vendorHIVAIDS_binary",
               "keepSecretFamilyHIVAIDS_binary", "surveyWgt_ind")

vars <- c("family_care", "teacher", "vendor", "family_secret")


# Clean and collate data for each country ---------------------------------


# Peru --------------------------------------------------------------------

peru_list <- mget(ls(pattern = "^peru_\\d{4}$"))

peru <- peru_list %>%
  map(~ .x %>%
        filter(heardHIVAIDS == "yes") %>%
        select(any_of(keep_vars))) %>%
  bind_rows(.id = "dataset") %>% 
  mutate(country = "Peru",
         year = stringr::word(dataset, -1, sep = "_"),
         family_care = careForFamilyHIVAIDS_binary,
         teacher = teacherHIVAIDS_any_binary,
         work = workHIVAIDS_binary,
         any = ifelse(family_care == 1 | work == 1 | teacher == 1, 1, 0),
         all = ifelse(family_care == 1 & work == 1 & teacher == 1, 1, 0)) %>% 
  dplyr::select(country, year, age, sex, residenceType, education,
                family_care, teacher, work, any, all, surveyWgt_ind)

saveRDS(peru, file = "peru.rds")


# Mozambique ----------------------------------------------------------------

moz_list <- mget(ls(pattern = "^moz_\\d{4}$"))

mozambique <- moz_list %>%
  map(~ .x %>%
        filter(heardHIVAIDS == "yes") %>%
        select(any_of(keep_vars))) %>%
  bind_rows(.id = "dataset") %>% 
  mutate(country = "Mozambique",
         year = stringr::word(dataset, -1, sep = "_"),
         family_care = careForFamilyHIVAIDS_binary,
         family_secret = 1 - keepSecretFamilyHIVAIDS_binary,
         teacher = teacherHIVAIDS_any_binary,
         vendor = vendorHIVAIDS_binary,
         any = ifelse(family_care == 1 | vendor == 1 | teacher == 1 | family_secret == 1, 1, 0),
         all = ifelse(family_care == 1 & vendor == 1 & teacher == 1 & family_secret == 1, 1, 0)) %>% 
  dplyr::select(country, year, age, sex, residenceType, education,
                family_care, family_secret, teacher, vendor, any, all, surveyWgt_ind)

saveRDS(mozambique, file = "mozambique.rds")

# Combine countries -------------------------------------------------------

miss_by_survey <- mozambique %>%
  group_by(year) %>%
  summarise(n = n(),
            across(all_of(vars), ~ round(mean(is.na(.x)) * 100, 1)),
            .groups = "drop")

# EDA -------------------------------------------------------------

prev <- mozambique %>%
  pivot_longer(all_of(vars), names_to = "question", values_to = "response") %>%
  filter(!is.na(response)) %>%
  group_by(question, year) %>%
  summarise(n = n(),
            n_yes = sum(response),
            .groups = "drop") %>%
  mutate(prev  = n_yes / n,
         se    = sqrt(prev * (1 - prev) / n),
         lower = pmax(0, prev - 1.96 * se),
         upper = pmin(1, prev + 1.96 * se),
         across(c(prev, lower, upper), ~ round(.x * 100, 1)))

prev %>% 
  filter(question %in% vars) %>% 
  ggplot(aes(x = year, y = prev, colour = question, group = question)) +
  geom_point(size = 2) +
  geom_line(linewidth = 1) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15) +
  labs(title = "Prevelance of stigmatizing attitudes in Mozambique, by year",
       x = "Year",
       y = "Prevelance of stigma (%)") +
  scale_colour_manual(
    name   = "Question",
    values = c(family_care = "#0072B2", teacher = "#E69F00",
               vendor = "#009E73", family_secret = "#8A3333"),
    labels = c(family_care = "Would not care for relative",
               family_secret = "Would want status kept secret",
               teacher = "Teacher should not teach",
               vendor = "Vendor should not sell")
  ) +
  theme(legend.position = "bottom")


# Correlations ------------------------------------------------------------
corr_matrix <- cor(mozambique %>% select(all_of(vars)),
                   use = "pairwise.complete.obs")

tetra_corr <- psych::tetrachoric(mozambique %>% select(all_of(vars)))$rho

ggcorrplot(tetra_corr, lab = TRUE)

ggcorrplot(corr_matrix)
