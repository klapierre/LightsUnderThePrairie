################################################################################
##  tinyNplots.R: Analysis of soil N data from tiny N addition at Konza
##
##  Author: Kimberly Komatsu
##  Date created: December 11, 2026
################################################################################

library(tidyverse)

setwd('C:\\Users\\kjkomatsu\\OneDrive - UNCG\\grants\\NSF_2027\\FY27_NSF_PopComm_lights under the prairie')

###bar graph summary statistics function
#barGraphStats(data=, variable="", byFactorNames=c(""))

barGraphStats <- function(data, variable, byFactorNames) {
  count <- length(byFactorNames)
  N <- aggregate(data[[variable]], data[byFactorNames], FUN=length)
  names(N)[1:count] <- byFactorNames
  names(N) <- sub("^x$", "N", names(N))
  mean <- aggregate(data[[variable]], data[byFactorNames], FUN=mean)
  names(mean)[1:count] <- byFactorNames
  names(mean) <- sub("^x$", "mean", names(mean))
  sd <- aggregate(data[[variable]], data[byFactorNames], FUN=sd)
  names(sd)[1:count] <- byFactorNames
  names(sd) <- sub("^x$", "sd", names(sd))
  preSummaryStats <- merge(N, mean, by=byFactorNames)
  finalSummaryStats <- merge(preSummaryStats, sd, by=byFactorNames)
  finalSummaryStats$se <- finalSummaryStats$sd / sqrt(finalSummaryStats$N)
  return(finalSummaryStats)
}  

theme_set(theme_bw())
theme_update(axis.title.x=element_text(size=20, vjust=-0.35, margin=margin(t=15)), axis.text.x=element_text(size=16),
             axis.title.y=element_text(size=20, angle=90, vjust=0.5, margin=margin(r=15)), axis.text.y=element_text(size=16),
             plot.title = element_text(size=24, vjust=2),
             panel.grid.major=element_blank(), panel.grid.minor=element_blank(),
             legend.title=element_blank(), legend.text=element_text(size=20))



# Data import and cleaning

nData <- read.csv('TinyN_final.csv') %>% 
  select(row_number, treatment, distance_cm, sample_id, ammonia_ppm, nitrate_ppm, notes) %>% 
  mutate(distance_cm=as.integer(distance_cm),
         row_number=as.integer(row_number)) %>% 
  filter(!is.na(ammonia_ppm), !is.na(nitrate_ppm)) %>% 
  #fixing some of the mislabeled plots below
  #(retains the sample ID in case these decisions need to be reverted)
  mutate(distance_cm=ifelse(sample_id=='row_2_urea_0cm', 5,
                     ifelse(sample_id=='row_4_amm_0cm_2', 10,
                            distance_cm)),
         row_number=ifelse(sample_id=='row_13_urea_5cm_2', 15,
                    ifelse(sample_id=='row_2_amm_15cm_2', 12,  
                    ifelse(sample_id=='row_7_urea_10cm_2', 1,
                    ifelse(sample_id=='row_13_amm_0cm_2', 15,
                    ifelse(sample_id=='row_13_amm_5cm_2', 15,
                    ifelse(sample_id=='row_13_con_0cm_2', 15,       
                    row_number))))))) %>% 
  filter(sample_id!='row_12_con_10cm_2') %>% 
  mutate(sample_period=ifelse(row_number < 6, 'June',
                       ifelse(row_number > 10, 'August',
                              'July')),
         sample_period=fct_relevel(sample_period, "June", "July", "August")) %>% 
  pivot_longer(ammonia_ppm:nitrate_ppm, names_to='N_form', values_to='ppm')

nResponseRatios <- nData %>% 
  select(-sample_id, -notes) %>% 
  pivot_wider(names_from=treatment, values_from=ppm) %>% 
  mutate(ammonium_nitrate=100*((amm-con)/con),
         urea_trt=100*((urea-con)/con)) %>% 
  select(-amm, -con, -urea) %>% 
  pivot_longer(ammonium_nitrate:urea_trt, names_to='treatment', values_to='Percent_Difference') %>% 
  mutate(treatment=recode(treatment, 'urea_trt'='urea'))

# Graphs

ggplot(data=barGraphStats(data=subset(nData, ppm<18), variable="ppm", byFactorNames=c("treatment", "distance_cm", "sample_period", "N_form")), aes(x=distance_cm, y=mean, color=sample_period)) +
  geom_point(size=3) +
  geom_line() +
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=0.2) +
  facet_grid(treatment~N_form, #scales='free',
             labeller=labeller(treatment=c('amm'='+ Ammonium Nitrate',
                                           'con'='Control',
                                           'urea'='+ Urea'),
                               N_form=c('ammonia_ppm'='Ammonia (ppm)',
                                        'nitrate_ppm'='Nitrate (ppm)')))

ggplot(data=barGraphStats(data=subset(nData, ppm<18), variable="ppm", byFactorNames=c("treatment", "distance_cm", "sample_period", "N_form")), aes(x=distance_cm, y=mean, color=treatment)) +
  geom_point(size=3) +
  geom_line() +
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=0.2) +
  facet_grid(sample_period~N_form, #scales='free',
             labeller=labeller(#treatment=c('amm'='+ Ammonium Nitrate',
                                           #'con'='Control',
                                           #'urea'='+ Urea'),
                               N_form=c('ammonia_ppm'='Ammonia (ppm)',
                                        'nitrate_ppm'='Nitrate (ppm)')))

ggplot(data=barGraphStats(data=subset(nResponseRatios, Percent_Difference<1000), variable="Percent_Difference", byFactorNames=c("treatment", "distance_cm", "sample_period", "N_form")), aes(x=distance_cm, y=mean, color=treatment)) +
  geom_point(size=3) +
  geom_line() +
  ylab('Percent Difference') +
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=0.2) +
  geom_hline(yintercept=0) +
  facet_grid(sample_period~N_form, #scales='free',
             labeller=labeller(N_form=c('ammonia_ppm'='Ammonia (ppm)',
                                        'nitrate_ppm'='Nitrate (ppm)')))

ggplot(data=barGraphStats(data=subset(nResponseRatios, Percent_Difference<1000), variable="Percent_Difference", byFactorNames=c("treatment", "distance_cm", "sample_period", "N_form")), aes(x=distance_cm, y=mean, color=sample_period)) +
  geom_point(size=3) +
  geom_line() +
  ylab('% Difference from Control') + xlab('Distance (cm)') +
  geom_errorbar(aes(ymin=mean-se, ymax=mean+se), width=0.2) +
  geom_hline(yintercept=0) +
  facet_grid(treatment~N_form, scales='free',
             labeller=labeller(N_form=c('ammonia_ppm'='Ammonia (ppm)',
                                        'nitrate_ppm'='Nitrate (ppm)'),
                               treatment=c('ammonium_nitrate'='+ Ammonium Nitrate',
                                           'urea'='+ Urea')))
