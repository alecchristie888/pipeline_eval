# Conservation Evidence AI project ####
#
# Evaluating the pipeline
#
# Recreating Lepidoptera synopsis ####

# Load packages ####
library(dplyr)
library(fuzzyjoin)
library(knitr)
library(purrr)
library(stringr)
library(tidyr)
library(tidyverse)
library(tidygeocoder)
library(jsonlite)
library(stringdist)
library(viridis)
library(DHARMa)
library(MuMIn)
library(boot)
library(emmeans)

# define functions ####

# clean_text function - this removes punctuation and converts to lower case
clean_text <- function(x) {
  x %>%
    str_to_lower() %>% # change all to lower case
    str_replace_all("[[:punct:]]", "") %>% # remove punctuation
    str_replace_all("[<>]", "") # remove < and >
}

# function for extracting location information from the pipeline output
process_row_location <- function(raw_json, paper_id) {
  # Convert single quotes to double quotes to make it valid JSON
  json_string <- str_replace_all(raw_json, "'", "\"")
  
  # Try to parse the JSON, return NULL if there is an error
  parsed <- tryCatch({
    fromJSON(json_string)
  }, error = function(e) {
    # Return NULL if parsing fails (incomplete JSON)
    return("PARSING_FAILED")
  })
  
  # If parsing fails, return an empty tibble
  if (identical(parsed, "PARSING_FAILED") || is.null(parsed$location)) {
    return(tibble(paper_id = paper_id, country = "PARSING_FAILED", region = raw_json))
  }
  
  # Turn the list of locations into a tibble and split into country/region
  tibble(location = parsed$location) %>%
    mutate(location = as.character(location)) %>%  # Ensure it's a character column
    separate(location, into = c("country", "region"), sep = ", ", fill = "right") %>%
    mutate(paper_id = paper_id)
}

# function for extracting habitat information from the pipeline output
process_row_habitat <- function(raw_json, paper_id) {
  # Convert single quotes to double quotes to make it valid JSON
  json_string <- str_replace_all(raw_json, "'", "\"")
  
  # Try to parse the JSON, return NULL if there is an error
  parsed <- tryCatch({
    fromJSON(json_string)
  }, error = function(e) {
    # Return NULL if parsing fails (incomplete JSON)
    return("PARSING_FAILED")
  })
  
  # If parsing fails, return an empty tibble
  if (identical(parsed, "PARSING_FAILED") || is.null(parsed$habitats)) {
    return(tibble(paper_id = paper_id, Hab_1 = "PARSING_FAILED", Hab_2 = raw_json))
  }
  
  # Turn the list of locations into a tibble and split into country/region
  tibble(habitats = parsed$habitats) %>%
    mutate(habitats = as.character(habitats)) %>%  # Ensure it's a character column
    separate(habitats, into = c("Hab_1", "Hab_2"), sep = ":", fill = "right") %>%
    mutate(paper_id = paper_id)
}

# Read in data sets ####
# CE database download
ful.db<- read.csv("Data/ce-studies-02-12-2024_PipeEval_02-05-2025.csv", header = T)

# All papers ingested into pipeline and ranked
ranked<- read.csv("Data/All_papers_ranked_by_pipeline.csv")

#Pipeline outputs - papers that were ranked highly enough to be evaluated by the full pipeline
#original run using Deepseek/llama
pipeline<- read.csv("Data/pipline_data_extractions.csv", header = T)

# 1. Evaluating pipeline recall ####
#
# 1a. fuzzy joins ####
# Join the full list of ranked papers to the papers that appear in the synopsis
# paper titles are not exact matches, so need to fuzzy join

#clean ranked titles
ranked_unique <- ranked %>%
  select(Title) %>% # keep only the title
  mutate(Title=clean_text(Title)) %>% 
  distinct() # remove duplicates

#clean synopsis titles
synopsis<- ful.db %>% 
  filter(Synopsis=="Butterfly and Moth Conservation", !is.na(Summary)) %>% # Return only lepidoptera papers
  select(ID, Title) %>% # keep ID and title columns
  mutate(In.synopsis = "Y") %>% # add a column denoting that it is in the synopsis
  mutate(Title=clean_text(Title)) %>% # apply the clean text function to the title
  distinct(Title, .keep_all = TRUE) # remove duplicates

#carry out the fuzzy join of full list of ranked titles on to synopsis titles, keeping only synopsis titles 
ranked_syn <- synopsis %>% 
  stringdist_left_join(ranked_unique, by='Title', method = "jw", max_dist = 0.18) %>% # max_dist of 0.18 was a good balance between finding matches and not returning too many spurious matches
  mutate(dist = stringdist(Title.x, Title.y, method = "jw")) # return the actual distance between the two stings. I plan to later return only the smallest

# keep only the best matches
ranked_syn_best<- ranked_syn %>%
  group_by(Title.x) %>% # group by the synopsis title
  filter(dist == min(dist)) %>% # keep only the best match
  ungroup() # ungroup

# I undertook manual checks of best matches where distance was >0 (i.e. not a perfect match)
# I found two cases where a title from the synopsis matched to an incorrect title in the full list:
# ID = 11843
# ranking title = landscapescale effects of singleand multiple small wind turbines on bat activity
# synopsis title = landscapescale effects of land use intensity on birds and butterflies
#
# ID = 7303
# ranking title = assessing the importance of net colour as a seabird bycatch mitigation measure in gillnet fishing
# synopsis title = assessing the importance of spatial location of agri environment options within the landscape to butterflies

# manually drop these rows and move on as these synopsis papers did not appear in the ranked set
ranked_syn_best_final<- ranked_syn_best %>% 
  filter(!(ID %in% c(11843, 7303)))

# I now have the full list of papers from the synopsis that were included in the full ranking
length(unique(ranked_syn_best_final$Title.x))
# 167 - 167 papers from the synopsis were in the full list of ranked papers
#write.csv(ranked_syn_best_final, "Outputs/synopsis_papers_in_ranking.csv", row.names = F)

# 1b. Now join the pipeline papers (i.e. those that made it through ranking stage) to ranked_syn_best_final
# I need to carry out a full join here in order to return the false positives (i.e. papers included by the pipeline that were not in the synopsis)

#clean pipeline titles
pipe_title_ID <- pipeline %>% 
  select(paper_id, paper_title, Inclusion.criteria, Inclusion.criteria.votes, Full.text.re.examine, Full.text.re.examine.votes) %>%
  mutate(paper_title=clean_text(paper_title),
         included=if_else(Full.text.re.examine == 'error' | Full.text.re.examine == 'TRUE', 'Y', 'N')) %>% # create column denoting if included by the pipeline. where errors were returned for full text examination, assume this was an inclusion
  distinct()  # remove duplicates

# Join pipeline titles to ranked_syn_best_final - join them to synopsis titles (Title.x)
# carry out a full join so that I keep all the papers from the pipeline that are not in he synopsis
ranked_syn_pipe <- ranked_syn_best_final %>%
  stringdist_full_join(pipe_title_ID, by = c("Title.x" = "paper_title"), method = "jw", max_dist = 0.18) %>% # join the two data sets
  mutate(In.pipeline = ifelse(is.na(paper_id), "N", "Y"), # add a column to denote whether the paper was in the pipeline - papers in the synopsis but not in the pipeline will return "N" i.e. those that didnt make it through the ranking
         In.synopsis = ifelse(is.na(In.synopsis), "N", "Y"), # modify the In.synopsis column such that NA values (for papers in pipeline that are not in synopsis) are replaced with "N"
         Title.x =  ifelse(is.na(Title.x), paper_title, Title.x)) %>%  # replace NA values in the synopsis title with the pipeline title
  mutate(dist2 = stringdist(Title.x, paper_title, method = "jw")) # return the actual distance between the two stings so. I plan to later return only the smallest. Note that Title.x with be an exact match for paper_title for all papers that did not appear in the synopsis

# keep only the best title matches
ranked_syn_pipe_best <- ranked_syn_pipe %>%
  group_by(Title.x) %>% # group by the synopsis title
  filter(dist2 == min(dist2)) %>% # keep only the best match
  ungroup() # ungroup
# Manual checking of titles where dist2 > 0 revealed all were correct matches

# 1b. Ranking performance ####
# Check if any papers from the synopsis did not make it through the ranking stage
nrow(ranked_syn_pipe_best[which(ranked_syn_pipe_best$In.synopsis=='Y'),])
# 167 papers from the synopsis were in the full list of ranked papers

#check if the same result when including pipeline titles - i.e. did all synopsis papers make it through the ranking stage?
nrow(ranked_syn_pipe_best[which(ranked_syn_pipe_best$In.synopsis=='Y' & ranked_syn_pipe_best$In.pipeline=='Y'),])
#167

#check again that no paper in the synopsis did not appear in the pipeline
nrow(ranked_syn_pipe_best[which(ranked_syn_pipe_best$In.synopsis=='Y' & ranked_syn_pipe_best$In.pipeline=='N'),])
# 0 - this has been confirmed that all papers made it through the ranking stage

# 1c. Pipeline recall ####
# What proportion of available papers from the synopsis did the pipeline include
#
# *** First check how many papers from the synopsis returned an error during full text examination ***
nrow(ranked_syn_pipe_best[which(ranked_syn_pipe_best$In.synopsis=='Y' & ranked_syn_pipe_best$Full.text.re.examine=='error'),])

#Now remove those errors from the data set
ranked_syn_pipe_best_NE<- ranked_syn_pipe_best %>% 
  filter(Full.text.re.examine != 'error') # remove rows where the pipeline returned an error for full text examination

nrow(ranked_syn_pipe_best_NE[which(ranked_syn_pipe_best_NE$In.synopsis=='Y' & ranked_syn_pipe_best_NE$included=='N'),])
# 6 papers were rejected by the pipeline that were in the synopsis

ranked_syn_pipe_best_NE[which(ranked_syn_pipe_best_NE$In.synopsis=='Y' & ranked_syn_pipe_best_NE$included=='N'),c("paper_id", "paper_title")]
#    paper_id                                                                                                                           paper_title
#       549 consequences of the arms race between maculinea teleius social parasite and myrmica host ants for myrmecophilous butterfly conservation
#      1193                               the effects on terrestrial invertebrates of reducing pesticide inputs in arable crop edges a metaanalysis
#      1668                                          wetland creation in agricultural landscapes biodiversity benefits on local and regional scales
#      2694                                                                                 delayed population explosion of an introduced butterfly
#      4380                                                                contest competition among maculinea rebeli butterfly larvae in ant nests
#     11988                    larvae of muculinea rebeli a largeblue butterfly and their myvmicu host ants wild adoption and behaviour in antnests

#write.csv(ranked_syn_pipe_best_NE[which(ranked_syn_pipe_best_NE$In.synopsis=='Y' & ranked_syn_pipe_best_NE$included=='N'),c("paper_id", "paper_title")], "Outputs/pipeline_false_negatives.csv", row.names = F)

#create csv for potential false positives for manual checking
#write.csv(ranked_syn_pipe_best_NE[which(ranked_syn_pipe_best_NE$In.synopsis=='N' & ranked_syn_pipe_best_NE$included=='Y'),], "Outputs/Potential_FPs_Output.csv", row.names = F)


#Manual inspection reveals that paper_id 1193 is a meta-analysis so was correctly excluded by the pipeline
#
#Calculate recall
Syn.total<- nrow(ranked_syn_pipe_best_NE[which(ranked_syn_pipe_best_NE$In.synopsis=='Y' &
                                                 ranked_syn_pipe_best_NE$paper_id != 1193),])
# 155
Pipe.total<- nrow(ranked_syn_pipe_best_NE[which(ranked_syn_pipe_best_NE$In.synopsis=='Y' & ranked_syn_pipe_best_NE$included=='Y' &
                                                  ranked_syn_pipe_best_NE$paper_id != 1193),])
# 150

Pipe.total/Syn.total
# recall of 0.9677419

# 1d. Pipeline precision ####
# What proportion of the papers considered relevant by the pipeline were in fact relevant
# We manually screened the full text for a subset of the papers included by the pipeline that were not in the synopsis i.e. potential false positives
# Read in list of papers that were manually checked
PFP_all<- read.csv("Data/Potential_FPs_Data.csv", header = T)

PFP<- PFP_all[!is.na(PFP_all$Author_include),] # remove rows where the Include column is NA


tot.included<- sum(PFP$Author_include == "Y") # total number of papers included
tot.checked<- length(PFP$Author_include) # total number of papers checked

#calculate proportion of potential false positives that could actually be included
include.rate<- tot.included/tot.checked # proportion of papers included

#Count the number of potential false positives
PFP.count<- sum(ranked_syn_pipe_best_NE$In.synopsis=='N' & ranked_syn_pipe_best_NE$included=='Y')
#Use the include rate we have calculated to estimate the number of actual false positives
Actual.FP<-  PFP.count - round(include.rate*PFP.count, digits = 0)
#similarly, calculate the number of actual positives i.e. total number in the synopsis PLUS the count of actual positives that were not inlcuded in the synopsis
Actual.pos<- Pipe.total + round(include.rate*PFP.count, digits = 0)

#Naive precision, where we assume everyone not in the synopsis is a false positive
Pipe.total/(Pipe.total+PFP.count)
# 0.1046755
#Recalculating precision using our actual positives and actual false positives
Actual.pos/(Actual.pos+Actual.FP)
# 0.2840195


###########################################################################################
# 1e. Evaluating the voting system for inclusion####
# Here I explore the relationship between the number of positive votes for a paper and whether that turned out to be a true or false positive

# Select columns of interest, and filter to include only rows for studies in the synopsis
True_Plus_PFP<- ranked_syn_pipe_best_NE %>% 
  filter(In.synopsis=='Y', paper_id != 1193) %>% 
  select(paper_id, In.synopsis, Inclusion.criteria, Inclusion.criteria.votes, Full.text.re.examine, Full.text.re.examine.votes, included)

# Do the same for the false positives data set
PFP2merge<- PFP %>% 
  select(paper_id, included, Inclusion.criteria, Inclusion.criteria.votes, Full.text.re.examine, Full.text.re.examine.votes, Author_include) %>% 
  mutate(Full.text.re.examine = as.character(Full.text.re.examine))


# Join on the manually checked potential false positives
# Carry out a full join to return both rows for papers in the synopsis and rows for potential false positives
True_Plus_PFP<- True_Plus_PFP %>% 
  full_join(PFP2merge, by=c("paper_id", "included", "Inclusion.criteria","Inclusion.criteria.votes","Full.text.re.examine","Full.text.re.examine.votes")) %>% 
  mutate(In.synopsis = ifelse(is.na(In.synopsis), Author_include, In.synopsis)) %>% # update the In.synopsis column to reflect our manual checks held in the "Actual.include" column
  mutate(FP = ifelse(In.synopsis == "N" & included == "Y", 1, 0), # determine which are false positives
         TP = ifelse(In.synopsis == "Y" & included == "Y", 1, 0)) %>% # determine which are true positives
  mutate(Full.text.votes.fac = as.factor(Full.text.re.examine.votes), # create variables for later analysis
         Inclusion.votes.fac = as.factor(Inclusion.criteria.votes),
         sqrt_ID = sqrt(paper_id)) %>% 
  filter(Inclusion.criteria == TRUE) # return only papers that the pipeline included

#############################################
# Fitting models ####
# Models relating number of votes to false/true positives
# 
# Create some fake data for plotting purposes later

fake_data <- data.frame(
  votes = rep(as.factor(c(3, 4, 5)),2),
  stage = rep(c("Title & abstract", "Full text"), each=3)
)

# Inclusion votes model ####
# Papers assessed at the title and abstract stage
inc.vote.mod<- glm(FP ~ Inclusion.votes.fac , data = True_Plus_PFP, family = "binomial")

check_inc_mod <- simulateResiduals(fittedModel = inc.vote.mod, plot = F)
plot(check_inc_mod) # model fit looks good
summary(inc.vote.mod)

# emmeans to assess significance of different levels
inc.emm<- emmeans(inc.vote.mod, ~ Inclusion.votes.fac)
pairs(inc.emm)


# Full text votes model ####
# Papers assessed at the full text stage
full.vote.mod<- glm(FP ~ Full.text.votes.fac , data = True_Plus_PFP, family = "binomial")

check_full_mod <- simulateResiduals(fittedModel = full.vote.mod, plot = F)
plot(check_full_mod) # model fit looks good
summary(full.vote.mod)

# emmeans to assess significance of different levels
full.emm<- emmeans(full.vote.mod, ~ Full.text.votes.fac)
pairs(full.emm)

# Model predictions for Title and abstract stage
inc_df<- data.frame (Inclusion.votes.fac = as.factor(c(3, 4, 5)))

inc_predicted_prob <- predict(inc.vote.mod, newdata = inc_df, type = "response")
inc_predicted_prob_link <- predict(inc.vote.mod, newdata = inc_df, type = "link")
inc_se<- predict(inc.vote.mod, newdata = inc_df, type = "link", se.fit = TRUE)$se.fit
inc_lower <- inv.logit(inc_predicted_prob_link - 1.96 * inc_se)
inc_upper <- inv.logit(inc_predicted_prob_link + 1.96 * inc_se)

# Model predictions for Full text stage
full_df<- data.frame (Full.text.votes.fac = as.factor(c(3, 4, 5)))

full_predicted_prob <- predict(full.vote.mod, newdata = full_df, type = "response")
full_predicted_prob_link <- predict(full.vote.mod, newdata = full_df, type = "link")
full_se<- predict(full.vote.mod, newdata = full_df, type = "link", se.fit = TRUE)$se.fit
full_lower <- inv.logit(full_predicted_prob_link - 1.96 * full_se)
full_upper <- inv.logit(full_predicted_prob_link + 1.96 * full_se)

# Combine all model predictions into a single data frame for plotting
fake_data$predicted_prob <- c(inc_predicted_prob, full_predicted_prob)
fake_data$lower <- c(inc_lower, full_lower)
fake_data$upper <- c(inc_upper, full_upper)

ggplot(fake_data, aes(x = votes, y = predicted_prob, colour=stage)) +
  geom_point(size=3, position = position_dodge(width=0.3)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.1, position = position_dodge(width=0.3)) +
  scale_colour_viridis(discrete = TRUE, option = "D", begin = 0.2, end = 0.8, name = "Stage")+
  labs(x = "Number of inclusions",
       y = "False positive rate") +
  ylim(0, 1) +
  theme_minimal()


##############################################################################################################
##############################################################################################################

# 2. Evaluating data extraction ####
#
# First I take a subset of the ranked_syn_pipe_best data frame where I matched the synopsis titles with the pipeline titles
# I will create a new variable unified_ID, which will allow for easier joins in later stages of data processing

title_matches<- ranked_syn_pipe_best %>% 
  select(ID, Title.x, In.synopsis, paper_id, included) %>% 
  filter(In.synopsis == 'Y', included =='Y') %>% 
  mutate(unified_ID = row_number())

#
# 2a Stduy designs ####
# 2ai. True study designs ####
# Extract study design components from summary paragraphs

lepidop<- ful.db %>% 
  filter(Synopsis=="Butterfly and Moth Conservation", !is.na(Summary)) %>% # Return only lepidoptera papers
  mutate(d.rand=str_extract(Summary, "randomi.ed"), prior.rand=word(Summary, 1, sep="randomi.ed"),l.prior.rand=str_length(word(Summary, 1, sep="randomi.ed")),
         d.rep=str_extract(Summary, "replicated"), prior.rep=word(Summary, 1, sep="replicated"),l.prior.rep=str_length(word(Summary, 1, sep="replicated")),
         d.cont=str_extract(Summary, "controlled"), prior.cont=word(Summary, 1, sep="controlled"),l.prior.cont=str_length(word(Summary, 1, sep="controlled")),
         d.baf=str_extract(Summary, "before.and.after"), prior.baf=word(Summary, 1, sep="before.and.after"),l.prior.baf=str_length(word(Summary, 1, sep="before.and.after")),
         d.pair=str_extract(Summary, "paired"), prior.pair=word(Summary, 1, sep="paired"),l.prior.pair=str_length(word(Summary, 1, sep="paired")),
         d.site.com=str_extract(Summary, "site.comparison"), prior.site.com=word(Summary, 1, sep="site.comparison"),l.prior.site.com=str_length(word(Summary, 1, sep="site.comparison")))

#define a threshold, beyond which we assume the word is not being used to describe the study design
lim=150

#ifelse statement to return 1/0 for whether the study design was used in the paper
#
lepidop$randomized<- ifelse(is.na(lepidop$d.rand)==F & lepidop$l.prior.rand<lim, 1,0)
lepidop$replicated<- ifelse(is.na(lepidop$d.rep)==F & lepidop$l.prior.rep<lim, 1,0)
lepidop$controlled<- ifelse(is.na(lepidop$d.cont)==F & lepidop$l.prior.cont<lim, 1,0)
lepidop$before_and_after<- ifelse(is.na(lepidop$d.baf)==F & lepidop$l.prior.baf<lim, 1,0)
lepidop$paired<- ifelse(is.na(lepidop$d.pair)==F & lepidop$l.prior.pair<lim, 1,0)
lepidop$site_comparison<- ifelse(is.na(lepidop$d.site.com)==F & lepidop$l.prior.site.com<lim, 1,0)

#if a summary contains none of those design elements it should be denoted as a "study"
lepidop<- lepidop %>% 
  mutate(study=if_else(rowSums(across(c(randomized,replicated,controlled,before_and_after,paired,site_comparison))) == 0, 1, 0))


#collapse to the level of the study by taking the maximum for each study design component
lepidop.studs<- lepidop %>% 
  group_by(ID, Title) %>% 
  summarise(randomized=max(randomized),
            replicated=max(replicated),
            controlled=max(controlled),
            before_and_after=max(before_and_after),
            paired=max(paired),
            site_comparison=max(site_comparison),
            study=max(study)) %>% 
  ungroup() %>% 
  mutate(full_design = paste(randomized, replicated, controlled, before_and_after, paired, site_comparison, study, sep = "_"))

#pivot to long form, with a single column for design
#Do this separately for study design components and the full design
#First for separate study design components
lepidop.studs.long<- lepidop.studs %>% 
  pivot_longer(cols = c(randomized,replicated,controlled,before_and_after,paired,site_comparison,study),
               names_to = "design", 
               values_to = "truth") %>% 
  select(ID, Title, design, truth)

#Now for the full design
lepidop.full.long<- lepidop.studs %>% 
  pivot_longer(cols = c(full_design),
               names_to = "design", 
               values_to = "truth") %>% 
  select(ID, Title, design, truth)

# 2aii. Predicted study designs ####
# Extract study designs from pipeline predictions

#split the study design column to return everything after "{'studyTypes':"
pipeline$design_parts<- str_split_fixed(pipeline$Study.design, ":", 2)[,2]

#look for study design strings and return 1|0 depending on whether the string is found
pipeline_designs<- pipeline %>%
  filter(Full.text.re.examine=="TRUE") %>% # filter to only those papers that were included at full text stage
  mutate(randomized=ifelse(str_detect(design_parts, "randomized")==T, 1,0),
         replicated=ifelse(str_detect(design_parts, "replicated")==T, 1,0),
         controlled=ifelse(str_detect(design_parts, "controlled")==T, 1,0),
         before_and_after=ifelse(str_detect(design_parts, "before_and_after")==T, 1,0),
         paired=ifelse(str_detect(design_parts, "paired")==T, 1,0),
         site_comparison=ifelse(str_detect(design_parts, "site_comparison")==T, 1,0),
         study=ifelse(str_detect(design_parts,"study")==T, 1,0)) %>% 
  select(paper_id, paper_title, Full.text.re.examine, randomized, replicated, controlled, before_and_after, paired, site_comparison, study) %>% 
  mutate(full_design = paste(randomized, replicated, controlled, before_and_after, paired, site_comparison, study, sep = "_"))

#pivot to long form
#Separate study design components
pipeline_designs_long<- pipeline_designs %>% 
  pivot_longer(cols = c(randomized,replicated,controlled,before_and_after,paired,site_comparison,study),
               names_to = "design", 
               values_to = "predicted") %>% 
  select(paper_id, design, predicted)

#Full design
pipeline_full_long<- pipeline_designs %>% 
  pivot_longer(cols = c(full_design),
               names_to = "design", 
               values_to = "predicted") %>% 
  select(paper_id, design, predicted)

# 2aiii. Merge the two dataframes together####
#
# First, join the unified ID on to each
lepidop.studs.long <- lepidop.studs.long %>%
  left_join(title_matches %>% select(ID, unified_ID)) %>% 
  filter(!is.na(unified_ID))

lepidop.full.long <- lepidop.full.long %>%
  left_join(title_matches %>% select(ID, unified_ID)) %>% 
  filter(!is.na(unified_ID))

pipeline_designs_long <- pipeline_designs_long %>%
  left_join(title_matches %>% select(paper_id, unified_ID)) %>% 
  filter(!is.na(unified_ID))

pipeline_full_long <- pipeline_full_long %>%
  left_join(title_matches %>% select(paper_id, unified_ID)) %>% 
  filter(!is.na(unified_ID))

final_match_designs <- left_join(lepidop.studs.long, pipeline_designs_long, by = c("unified_ID", "design")) %>% 
  filter(!is.na(predicted))

final_match_full_designs <- left_join(lepidop.full.long, pipeline_full_long, by = c("unified_ID", "design")) %>% 
  filter(!is.na(predicted))

# 2d. Calculate recall and precision for each study design component####

# looking at each design element separately
# I calculate precision and recall manually
design_performance<- final_match_designs %>%
  group_by(design) %>%
  summarise(
    # llama
    # First convert truth and predictions in to true positives, false positives and false negatives 
    llama_TP = sum(truth == 1 & predicted == 1),
    llama_FP = sum(truth == 0 & predicted == 1),
    llama_FN = sum(truth == 1 & predicted == 0),
    llama_precision = llama_TP / (llama_TP + llama_FP), # calculate precision as TP / (TP + FP)
    llama_recall = llama_TP / (llama_TP + llama_FN), # calculate recall as TP / (TP + FN)
    llama_fmeas = 2 * (llama_precision * llama_recall) / (llama_precision + llama_recall)) # calculate F-measure as 2 * (precision * recall) / (precision + recall)

# looking at the full design
# Here we cannot distinguish between recall and precision as the model is effectiveky forced to make a single guess per study, which can be correct or incorrect
# Therefore we simply return the proportion of correct predictions
full_performance<- final_match_full_designs %>%
  mutate(llama_match = truth == predicted) %>% # check if predictions are correct
  summarise(total = n(), # take total number of studies
            llama_correct = sum(llama_match), # sum the correct predictions
            llama = llama_correct/total) # calculate the proportion of correct predictions


# 2b.Locations ####
# 2bi. True locations ####

#Use reverse_geocode to get the full address for the lat long coordinates we have
#This, combined with the region columns should give good opportunities to find matches between what the pipeline has suggested and what is contained in the study
synopsis.locations <- ful.db %>% 
  filter(Synopsis=="Butterfly and Moth Conservation", !is.na(Summary)) %>% # Return only lepidoptera papers
  select(ID, Title, Summary, lat, long, Region, Country) %>%
  distinct()

# 2bii. Predicted locations ####
# prepare to extract location information from pipeline
pipeline.geo <- pipeline %>% 
  filter(!is.na(Geographic.region) & Geographic.region != "") # filter out empty rows

# Apply location function row-wise
locations_rows <- map2(pipeline.geo$Geographic.region, pipeline.geo$paper_id, process_row_location)
# Combine all processed rows into a single data frame
locations_processed <- bind_rows(locations_rows)

# Return only the data on country
# i want all unique predictions per paper ID of each
# also join on the Unified_ID variable

pipe_countries<- locations_processed %>% 
  select(paper_id, country) %>%
  group_by(paper_id) %>%
  distinct() %>% 
  left_join(title_matches %>% select(paper_id, unified_ID))

# Join the unified ID on to both the synopsis locations df and pipeline locations df
# Also, count the number of unique countries and regions, then aggregate to the level of the study, but paste all countries and regions (and addresses) into the same cell
synopsis.locations.summ <- synopsis.locations %>%
  left_join(title_matches %>% select(ID, unified_ID)) %>% 
  filter(!is.na(unified_ID)) %>%
  group_by(unified_ID) %>%
  summarise(ID = first(ID), Title = first(Title), Summary = first(Summary),
            n_countries = n_distinct(Country),
            All_countries = paste(sort(unique(Country)), collapse = "; ")) %>% 
  ungroup()

# Then carry out an inner join with the pipeline locations, and use str_detect find matches between predicted locations and actual locations

All_countries<- synopsis.locations.summ %>% 
  inner_join(pipe_countries, by = "unified_ID") %>% 
  filter(All_countries != "") %>% 
  mutate(country_match = str_detect(All_countries, fixed(country)))
# manual checking confirms that all false matches were correct i.e. genuine incorrect predictions by the pipeline

All_countries_summ<- All_countries %>% 
  group_by(unified_ID) %>% 
  summarise(ID = first(ID), Title = first(Title), Summary = first(Summary), n_countries = first(n_countries),
            n_preds = n(), n_correct = sum(country_match, na.rm = T)) %>% 
  ungroup()

# Recall
# Micro recall
sum(All_countries_summ$n_correct)/sum(All_countries_summ$n_countries) # number of correct predictions / total instances
# 0.9929577

# Macro recall
mean(All_countries_summ$n_correct/All_countries_summ$n_countries) # average per study recall
# 0.9964539

# Precision
# Micro precision
sum(All_countries_summ$n_correct)/sum(All_countries_summ$n_preds) # number of correct predictions / total predictions
# 0.7790055

# Macro precision
mean(All_countries_summ$n_correct/All_countries_summ$n_preds) # average per study precision
# 0.9023641


# 2c. Habitat types ####
# 2ci. True habitat types ####

synopsis.habitat <- ful.db %>% 
  filter(Synopsis=="Butterfly and Moth Conservation", !is.na(Summary)) %>% # Return only lepidoptera papers
  select(ID, Title, Summary, Habitat_1, Habitat_2) %>%
  distinct()

# 2cii. Predicted habitats ####
# prepare to extract habitat information from pipeline
pipeline.habs <- pipeline %>% 
  filter(!is.na(Habitat.type) & Habitat.type != "") # filter out empty rows

# Apply habitats function row-wise
habitats_rows <- map2(pipeline.geo$Habitat.type, pipeline.geo$paper_id, process_row_habitat)
# Combine all processed rows into a single data frame
habitats_processed <- bind_rows(habitats_rows)

# Make some manual edits to the habitat types in habitats_processed (i.e. the pipeline predictions) such that they match appropriately with the Conservation Evidence habtiat classification
# artificial_terrestrial, artificial_aquatic, introduced_vegetation --> change to artificial
# marine_coastal and marine_intertidal --> coastal
# rocky_areas, caves --> rocky
# marine_oceanic, marine_neritic --> marine

habitats_processed <- habitats_processed %>%
  mutate(
    Hab_1 = case_when(
      Hab_1 %in% c("artificial_terrestrial", "artificial_aquatic", "introduced_vegetation") ~ "artificial",
      Hab_1 %in% c("marine_coastal", "marine_intertidal") ~ "coastal",
      Hab_1 %in% c("rocky_areas", "caves") ~ "rocky",
      Hab_1 %in% c("marine_oceanic", "marine_neritic") ~ "marine",
      TRUE ~ Hab_1  # Keep original if no match
    )) %>% 
  left_join(title_matches %>% select(paper_id, unified_ID)) %>%  # also join on the unified_ID column
  select(Hab_1, paper_id, unified_ID) %>% 
  distinct()

# Join the unified ID on to both the synopsis habitats df and pipeline habitats df
synopsis.habitat.summ <- synopsis.habitat %>%
  left_join(title_matches %>% select(ID, unified_ID)) %>% 
  filter(!is.na(unified_ID)) %>%
  group_by(unified_ID) %>%
  summarise(ID = first(ID), Title = first(Title), Summary = first(Summary),
            n_habitats = n_distinct(Habitat_1),
            All_habitats = paste(sort(unique(Habitat_1)), collapse = "; ")) %>% 
  ungroup()

# Then carry out an inner join with the pipeline habitats, and use str_detect find matches between predicted habitat and actual habitat
All_hab_1<- synopsis.habitat.summ %>% 
  inner_join(habitats_processed, by = "unified_ID") %>% 
  filter(All_habitats != "") %>% 
  mutate(habitat_match = str_detect(All_habitats, fixed(Hab_1, ignore_case = T)))

# calculate the proportion of total predictions that are correct
sum(All_hab_1$habitat_match) / length(All_hab_1$habitat_match)
# 0.715736


# I carried out some manual checks of the matches to account for the fact that there can be a degree of subjectivity/grey area in the habitat classification e.g. grasslands vs artificial grasslands within the farmed landscape, or forests vs artificial plantations.
# The purpose was the check if the classification was clearly incorrect, or whether it was a reasable interpretation of the habitat that appeared in the study
#write.csv(All_hab_1, "Outputs/habitats_check.csv")

All_habitats_manual<- read.csv("Data/habitats_check.csv", header = T)
# calculate the proportion of total predictions that are correct following manual checks
sum(All_habitats_manual$Manual_habitat_check, na.rm = T) / length(na.omit(All_habitats_manual$Manual_habitat_check))
# 0.7563452
# Manual checks have led to a small improvement to 76% accurate predictions

All_habitats_summ<- All_habitats_manual %>% 
  group_by(unified_ID) %>% 
  summarise(ID = first(ID), Title = first(Title), Summary = first(Summary), n_habitats = first(n_habitats),
            n_preds = n(), n_correct = sum(Manual_habitat_check, na.rm = T)) %>% 
  ungroup()

# Recall
# Micro recall
sum(All_habitats_summ$n_correct)/sum(All_habitats_summ$n_habitats) # number of correct predictions / total instances
# 0.7680412

# Macro recall
mean(All_habitats_summ$n_correct/All_habitats_summ$n_habitats) # average per study recall
# 0.8536036

# Precision
# Micro precision
sum(All_habitats_summ$n_correct)/sum(All_habitats_summ$n_preds) # number of correct predictions / total predictions
# 0.7563452

# Macro precision
mean(All_habitats_summ$n_correct/All_habitats_summ$n_preds) # average per study precision
# 0.828491

