# Copyright 2026 European Medicines Agency
#
# This software is developed by the DARWIN EU Coordination Centre
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# This study code contains unmodified open source dependencies.

# create logger ----
log_file <- paste0(output_folder, "/log.txt")
logger <- create.logger()
logfile(logger) <- log_file
level(logger) <- "INFO"

# if SIDIAP filter cdm$drug_exposure
if (cdmName(cdm) == "SIDIAP") {
  info(logger, "FILTER DRUG EXPOSURE TABLE")
  cdm$drug_exposure <- cdm$drug_exposure %>%
    filter(drug_type_concept_id == 32839) %>%
    computeQuery()
}

# export snapshot ----
info(logger, "Create snapshot")
snapshotDb <- snapshot(cdm)
write_csv(snapshotDb, here(output_folder, paste0("snapshotDb_", cdmName(cdm), ".csv")))

# create cohorts ----
info(logger, "Generate SLE cohort")
codelistsle <- codesFromConceptSet(here("Cohorts"), cdm)
# Create table names
cdm <- generateConceptCohortSet(
  cdm = cdm,
  name = "sle",
  conceptSet = codelistsle,
  end = "observation_period_end_date",
  limit = "all",
  overwrite = TRUE
)

endDate <- as.Date(snapshotDb$latest_observation_period_end_date) - months(6)

# create new diagnosis SLE cohort
cdm[["sle"]] <- cdm[["sle"]] %>% 
  group_by(subject_id) %>%
  filter(cohort_start_date == min(cohort_start_date, na.rm = TRUE)) %>%
  ungroup()  %>%
  record_cohort_attrition("first diagnosis") %>%
  mutate(cohort_start_date = as.Date(cohort_start_date)) %>%
  filter(
    cohort_start_date <= .env$endDate &
      cohort_start_date >= as.Date("2013-01-01")
  ) %>%
  record_cohort_attrition(
    paste0("limit cohort start date to between 2013-01-01 and ", endDate)
  ) %>%
  addPriorObservation() %>%
  filter(prior_observation >= 365) %>%
  record_cohort_attrition("at least 365 days of prior observation") %>% 
  select(-prior_observation) %>%
  addAge(ageGroup = list(
    "age_group_1" = list(
      c(0, 4), c(5, 12), c(13, 17), c(18, 39), c(40, 49), c(50, 59), c(60, 69),
      c(70, Inf)
    ),
    "age_group_2" = list(c(0, 17), c(18, Inf))
  )) %>% 
  addSex()

# subset cdm to sle
cdm <- cdmSubsetCohort(cdm = cdm, cohortTable = "sle")
cdm$drug_exposure <- cdm$drug_exposure %>% computeQuery()
cdm$condition_occurrence <- cdm$condition_occurrence %>% computeQuery()
cdm$observation <- cdm$observation %>% computeQuery()
cdm$drug_era <- cdm$drug_era %>% computeQuery()


if(isTRUE(run_tableone)) {
# instantiate medications
info(logger, "Instantiate medications")
codelistMedications <- codesFromConceptSet(here("Cohorts", "MedicationsCharacteristics"), cdm)
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = "medications",
  conceptSet = codelistMedications,
)

# instantiate conditions
info(logger, "Instantiate conditions")
codelistConditions <- codesFromCohort(path = here("Cohorts", "ConditionsCharacteristics"), cdm = cdm)
autoimmune <- c("Type 1 Diabetes Mellitus", "Rheumatoid_arthritis", "Psoriasis", "Psoriatic Arthritis", "Multiple sclerosis", "Addison's disease", "Graves' disease", "Sjogren's syndrome", "Hashimoto thyroiditis", "Myasthenia gravis", "Vasculitis", "Pernicious anemia", "Celiac disease", "Scleroderma", "Sarcoidosis", "Ulcerative colitis", "Crohn's disease")
codelistConditions$Autoimmune_Disease <- codelistConditions[autoimmune] |> unlist() |> unname() |> unique()
codelistConditions[autoimmune] <- NULL
names(codelistConditions) <- gsub(" ", "_", tolower(names(codelistConditions)))
cdm <- generateConceptCohortSet(
  cdm = cdm, name = "conditions", conceptSet = codelistConditions,
  end = "observation_period_end_date", overwrite = TRUE
)
  
# table one ----
info(logger, "table one summary")
table_one_summary <- cdm[["sle"]] %>%
  mutate(cohort_end_date = as.Date(cohort_end_date)) %>%
  summariseCharacteristics(
    strata = list("age_group_1", "sex", "age_group_2"),
    ageGroup = list(
      c(0, 4), c(5, 12), c(13, 17), c(18, 39), c(40, 49), c(50, 59), c(60, 69),
      c(70, 150)
    ),
    cohortIntersect = list(
      "Medications" = list(
        targetCohortTable = "medications", value = "flag", window = c(-365,-1)
      ),
      "Conditions" = list(
        targetCohortTable = "conditions", value = "flag", window = c(-Inf, -1)
      )
    ),
    minCellCount = minimum_counts
  )

write_csv(table_one_summary, here(output_folder, paste0(
  "tableOne_", cdmName(cdm), ".csv"
)))
}

if(isTRUE(run_largeScaleCharacteristics)) {
# Large Scale Characteristics ----
info(logger, "large scale characteristics")
sle_lsc <- cdm[["sle"]] %>%
  summariseLargeScaleCharacteristics(
    cdm = cdm,
    window = list(
      c(-Inf, -366), c(-365, -31), c(-30, -1), c(0, 0), c(1, 30), c(31, 90),
      c(91, 180), c(181, 365), c(366, Inf)
    ),
    strata = list("age_group_1", "sex", "age_group_2"),
    eventInWindow = "condition_occurrence",
    episodeInWindow = "drug_era",
    minCellCount = 5
  )

write_csv(sle_lsc, here(output_folder, paste0(
  "LargeScaleCharacteristics_", cdmName(cdm), ".csv"
)))
}
# create treatment cohorts ----
# create treatment cohort New user cohort (365 days  washout,gapEra 30)
info(logger, "Instantiate treatment cohort for SLE patient")
# create treatments cohort
codelistTreatments <- codesFromConceptSet(here("Cohorts", "Treatments"), cdm)
cdm <- generateDrugUtilisationCohortSet(
  cdm = cdm,
  name = "sle_treatments",
  conceptSet = codelistTreatments,
  gapEra = 30,
  priorUseWashout = 365
)

if(isTRUE(run_SummaryTreatment)) {
#----Treatment Summary Table-----
info(logger, "Summary Treatment table")

summaryTreatments <- cdm$sle %>%
  mutate(calendar_year = !!datepart("cohort_start_date")) %>%
  mutate(calendar_year_group = if_else(calendar_year <= 2017,"2013 to 2017","2018+")) %>% 
  summariseCharacteristics(
    strata =  list(c("age_group_1"),
                   c("sex"),
                   c("age_group_2"),
                   c("calendar_year_group")),
    cohortIntersect = list(
      "Treatments_1" = list(
        targetCohortTable = "sle_treatments",
        value = "flag",
        window = c(0, 30)
      ),
      "Treatments_2" = list(
        targetCohortTable = "sle_treatments",
        value = "flag",
        window = c(0, 90)
      ),
      "Treatments_3" = list(
        targetCohortTable = "sle_treatments",
        value = "flag",
        window = c(0, 365)
        ),
        "Treatments_4" = list(
          targetCohortTable = "sle_treatments",
          value = "flag",
          window = c(0, 180)
        ))
    , 
    minCellCount = 5
    )
  

write_csv(summaryTreatments, here(output_folder, paste0(
  "SummaryTreatment_", cdmName(cdm), ".csv"
)))

}


if(isTRUE(run_TreatmentPattern)) {
  

#----Treatment Pattern-----------------------
info(logger, "Combining cohort for Treatment Pattern")
  
  
  tryCatch(
    { 
  

tp_cohorts <-  cohortSet(cdm[["sle_treatments"]]) %>%
  collect() %>% inner_join(cohortCount(cdm[["sle_treatments"]]),
                           join_by(cohort_definition_id)) %>%
  filter(number_subjects > 0)

tp_cohort_id <- tp_cohorts %>% pull("cohort_definition_id")
tp_cohort_name <- tp_cohorts %>% pull("cohort_name")
id <- max(cohortSet(cdm[["sle_treatments"]]) %>%
            select(cohort_definition_id))
tExclude <-
  cohortSet(cdm[["sle_treatments"]]) %>% filter(
    cohort_name %in% c(
      "Betamethasone",
      "Cloprednol",
      "Cortisone",
      "Cortivazol",
      "Deflazacort",
      "Dexamethasone",
      "Fluocortolone",
      "Hydrocortisone",
      "Meprednisone",
      "Methylprednisolone",
      "Paramethasone",
      "Prednisolone",
      "Prednisone",
      "Prednylidene",
      "Triamcinolone",
      "Rimexolone"
    )
  ) %>%
  pull(cohort_definition_id)

cdm[["sle_treatments_final"]] <-  cdm[["sle_treatments"]]  %>%
  filter(!cohort_definition_id %in% tExclude) %>% mutate(cohort_end_date = as.Date(cohort_end_date)) %>%
  union_all(cdm[["sle"]] %>%
              mutate(cohort_definition_id = as.integer(id + 1))) %>%
  mutate(
    cohort_end_date = as.Date(cohort_end_date),
    cohort_definition_id = as.double(cohort_definition_id),
    subject_id = as.double(subject_id)
  ) %>%
  select(-c(age, age_group_1, age_group_2, sex)) %>%
  computeQuery()

info(logger, "Running Treatment Pattern")

cohorts_tp <- bind_rows(
  tp_cohorts  %>% filter(!cohort_definition_id %in% tExclude) %>% 
    mutate(prior_observation = as.character(prior_observation)) %>%
    collect(),
  attr(cdm[["sle"]], "cohort_set") %>%
    mutate(cohort_definition_id = as.integer(id + 1),
           prior_observation = as.character(prior_observation)) %>%
    collect())

cohorts <- data.frame(
  cohortId = cohorts_tp$cohort_definition_id ,
  cohortName = cohorts_tp$cohort_name,
  type = c(rep("event",
               length(cohorts_tp$cohort_definition_id) - 1),
           "target"))

# Compute pathways
pathways <- computePathways(
  cohorts = cohorts,
  cohortTableName = "sle_treatments_final",
  cdm = cdm,
  includeTreatments = "startDate",
  periodPriorToIndex = 0,
  minEraDuration = 0,
  eraCollapseSize = 30,
  combinationWindow = 30,
  minPostCombinationDuration = 30,
  filterTreatments = "First",
  maxPathLength = 5,
  addNoPaths = FALSE
)


export(
  andromeda = pathways,
  outputPath = here(output_folder, paste0(
    "treatmentPattern_", cdmName(cdm)
  )),
  ageWindow = c(0,5,13,18,40,50,60,70,151),
  minFreq = 5,
  archiveName = NULL
)

export(
  andromeda = pathways,
  outputPath = here(output_folder, paste0(
    "treatmentPattern18_", cdmName(cdm)
  )),
  ageWindow = c(0,18,151),
  minFreq = 5,
  archiveName = NULL
)
},

error = function(e){
  writeLines(as.character(e),
             here("Results", "error_treatment_patterns.txt"))
  
}
)
  
}



# characterise treatment duration, dose and exposure for SLE patients ----

if(isTRUE(run_DrugUtilisation)) {
  info(logger, "characterise duration, dose and exposure")
  

  
  
  getId <- function(cohort, cohortName) {
    cohortSet(cohort) %>%
      filter(cohort_name == cohortName) %>%
      pull("cohort_definition_id")
  }
  
  cdm$sle_treatments <- cdm$sle_treatments %>%
    addCohortIntersectDate(
      cdm = cdm,
      targetCohortTable = "sle",
      window = c(-Inf, Inf),
      nameStyle = "sle_date"
    ) %>%
    filter(cohort_start_date >= sle_date) %>%
    recordCohortAttrition("subset treatment to start on or after sle diagnosis date") %>%
    group_by(cohort_definition_id, subject_id) %>%
    filter(cohort_start_date == min(cohort_start_date, na.rm = TRUE)) %>%
    ungroup() %>%
    computeQuery() %>%
    recordCohortAttrition("subset to first treatment episode")
  
  cdm$sle_treatments_characterise <- cdm$sle_treatments %>%
    filter(cohort_definition_id != !!getId(cdm$sle_treatments, "Glucocorticoids")) %>%
    addAge(ageGroup = list(
      "age_group_1" = list(
        c(0, 4), c(5, 12), c(13, 17), c(18, 39), c(40, 49), c(50, 59), c(60, 69),
        c(70, 150)
      ),
      "age_group_2" = list(c(0, 17), c(18, 150))
    )) %>%
    addSex() %>%
    recordCohortAttrition(reason = "eliminate glucocorticoids")
  
  new_treatment <- cdm$sle_treatments_characterise %>% select(subject_id) %>% pull() %>% unique()
  
  # get ingredient id to loop through
  nonZeroConcepts <- cohortSet(cdm[["sle_treatments_characterise"]]) %>%
    left_join(cohortCount(cdm[["sle_treatments_characterise"]]), by = "cohort_definition_id") %>%
    filter(number_subjects > 0) %>%
    pull("cohort_name")

  
ingredient_table <- readRDS("ingrediant_id")
  
  result <- list()
  for (k in seq_along(nonZeroConcepts)) {
    
    ingredientId <- ingredient_table %>%
      filter(concept_name == !!tolower(nonZeroConcepts[k]) & concept_class_id == "Ingredient") %>%
      select(concept_id) %>%
      pull()
    
    result[[k]] <- cdm$sle_treatments_characterise %>%
      filter(cohort_definition_id == !!getId(cdm$sle_treatments_characterise, nonZeroConcepts[k])) %>%
      addDrugUse(
        cdm = cdm,
        gapEra = 30,
        conceptSet= codelistTreatments[nonZeroConcepts[k]],
        ingredientConceptId = ingredientId,
        quantity = FALSE
      ) %>%
      summariseDrugUse(
        cdm = cdm,
        strata = list("age_group_1", "age_group_2", "sex"),
        minCellCount = minimum_counts
      )
  }
  resultDrugCharacterisation <- bind_rows(result)
  
  write_csv(resultDrugCharacterisation, here(output_folder, paste0(
    "resultDrugCharacterisation_", cdmName(cdm), ".csv"
  )))
  
    }

cdm$sle <- cdm$sle %>% filter(subject_id %in% new_treatment) %>%
  record_cohort_attrition("limited to new user of sle treatments")

#
# export cohort counts ----
exportCohort <- function(cohort) {
  cohortSet(cohort) %>%
    inner_join(cohortAttrition(cohort), by = "cohort_definition_id") %>%
    mutate(
      cdm_name = cdmName(attr(cohort, "cdm_reference")),
      table_name = attr(cohort, "tbl_name"),
      result_type = "Cohort details"
    ) %>%
    relocate(c("result_type", "cdm_name", "table_name", "cohort_name", "cohort_definition_id"))
}

cdm$sle %>%
  exportCohort() %>%
  write_csv(here(output_folder, paste0("sle_counts_", cdmName(cdm), ".csv")))
cdm$sle_treatments %>%
  exportCohort() %>%
  write_csv(here(output_folder, paste0("treatment_counts_", cdmName(cdm), ".csv")))

# zip all results ----
info(logger, "zip all results")

zip(
  zipfile = here(
    output_folder, paste0("P2-C1-006-StudyResults-", cdmName(cdm), ".zip")
  ),
  files = list.files(output_folder),
  root = output_folder
)
