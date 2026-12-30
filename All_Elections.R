############################################## DMCP ######################################################
##########################################################################################################

# setting our wd
rm(list = ls())
gc()

# Selecting our path ---> not needed if working from a cloned Git
if (.Platform$OS.type == "windows") {
  setwd("paths1")
} else {
  setwd("paths2")
}

# English Format and Avoiding scientific notation
if (.Platform$OS.type == "windows") {
  Sys.setlocale("LC_TIME", "English")
} else {
  Sys.setlocale("LC_TIME", "en_US.utf8")
}

options(scipen = 999)


# Packages
library(tidyverse)
library(dplyr)
library(magrittr)
library(vote)
library(data.table)
library(MCMCpack)
library(scales)
library(ggplot2)


#### 1. Importing DFs & Initial Cleaning ####

# Getting the data 
load("Data/rankings.RData")

# ranking.list should be a list of 226 elections
elections_raw = ranking.list
length(elections_raw)

# excluding Belgium (4 elections)
elections_raw %<>% `[`(-c(12:15))
length(elections_raw)

# Political Weights
load("Data/resW.RData")
Peru_2011 = res.partyW$Peru_2011
Peru_2011$totals
head(Peru_2011$data)

# replacing Peru_2011 w. pol. weights into Election Rankings(elections_raw)
class(Peru_2011)
names(Peru_2011)
str(Peru_2011, max.level = 1)

elections_raw[["Peru_2011"]] = as.data.frame(Peru_2011$data)

# Saving the df -> needed once
#elections_polweights = elections_raw
#save(elections_polweights, file = "elections_polweights.RData")
#load("elections_polweights.RData")

# Ensure each element is a data.frame (robust coercion)
elections = lapply(elections_raw, function(x) {
  if (is.data.frame(x)) return(x)
  if (is.matrix(x))     return(as.data.frame(x))
  if (is.list(x))       return(as.data.frame(x))
  stop("Element not convertible to data.frame. Class: ", paste(class(x), collapse = ", "))
})

# Optional: name them with ids (if lengths match)
if (exists("caseid.party") && length(caseid.party) == length(elections)) {
  names(elections) = caseid.party
}


#### 2. Preparing Pipeline in Full ####
run_one_election_no_ABCtie = function(
  df,
  N = nb.rep,
  phi = phi_run,
  seed = seed_run,
  pseudocount = 0,
  ord_levels = c(
    "B>C>A",
    "A>C>B",
    "C>B>A",
    "C>A>B",
    "B=C>A",
    "C>A=B",
    "A>B=C",
    "A=C>B",
    "B>A=C",
    "B>A>C",
    "A>B>C",
    "A=B>C"
  )
) {
  df = as.data.frame(df)

  # Setting as NAs elections with less than 3 candidates
  if (ncol(df) < 3) {
    return(list(
      overall_cycle_rate = NA_real_,
      cycle_rate_by_triplet = numeric(0),
      baseline_outcome = character(0),
      note = "fewer than 3 candidates"
    ))
  }

  # If ranks are not numeric yet, coerce
  df[] = lapply(df, function(col) suppressWarnings(as.numeric(col)))

  ###### 2.1 Triplets + encoding ####

  triplets = combn(colnames(df), 3, simplify = FALSE)

  one_triplet_result = function(triplet) {

    df_three = df %>%
      dplyr::select(all_of(triplet)) %>%
      setNames(LETTERS[1:3])

    encode_ranking = function(x) {
      split(names(x), x) %>%
        lapply(sort) %>%
        sapply(paste, collapse = "=") %>%
        paste(collapse = ">") 
    }

    ranking_strings = apply(
      X = df_three,
      MARGIN = 1,
      FUN = encode_ranking
    )

    # DROP complete tie A=B=C
    ranking_strings = ranking_strings[ranking_strings != "A=B=C"]

    # If all rows were A=B=C, return empty result for this triplet
    if (length(ranking_strings) == 0) {
      return(data.frame(
        triplet = character(0),
        ordering = character(0),
        frequency = numeric(0)
      ))
    }

    ranking_table = table(ranking_strings)

    ranking_df = as.data.frame(ranking_table) %>%
      dplyr::rename(ordering = ranking_strings,
                    frequency = Freq) %>%
      dplyr::arrange(dplyr::desc(frequency)) %>%
      dplyr::mutate(triplet = paste(triplet, collapse = ","), .before = 1)

    ranking_df
  }

  all_triplet_dfs = lapply(triplets, one_triplet_result)
  ranking_all = dplyr::bind_rows(all_triplet_dfs)

  # If after dropping A=B=C nothing remains
  if (nrow(ranking_all) == 0) {
    return(list(
      ranking_all = ranking_all,
      vec_list = list(),
      prop_list = list(),
      perturbations = list(),
      outcomes_by_triplet = list(),
      overall_table = table(character(0)),
      cycle_rate_by_triplet = numeric(0),
      overall_cycle_rate = NA_real_,
      baseline_outcome = character(0),
      note = "all observed rankings were A=B=C"
    ))
  }


  ###### 2.2 Dirichlet Preparation ####

  make_vec12 = function(ranking_one_triplet_df, ord_levels) {
    out = numeric(length(ord_levels))
    for (i in seq_along(ord_levels)) {
      ord = ord_levels[i]
      hit = ranking_one_triplet_df$frequency[ranking_one_triplet_df$ordering == ord]
      out[i] = if (length(hit) == 0) 0 else hit[1]
    }
    out
  }

  vec_list = split(ranking_all, ranking_all$triplet) %>%
    lapply(make_vec12, ord_levels = ord_levels)

  prop_list = lapply(vec_list, function(v) v / sum(v))


  ###### 2.3 Dirichlet Perturbation ####

  alpha = lapply(vec_list, function(v) v * phi)

  set.seed(seed)

  perturbations = lapply(alpha, function(a) {
    MCMCpack::rdirichlet(N, a)
  })

  # Preserve labels
  perturbations = lapply(perturbations, function(m) {
    if (is.null(colnames(m))) {
      if (ncol(m) != length(ord_levels)) stop("Number of columns does not match ord_levels.")
      colnames(m) = ord_levels
    }
    m
  })

  names(perturbations) = names(alpha)

  ###### 2.4 Cycles ####
  pair_share = function(ord, x, y) {
    groups = strsplit(ord, ">", fixed = TRUE)[[1]]
    ranks = list()
    for (i in seq_along(groups)) {
      items = strsplit(groups[i], "=", fixed = TRUE)[[1]]
      for (it in items) ranks[[it]] = i
    }

    rx = ranks[[x]]
    ry = ranks[[y]]
    if (is.null(rx) || is.null(ry)) stop("Missing candidate in ordering: ", ord)

    if (rx < ry) return(1)
    if (rx > ry) return(0)
    0.5
  }

  AB_share = sapply(ord_levels, \(o) pair_share(o, "A", "B"))
  AC_share = sapply(ord_levels, \(o) pair_share(o, "A", "C"))
  BC_share = sapply(ord_levels, \(o) pair_share(o, "B", "C"))

  idx = list(
    APB = which(AB_share == 1),
    BPA = which(AB_share == 0),
    ABt = which(AB_share == 0.5),

    APC = which(AC_share == 1),
    CPA = which(AC_share == 0),
    ACt = which(AC_share == 0.5),

    BPC = which(BC_share == 1),
    CPB = which(BC_share == 0),
    BCt = which(BC_share == 0.5)
  )

  condorcet_outcomes_matrix = function(M, idx, ord_levels = NULL) {

    if (!is.null(ord_levels)) {
      M = M[, ord_levels, drop = FALSE]
    }

    APB = rowSums(M[, idx$APB, drop = FALSE]) + 0.5 * rowSums(M[, idx$ABt, drop = FALSE])
    BPA = rowSums(M[, idx$BPA, drop = FALSE]) + 0.5 * rowSums(M[, idx$ABt, drop = FALSE])

    APC = rowSums(M[, idx$APC, drop = FALSE]) + 0.5 * rowSums(M[, idx$ACt, drop = FALSE])
    CPA = rowSums(M[, idx$CPA, drop = FALSE]) + 0.5 * rowSums(M[, idx$ACt, drop = FALSE])

    BPC = rowSums(M[, idx$BPC, drop = FALSE]) + 0.5 * rowSums(M[, idx$BCt, drop = FALSE])
    CPB = rowSums(M[, idx$CPB, drop = FALSE]) + 0.5 * rowSums(M[, idx$BCt, drop = FALSE])

    ab = ifelse(APB > BPA, "A", ifelse(BPA > APB, "B", "T"))
    ac = ifelse(APC > CPA, "A", ifelse(CPA > APC, "C", "T"))
    bc = ifelse(BPC > CPB, "B", ifelse(CPB > BPC, "C", "T"))

    out = character(nrow(M))

    out[ab == "A" & ac == "A"] = "A"
    out[ab == "B" & bc == "B"] = "B"
    out[ac == "C" & bc == "C"] = "C"

    out[out == "" & ab == "T" & ac == "A" & bc == "B"] = "Tie"
    out[out == "" & ac == "T" & ab == "A" & bc == "C"] = "Tie"
    out[out == "" & bc == "T" & ab == "B" & ac == "C"] = "Tie"

    out[out == "" & ab == "T" & ac == "T" & bc == "T"] = "Tie"
    out[out == "" & (ab == "T" | ac == "T" | bc == "T")] = "Tie"

    out[out == ""] = "Cycle"
    out
  }

  outcomes_by_triplet = lapply(
    perturbations,
    condorcet_outcomes_matrix,
    idx = idx,
    ord_levels = ord_levels
  )

  overall_table = table(unlist(outcomes_by_triplet, use.names = FALSE))
  cycle_rate_by_triplet = sapply(outcomes_by_triplet, \(x) mean(x == "Cycle"))
  overall_cycle_rate = mean(unlist(outcomes_by_triplet, use.names = FALSE) == "Cycle")

  baseline_outcome = sapply(prop_list, function(p) {
    M0 = matrix(p, nrow = 1)
    colnames(M0) = ord_levels
    condorcet_outcomes_matrix(M0, idx = idx, ord_levels = ord_levels)
  })

  return(list(
    ranking_all = ranking_all,
    vec_list = vec_list,
    prop_list = prop_list,
    perturbations = perturbations,
    outcomes_by_triplet = outcomes_by_triplet,
    overall_table = overall_table,
    cycle_rate_by_triplet = cycle_rate_by_triplet,
    overall_cycle_rate = overall_cycle_rate,
    baseline_outcome = baseline_outcome
  ))

  # deleting not longer needed objects from the RAM!!!
  gc()
}

#### 3. Results ####

###### 3.1 w/o Paralellization ####
# NO parallelization -> around 12:30 min

# replicability
phi_run = 1
seed_run = 55234
nb.rep = 10000

# timing the result
timing1 = system.time({
results_nocores = lapply(
  elections,
  run_one_election_no_ABCtie
)
})
timing1
as.numeric(timing1["elapsed"]) / 60

cycle_rates1 = vapply(results_nocores, \(x) x$overall_cycle_rate, numeric(1))
summary(cycle_rates1)

fragile = which(!is.na(cycle_rates1) & cycle_rates1 > 0.01)
fragile
cycle_rates1[fragile]

# and Switzerland_2011? (or any specific election)
cycle_rates1["Switzerland_2011"]  

# by triplet
thresholds = c(.01, .02, .03, .04, .05)

# 1) Extracting triplet-level cycle probs from each election result
triplets_by_election = lapply(results_nocores, \(x) x$cycle_rate)

# 2) Flatten across elections -> one long vector of triplet P(cycle)
p_triplet = as.numeric(unlist(triplets_by_election, use.names = FALSE))
p_triplet = p_triplet[!is.na(p_triplet)]

# checks
max(p_triplet, na.rm = TRUE)
sum(p_triplet >= 0.05, na.rm = TRUE)
summary(p_triplet)
p_triplet

# 3) Threshold counts/shares
df_thresh = tibble(p = p_triplet) %>%
  crossing(threshold = thresholds) %>%
  group_by(threshold) %>%
  summarise(
    count = sum(p >= threshold),
    share = mean(p >= threshold),
    .groups = "drop"
  ) %>%
  mutate(threshold_pct = percent(threshold, accuracy = 1))

# 4) Histogram distribution of triplet cycle probabilities
ggplot(tibble(p = p_triplet), aes(x = p)) +
  geom_histogram(bins = 50) +
  geom_vline(xintercept = thresholds, linetype = "dashed") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "P(cycle) per triplet",
    y = "Count (triplet × election)",
    title = "Distribution of triplet cycle probabilities"
  ) +
  theme_minimal()

# 5) Bar plot: how many triplets exceed 1–5%
ggplot(df_thresh, aes(x = threshold_pct, y = count)) +
  geom_col() +
  labs(
    x = "Cutoff for P(cycle)",
    y = "Count of triplet observations ≥ cutoff",
    title = "Triplets exceeding cycle-probability thresholds"
  ) +
  theme_minimal()

triplets_by_election$Switzerland_2011


###### 3.2. Parallelization Alternative 1 ####
#' Parallelization using future.apply with independent R sessions.
#' Compatible with Windows, Linux and macOS.

library(future)
library(future.apply)

# Replicability
seed_run = 55234
nb.rep = 10000

# Phi sensibility 0.5; 0.75; 1.25; 1.5
# Otherwise, let phi be 1 for standard results
phi_run = as.numeric(readline(prompt = "Please insert the desired phi value: "))

if (is.na(phi_run)) {
  stop("Invalid input. Please enter a numeric value.")
}

# Initialise parallel workers
future::plan(
  future::multisession,
  workers = max(1L, parallelly::availableCores() - 2L)
)

# Run parallel simulations
timing2 = system.time({
  results_cores = future.apply::future_lapply(
    elections,
    run_one_election_no_ABCtie,
    future.seed = seed_run,
    future.globals = TRUE,
    future.packages = "dplyr"
  )
})

# Terminate parallel workers
future::plan(future::sequential)

# Computational time
timing2
as.numeric(timing2["elapsed"]) / 60

cycle_rates2 = vapply(results_cores, \(x) x$overall_cycle_rate, numeric(1))
summary(cycle_rates2[!is.na(cycle_rates2)])

fragile = which(!is.na(cycle_rates2) & cycle_rates2 > 0.01)
fragile
cycle_rates2[fragile]

# and Switzerland_2011? (or any specific election)
cycle_rates2["Switzerland_2011"]  

# by triplet
thresholds = c(.01, .02, .03, .04, .05)

# 1) Extracting triplet-level cycle probs from each election result
triplets_by_election = lapply(results_cores, \(x) x$cycle_rate)

# 2) Flatten across elections -> one long vector of triplet P(cycle)
p_triplet = as.numeric(unlist(triplets_by_election, use.names = FALSE))
p_triplet = p_triplet[!is.na(p_triplet)]

# checks
max(p_triplet, na.rm = TRUE)
sum(p_triplet >= 0.05, na.rm = TRUE)
summary(p_triplet)
p_triplet

# 3) Threshold counts/shares
df_thresh = tibble(p = p_triplet) %>%
  crossing(threshold = thresholds) %>%
  group_by(threshold) %>%
  summarise(
    count = sum(p >= threshold),
    share = mean(p >= threshold),
    .groups = "drop"
  ) %>%
  mutate(threshold_pct = percent(threshold, accuracy = 1))

# 4) Histogram distribution of triplet cycle probabilities
ggplot(tibble(p = p_triplet), aes(x = p)) +
  geom_histogram(bins = 50) +
  geom_vline(xintercept = thresholds, linetype = "dashed") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "P(cycle) per triplet",
    y = "Count (triplet × election)",
    title = "Distribution of triplet cycle probabilities"
  ) +
  theme_minimal()

# 5) Bar plot: how many triplets exceed 1–5%
ggplot(df_thresh, aes(x = threshold_pct, y = count)) +
  geom_col() +
  labs(
    x = "Cutoff for P(cycle)",
    y = "Count of triplet observations ≥ cutoff",
    title = "Triplets exceeding cycle-probability thresholds"
  ) +
  theme_minimal()

triplets_by_election$Switzerland_2011


###### 3.3. Parallelization Alternative 2####
# Mirai: Cross-platform parallel computing 
# supported on Windows, macOS, and Linux.

library(parallel)
library(purrr)
library(mirai)

# Adjustable components
seed_run = 55234
nb.rep = 10000

# Phi sensibility
phi_run = as.numeric(readline(
  prompt = "Please insert the desired phi value: "
))

if (is.na(phi_run)) {
  stop("Invalid input. Please enter a numeric value.")
}

# Initialise parallel workers
mirai::daemons(
  n = max(1L, detectCores() - 2L),
  seed = seed_run
)

# Ensure parallel execution
mirai::require_daemons()

# Run parallel simulations
timing3 = system.time({
  results_cores = purrr::map(
    elections,
    purrr::in_parallel(
      function(x) {
        library(dplyr)

        run_one_election_no_ABCtie(x)
      },
      run_one_election_no_ABCtie = run_one_election_no_ABCtie,
      nb.rep = nb.rep,
      phi_run = phi_run,
      seed_run = seed_run
    )
  )
})

# Terminate parallel workers
mirai::daemons(0)

# Computational time
timing3
as.numeric(timing3["elapsed"]) / 60

cycle_rates3 = vapply(results_cores, \(x) x$overall_cycle_rate, numeric(1))
summary(cycle_rates3[!is.na(cycle_rates3)])

fragile = which(!is.na(cycle_rates3) & cycle_rates3 > 0.01)
fragile
cycle_rates3[fragile]

# and Switzerland_2011? (or any specific election)
cycle_rates3["Switzerland_2011"]  

# by triplet
thresholds = c(.01, .02, .03, .04, .05)

# 1) Extracting triplet-level cycle probs from each election result
triplets_by_election = lapply(results_cores, \(x) x$cycle_rate)

# 2) Flatten across elections -> one long vector of triplet P(cycle)
p_triplet = as.numeric(unlist(triplets_by_election, use.names = FALSE))
p_triplet = p_triplet[!is.na(p_triplet)]

# checks
max(p_triplet, na.rm = TRUE)
sum(p_triplet >= 0.05, na.rm = TRUE)
summary(p_triplet)
p_triplet

# 3) Threshold counts/shares
df_thresh = tibble(p = p_triplet) %>%
  crossing(threshold = thresholds) %>%
  group_by(threshold) %>%
  summarise(
    count = sum(p >= threshold),
    share = mean(p >= threshold),
    .groups = "drop"
  ) %>%
  mutate(threshold_pct = percent(threshold, accuracy = 1))

# 4) Histogram distribution of triplet cycle probabilities
ggplot(tibble(p = p_triplet), aes(x = p)) +
  geom_histogram(bins = 50) +
  geom_vline(xintercept = thresholds, linetype = "dashed") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "P(cycle) per triplet",
    y = "Count (triplet × election)",
    title = "Distribution of triplet cycle probabilities"
  ) +
  theme_minimal()

# 5) Bar plot: how many triplets exceed 1–5%
ggplot(df_thresh, aes(x = threshold_pct, y = count)) +
  geom_col() +
  labs(
    x = "Cutoff for P(cycle)",
    y = "Count of triplet observations ≥ cutoff",
    title = "Triplets exceeding cycle-probability thresholds"
  ) +
  theme_minimal()

triplets_by_election$Switzerland_2011
