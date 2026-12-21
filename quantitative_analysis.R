library(dplyr)
library(ggplot2)

# - - - - - - - - - - - - - - Tidy Results Table - - - - - - - - - - - - - - -

# Extract the raw docking results only if the CSV doesn't already exist
if (!file.exists("docking_results.csv")) {
  
  # Get all of the log files
  files <- list.files("results", full.names = TRUE)
  files <- files[endsWith(files, ".log")]
  
  data <- data.frame()
  
  for (file in files) {
    # Extract the compound name and seed
    filename <- basename(file)
    filename <- tools::file_path_sans_ext(filename)
    parts <- strsplit(filename, "_")[[1]]
    
    seed <- as.integer(tail(parts, 1))
    compound <- paste(head(parts, -1), collapse = "_")
    
    # Find where the docking files begin
    lines <- readLines(file)
    separator <- which(lines == "-----+------------+----------+----------")
    
    # Read the docking results
    results <- read.table(file, skip = separator)
    colnames(results) <- c("pose", "affinity", "rmsd_lb", "rmsd_ub")
    
    results$compound <- compound
    results$seed <- seed
    
    # Append results to the combined table
    data <- rbind(data, results)
  }
  
  # Save the docking results to a file
  write.csv(data, "docking_results.csv", row.names = FALSE)
}
# - - - - - - - - - - - - -Summary Statistics - - - - - - - - - - - - - - - - -

data <- read.csv("docking_results.csv")

# Best pose from each docking run
best_poses <- data[data$pose == 1, ]

# Get the list of all compounds
compounds <- unique(best_poses$compound)

summary_stats <- data.frame()

for (compound in compounds) {
  # Get the three docking scores for the current compound
  scores <- best_poses[best_poses$compound == compound, "affinity"]
  
  # Calculate the summary statistics
  num_runs <- length(scores)
  mean_score <- mean(scores)
  standard_deviation <- sd(scores)
  standard_error <- standard_deviation / sqrt(num_runs)
  
  # Calculate the 95% confidence interval
  degrees_of_freedom <- num_runs - 1
  t_value <- qt(0.975, df = degrees_of_freedom)
  margin_of_error <- t_value * standard_error
  
  lower_bound <- mean_score - margin_of_error
  upper_bound <- mean_score + margin_of_error
  
  # Store results
  result <- data.frame(
    compound,
    num_runs,
    mean_score,
    standard_deviation,
    standard_error,
    lower_bound,
    upper_bound
  )
  
  summary_stats <- rbind(summary_stats, result)
}

# Compounds ranked from most to least favorable docking score
summary_stats <- summary_stats[order(summary_stats$mean_score), ]

# Save summary statistics to a file
write.csv(summary_stats, "docking_summary_R.csv", row.names = FALSE)

# - - - - - - - - - - - - - Statistical Comparison - - - - - - - - - - - - - -

# Identify the candidate compounds
candidates <- c("CID_5361", "CID_2827646", "CID_168477800")
is_candidate <- summary_stats$compound %in% candidates

# Separate the candidates and negative controls from each other
candidate_scores <- summary_stats$mean_score[is_candidate]
control_scores <- summary_stats$mean_score[!is_candidate]

# Perform Mann-Whitney U Test
wilcox.test(candidate_scores, control_scores)
# This test was chosen because the sample size is small and the test does not
# require the data to be normally distributed. The mean docking scores were used
# for each compound instead of treating the three replicate runs as independent
# observations. The two groups contain unique compounds and all docking scores
# are numerical. The compounds were not randomly sampled, they were carefully
# chosen, so the results may not generalize to other compounds.

# - - - - - - - - - - - - - - - - - Figures - - - - - - - - - - - - - - - - - -

summary_stats["group"] <- ifelse(is_candidate, "Candidate", "Control")

# - - - - - - - - - - - - - - - - Figure 1 - - - - - - - - - - - - - - - - - - 

figure1 <- ggplot(summary_stats, aes(
  x = reorder(compound, -mean_score), 
  y = mean_score, color = group)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = lower_bound, ymax = upper_bound), width = 0.2) +
  coord_flip() +
  labs(title = "Mean Docking Scores with 95% Confidence Intervals",
       x = "Compound",
       y = "Docking Score (kcal/mol)",
       color = "Group") +
  theme_bw()

print(figure1)
ggsave("docking_scores.png", figure1, width = 9, height = 6, dpi = 300)

# - - - - - - - - - - - - - - - - Figure 2 - - - - - - - - - - - - - - - - - -

figure2 <- ggplot(summary_stats, aes(x = group, y = mean_score)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(aes(color = group), size = 3) +
  labs(title = "Docking Scores of Candidates and Negative Controls",
       x = "Group",
       y = "Mean Docking Score (kcal/mol)") +
  theme_bw()

print(figure2)
ggsave("candidate_control_comparison.png", figure2,
       width = 7, height = 5, dpi = 300)
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

sessionInfo()