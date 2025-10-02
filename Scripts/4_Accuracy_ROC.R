######################################################################################
######################### Libraries and helper #######################################
######################################################################################
print("Loading packages...")
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(pROC)
  library(tidyr)
  library(ggplot2)
})

options(readr.show_col_types = FALSE)

getenv_any <- function(keys, default) {
  for (k in keys) {
    v <- Sys.getenv(k, unset = "")
    if (nzchar(v)) return(v)
  }
  default
}

# prevents accidental Rplots.pdf in non-interactive runs
if (!interactive()) {
  grDevices::pdf(NULL)           
  on.exit(grDevices::dev.off(), add = TRUE) 
}
######################################################################################
############# Use Local fallbacks only used if settings.env is not used ##############
######################################################################################

LOCAL_BASE	     <- "to_be_filled"    # Project base location / output root for developed directories
LOCAL_POP_0          <- "to_be_filled"    # Ident name for class 0 (must match Idents) (base pop, like WT or Control)
LOCAL_POP_1          <- "to_be_filled"    # Ident name for class 1 (must match Idents) (target pop, or mutant pop...)
LOCAL_POP_0_BINARY   <- 0L		  # Numeric label for POP_0
LOCAL_POP_1_BINARY   <- 1L	    	  # Numeric label for POP_1
LOCAL_POP_0_OFFICIAL <- "To_be_filled"    # Pretty label for figures/files
LOCAL_POP_1_OFFICIAL <- "To_be_filled"    # Pretty label for figures/files

######################################################################################
######################## Adjust Parameters for confusion plots #######################
######################################################################################

# DOT APPEARANCE
POINT_SIZE        <- 0.8       # size of each dot
POINT_ALPHA       <- 0.7       # dot transparency (0-1)
POINT_COLOR       <- "#1bced1" # dot colour
DOT_MARGIN        <- 0.00      # empty border (0-0.5) inside every square so dots don’t touch the axes

# DOT COLORS
DOT_COLOR_CORRECT <- "#1bced1" # diagonal (correct) dots color -blue
DOT_COLOR_WRONG   <- "#333333" # off-diagonal (wrong) - dark gray

# AXIS LINES
AXIS_LINE_WIDTH   <- 0.3       # thickness of the thin x/y lines
AXIS_LINE_COLOR   <- "black"   # colour of those lines

# FONT SIZES
AXIS_TITLE_SIZE   <- 16        # “Actual Class” / “Predicted Class”
TICK_TEXT_SIZE    <- 14        # class names on the ticks
COUNT_LABEL_SIZE  <- 4         # numbers inside each square

# TEXT OFFSETS
X_TICK_VJUST      <- 0         # pushes x-axis class names DOWN so they clear the dots
Y_TICK_MARGIN_R   <- 6         # extra space between y-axis class names & the panel
AXIS_TITLE_MARGIN <- 12        # gap between the axis titles and the panel

######################################################################################
######################## Arguements (Do not change) ##################################
######################################################################################

BASE <- getenv_any("BASE", LOCAL_BASE)
POP_0 <- getenv_any("POP_0", LOCAL_POP_0)
POP_1 <- getenv_any("POP_1", LOCAL_POP_1)
POP_0_BINARY <- as.integer(getenv_any("POP_0_BINARY", as.character(LOCAL_POP_0_BINARY)))
POP_1_BINARY <- as.integer(getenv_any("POP_1_BINARY", as.character(LOCAL_POP_1_BINARY)))
POP_0_OFFICIAL <- getenv_any("POP_0_OFFICIAL", LOCAL_POP_0_OFFICIAL)
POP_1_OFFICIAL <- getenv_any("POP_1_OFFICIAL", LOCAL_POP_1_OFFICIAL)

######################################################################################
################################## Create directories ################################
######################################################################################

save_dir_analysis <- file.path(BASE, "Analysis")
dir.create(save_dir_analysis, recursive = TRUE, showWarnings = FALSE)

######################################################################################
########################### Developing confusion matrix ##############################
######################################################################################
print("Loading test dataset predictions...")
predictions <- read_csv(paste0(BASE, "/Results/test_predictions.csv"))

predictions <- as.data.frame(predictions)
rownames(predictions) <- predictions$cell_id
predictions$cell_id <- NULL

predictions <- predictions %>%
               mutate(observed_named = if_else(observed <= 0.5, POP_0_OFFICIAL, POP_1_OFFICIAL)) %>%
               mutate(predicted_binary = if_else(predicted <= 0.5, 0, 1)) %>%
               mutate(pop_0_fitting = if_else(observed == 0 & predicted_binary == 0, TRUE, FALSE)) %>%
               mutate(pop_0_obs_1_pred = if_else(observed == 0 & predicted_binary == 1, TRUE, FALSE)) %>%
               mutate(pop_1_fitting = if_else(observed == 1 & predicted_binary == 1, TRUE, FALSE)) %>%
               mutate(pop_1_obs_0_pred = if_else(observed == 1 & predicted_binary == 0, TRUE, FALSE))
               

labs <- as.character(c(POP_0_OFFICIAL, POP_1_OFFICIAL))

conf_mat <- matrix(
  c(
    sum(predictions$pop_0_fitting,    na.rm = TRUE),  # row1,col1
    sum(predictions$pop_0_obs_1_pred, na.rm = TRUE),  # row2,col1
    sum(predictions$pop_1_obs_0_pred, na.rm = TRUE),  # row1,col2
    sum(predictions$pop_1_fitting,    na.rm = TRUE)   # row2,col2
  ),
  nrow = 2, byrow = FALSE,
  dimnames = list(labs, labs) 
)

######################################################################################
######################### Developing confusion plot ##################################
######################################################################################
print("Developing confusion plot...")
actual_levels <- colnames(conf_mat)          # x-axis classes (“Actual”)
pred_levels   <- rownames(conf_mat)          # y-axis classes (“Predicted”)
n_class       <- length(actual_levels)

# 1. row-per-observation + jitter
tmp <- as.data.frame(as.table(conf_mat))
names(tmp) <- c("Predicted", "Actual", "Freq")

cell_df <- tmp |>
  mutate(
    x_base  = as.integer(factor(Actual, levels = actual_levels)) - 1,
    y_base  = n_class - as.integer(factor(Predicted, levels = pred_levels)),
    Correct = if_else(Predicted == Actual, "Correct", "Wrong")
  ) |>
  rowwise() |>
  mutate(
    x = list(runif(Freq, x_base + DOT_MARGIN, x_base + 1 - DOT_MARGIN)),
    y = list(runif(Freq, y_base + DOT_MARGIN, y_base + 1 - DOT_MARGIN))
  ) |>
  tidyr::unnest(c(x, y)) |>
  ungroup()


# 2. Accuracy
accuracy <- sum(diag(conf_mat)) / sum(conf_mat)

# 3. Helper df for the big counts inside tiles
tmp2 <- as.data.frame(as.table(conf_mat))
names(tmp2) <- c("Predicted", "Actual", "Freq")

label_df <- tmp2 |>
  mutate(
    x = (as.integer(factor(Actual,   levels = actual_levels)) - 1) + 0.25,
    y = (n_class - as.integer(factor(Predicted, levels = pred_levels))) + 0.75
  )

# 4. Draw the confusion-matrix plot
ggplot(cell_df, aes(x, y)) +
  geom_point(aes(color = Correct),
             size  = POINT_SIZE,
             alpha = POINT_ALPHA) +
  scale_color_manual(
    values = c("Correct" = DOT_COLOR_CORRECT, "Wrong" = DOT_COLOR_WRONG),
    guide = "none"
  ) +
  geom_text(data = label_df,
            aes(label = Freq),
            size  = COUNT_LABEL_SIZE,
            hjust = 0, vjust = 1) +
  annotate("segment", x = 0, xend = n_class, y = 0, yend = 0,
               linewidth = AXIS_LINE_WIDTH, colour = AXIS_LINE_COLOR) +
  annotate("segment", x = 0, xend = 0, y = 0, yend = n_class,
               linewidth = AXIS_LINE_WIDTH, colour = AXIS_LINE_COLOR) +
  coord_equal(expand = 0, clip = "off") +
  labs(
    title    = "Confusion-matrix (unseen data)",
    subtitle = sprintf("Accuracy: %.2f %%  (%d / %d)",
                       accuracy * 100,
                       sum(diag(conf_mat)),
                       sum(conf_mat)),
    x = "Actual Class",
    y = "Predicted Class"
  ) +
  scale_x_continuous(
    breaks = seq_along(actual_levels) - 0.5,
    labels = actual_levels
  ) +
  scale_y_continuous(
    breaks = rev(seq_along(pred_levels)) - 0.5,
    labels = pred_levels
  ) +
  theme_void(base_size = 11) +
  theme(
    axis.title.x = element_text(
      size   = AXIS_TITLE_SIZE, face = "bold",
      margin = ggplot2::margin(t = AXIS_TITLE_MARGIN)),
    axis.title.y = element_text(
      size   = AXIS_TITLE_SIZE, face = "bold", angle = 90,
      margin = ggplot2::margin(r = AXIS_TITLE_MARGIN)),
    axis.text.x  = element_text(
      size = TICK_TEXT_SIZE, vjust = X_TICK_VJUST),
    axis.text.y  = element_text(
      size = TICK_TEXT_SIZE, angle = 90, vjust = 0.5, hjust = 0.5,
      margin = ggplot2::margin(r = Y_TICK_MARGIN_R)),
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5,
                                 margin = ggplot2::margin(t = 6))
  )

ggsave(
  file.path(save_dir_analysis,
            sprintf("Confusion_matrix_%s_vs_%s.pdf", POP_1, POP_0)),
  plot   = last_plot(),   
  device = cairo_pdf,    
  width  = 6, height = 6, units = "in"
)

################################################################
#################### Developing prob distrib ###################
################################################################
print("Developing probability distribution plot...")
# Maps any raw labels (POP_0/POP_1) to "OFFICIAL" labels used in labs
name_map <- c(
  setNames(labs, c(POP_0, POP_1)),  # raw -> OFFICIAL
  setNames(labs, labs)              # OFFICIAL -> OFFICIAL
)

plot_df <- predictions %>%
  mutate(TrueGroup = dplyr::recode(observed_named, !!!name_map, .default = observed_named),
         TrueGroup = factor(TrueGroup, levels = labs))

plot_df$Prob_pos <- plot_df$predicted                 
plot_df$PredGroup <- ifelse(plot_df$Prob_pos > 0.50, 
                            labs[2], labs[1])

# Plot: distribution of P(POP_1)
ggplot(plot_df, aes(x = Prob_pos, fill = TrueGroup)) +
  geom_density(alpha = 0.4) +
  geom_vline(xintercept = 0.50, linetype = "dashed") +
  labs(
    title    = "Predicted probability distribution (unseen data)",
    subtitle = sprintf("Showing P(%s)", labs[2]),
    x        = sprintf("Predicted probability for %s", labs[2]),
    y        = "Density"
  )

# Saving
ggsave(
  file.path(save_dir_analysis,
            sprintf("Probability_density_%s_vs_%s.pdf", labs[2], labs[1])),
  plot   = last_plot(),
  device = cairo_pdf,
  width  = 8, height = 8, units = "in"
)

###################################################################
#################### ROC curve ####################################
###################################################################
print("Developing ROC curve...")
# Builds ROC with POP_1_OFFICIAL as the positive class
roc_obj <- pROC::roc(
  response  = plot_df$TrueGroup,
  predictor = plot_df$Prob_pos,       # <-- was Prob1
  levels    = c(labs[1], labs[2]),    # POP_0 = negative, POP_1 = positive
  na.rm     = TRUE,
  quiet     = TRUE
)

auc_val <- pROC::auc(roc_obj)

# Best threshold
best <- pROC::coords(
  roc_obj, x = "best", best.method = "youden",
  transpose = FALSE,
  ret = c("threshold", "sensitivity", "specificity")
)

# Plot and save
p_roc <- pROC::ggroc(roc_obj, legacy.axes = TRUE) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    title    = sprintf("ROC - %s vs %s", labs[2], labs[1]),
    subtitle = sprintf("AUC = %.3f | Best thr = %.3f | Sens = %.1f%% | Spec = %.1f%%",
                       as.numeric(auc_val),
                       best["threshold"],
                       100 * best["sensitivity"],
                       100 * best["specificity"]),
    x = "1 - Specificity (False Positive Rate)",
    y = "Sensitivity (True Positive Rate)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

print(p_roc)

ggsave(
  file.path(save_dir_analysis,
            sprintf("ROC_curve_%s_vs_%s.pdf", labs[2], labs[1])),
  plot   = p_roc,
  device = cairo_pdf,
  width  = 8, height = 8, units = "in"
)

print("All graphs saved...")
