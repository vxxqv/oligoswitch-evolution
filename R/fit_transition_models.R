#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(lme4)
  library(nnet)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("features coefficients diagnostics")
d <- read.csv(args[[1]])
required <- c("transition_binary", "transition_class", "family_id", "interface", "geometry", "evolution")
if (!all(required %in% names(d))) stop("Missing required transition columns")
numeric_predictors <- c("interface", "geometry", "evolution")
d[numeric_predictors] <- scale(d[numeric_predictors])
binary_model <- glmer(
  transition_binary ~ interface + geometry + evolution + (1 | family_id),
  family = binomial(), data = d,
  control = glmerControl(optimizer = "bobyqa")
)
multinomial_model <- multinom(
  transition_class ~ interface + geometry + evolution,
  data = d, trace = FALSE
)
binary_table <- data.frame(
  model = "mixed_binary", term = names(fixef(binary_model)),
  class = NA_character_, estimate = unname(fixef(binary_model)), row.names = NULL
)
multi_coef <- coef(multinomial_model)
multi_table <- data.frame(
  model = "multinomial", term = rep(colnames(multi_coef), each = nrow(multi_coef)),
  class = rep(rownames(multi_coef), times = ncol(multi_coef)),
  estimate = as.vector(multi_coef), row.names = NULL
)
write.csv(rbind(binary_table, multi_table), args[[2]], row.names = FALSE)
diagnostics <- data.frame(
  model = c("mixed_binary", "multinomial"),
  AIC = c(AIC(binary_model), AIC(multinomial_model)),
  converged = c(is.null(binary_model@optinfo$conv$lme4$messages), multinomial_model$convergence == 0)
)
write.csv(diagnostics, args[[3]], row.names = FALSE)
