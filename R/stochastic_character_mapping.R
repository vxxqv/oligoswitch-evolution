#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ape)
  library(phytools)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("tree states output seed nsim")
tree <- read.tree(args[[1]])
states <- read.csv(args[[2]], stringsAsFactors = FALSE)
out <- args[[3]]
set.seed(as.integer(args[[4]]))
nsim <- as.integer(args[[5]])
state_vector <- setNames(states$state, states$tip)
state_vector <- state_vector[tree$tip.label]
if (any(is.na(state_vector))) stop("Every tree tip must have one state")
maps <- make.simmap(tree, state_vector, model = "ARD", nsim = nsim, pi = "estimated")
summary_rows <- lapply(seq_along(maps), function(i) {
  transitions <- countSimmap(maps[[i]], message = FALSE)$Tr
  data.frame(draw = i, transition = names(transitions), count = as.numeric(transitions))
})
write.csv(do.call(rbind, summary_rows), out, row.names = FALSE)
