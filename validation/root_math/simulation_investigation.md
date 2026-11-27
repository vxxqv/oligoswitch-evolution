# Prespecified calibration trigger and additional diagnostic

The initial 4,320-history simulation completed without changing its protocol. The maximum cellwise residual divided by its empirical standard error was 20.1053, exceeding the prespecified investigation trigger. All nine cells above four standard errors concern total counts under exact observations at exit rate 0.05. Pooled residuals remain within 1.04 empirical standard errors. The original result files are retained unchanged.

Inspection before the additional diagnostic suggests a rare-event standard-error failure: the probability of a hidden reversal is very small, and a 240-history cell can contain no realized hidden reversal. Its residuals then consist mainly of small positive conditional expectations. Their observed sample variance fails to include the rare, much larger negative residual that would occur when a hidden reversal is realized. This hypothesis requires checking; the discrepancy is not silently called a pass.

The following additional analysis uses an independent conditional count-variance identity. For an equal-rates CTMC with state-independent exit rate lambda, total tree length L, and fixed observed evidence D,

K(s) = log E[exp(s N) | D] = lambda L (exp(s)-1) + log p(D; lambda exp(s)) - log p(D; lambda).

This follows because multiplying every off-diagonal rate by exp(s) while keeping the original diagonal produces exp(s)Q + lambda(exp(s)-1)I. Therefore K'(0) is the conditional expected total count and K''(0) is its conditional variance. The likelihood in this identity is computed by the independently implemented batch-pruning code. Five-point finite differences at h=0.01 and h=0.005 check numerical convergence. The conditional Monte Carlo standard error of a cell mean is sqrt(sum Var[N_i | D_i])/n. Report both this diagnostic and the original empirical standard error, with no deletion of failed cells. The conditional standardized residual is descriptive; a Gaussian approximation can still be poor in very rare-event cells.

Reconstruct the exact original simulated observations from the frozen seed and verify every realized count and variable-tip flag against the preserved output before computing moments. This diagnostic does not alter the simulation data, fitted rates, or original acceptance thresholds.
