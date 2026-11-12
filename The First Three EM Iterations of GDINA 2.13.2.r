
# ============================================================
# GDINA 2.13.2: THREE-ITERATION EM VERIFICATION
#
# Updated numerical example
# All input matrices are embedded directly in the script.
#
# Outputs:
# 1. Posterior Class-Probability Matrices
# 2. Latent-Class Proportion Vectors
# 3. Item Success-Probability Matrices
# 4. Convergence Checks
# 5. Log-Likelihoods
# 6. Numerical Verification Results
#
# No external data files are required.
# ============================================================


# ============================================================
# STEP 1: CHECK THE GDINA PACKAGE
# ============================================================

if (!requireNamespace("GDINA", quietly = TRUE)) {
  stop("Please install GDINA version 2.13.2.")
}

library(GDINA)

gdina_version <- as.character(
  packageVersion("GDINA")
)

cat("\nGDINA Version:", gdina_version, "\n")

if (gdina_version != "2.13.2") {
  stop("This analysis requires GDINA version 2.13.2.")
}

options(digits = 10)


# ============================================================
# STEP 2: DEFINE ALL INITIAL MATRICES
# ============================================================

# Q-matrix
Q <- matrix(
  c(
    1, 0,
    1, 1
  ),
  nrow = 2,
  byrow = TRUE
)

# Observed Item-Response Matrix
Y <- matrix(
  c(
    1, 0,
    0, 1,
    1, 1,
    1, 1
  ),
  nrow = 4,
  byrow = TRUE
)

# Updated Initial Item Success-Probability Matrix
P0 <- matrix(
  c(
    0.15, 0.85, 0.15, 0.85,
    0.10, 0.40, 0.50, 0.90
  ),
  nrow = 2,
  byrow = TRUE
)

# Initial Latent-Class Proportion Vector
pi0 <- c(
  0.25, 0.25, 0.25, 0.25
)

# Latent Attribute Pattern Matrix
A <- matrix(
  c(
    0, 0,
    1, 0,
    0, 1,
    1, 1
  ),
  nrow = 4,
  byrow = TRUE
)

# Define labels
class_names <- c(
  "(0,0)", "(1,0)", "(0,1)", "(1,1)"
)

rownames(A) <- class_names
colnames(A) <- c("Attribute 1", "Attribute 2")

rownames(Y) <- paste("Examinee", 1:nrow(Y))
colnames(Y) <- paste("Item", 1:ncol(Y))

rownames(P0) <- paste("Item", 1:nrow(P0))
colnames(P0) <- class_names

names(pi0) <- class_names

# Validate input data
stopifnot(
  nrow(Q) == ncol(Y),
  ncol(Q) == ncol(A),
  nrow(P0) == nrow(Q),
  ncol(P0) == nrow(A),
  length(pi0) == nrow(A),
  all(Q %in% c(0, 1)),
  all(Y %in% c(0, 1)),
  all(A %in% c(0, 1)),
  all(rowSums(Q) > 0),
  all(P0 > 0 & P0 < 1),
  all(pi0 > 0),
  abs(sum(pi0) - 1) < 1e-12
)

cat("\n========== INITIAL DATA ==========\n")

cat("\nQ-Matrix:\n")
print(Q)

cat("\nObserved Item-Response Matrix:\n")
print(Y)

cat("\nInitial Item Success-Probability Matrix:\n")
print(P0)

cat("\nInitial Latent-Class Proportion Vector:\n")
print(pi0)

cat("\nLatent Attribute Patterns:\n")
print(A)


# ============================================================
# STEP 3: VERIFY Q-MATRIX COMPATIBILITY
# ============================================================

# Classes with identical required attributes must
# have identical item success probabilities.

get_group_keys <- function(item_id, patterns) {

  required <- which(Q[item_id, ] == 1)

  apply(
    patterns[, required, drop = FALSE],
    1,
    paste0,
    collapse = ""
  )
}

for (j in seq_len(nrow(Q))) {

  groups <- get_group_keys(j, A)

  for (key in unique(groups)) {

    members <- which(groups == key)

    values <- P0[j, members]

    if (max(values) - min(values) > 1e-12) {
      stop("Initial probabilities violate Q-matrix constraints.")
    }
  }
}

cat("\nQ-Matrix Compatibility: PASS\n")


# ============================================================
# STEP 4: PREPARE GDINA INITIAL PARAMETERS
# ============================================================

# Obtain the latent-class order used by GDINA
package_A <- as.matrix(
  GDINA::attributepattern(ncol(Q))
)

make_keys <- function(patterns) {
  apply(patterns, 1, paste0, collapse = "")
}

user_keys <- make_keys(A)
package_keys <- make_keys(package_A)

# Map package classes to user-defined classes
package_to_user <- match(
  package_keys,
  user_keys
)

if (anyNA(package_to_user)) {
  stop("Unable to match latent classes.")
}

# Reorder initial class proportions
package_prior <- as.numeric(
  pi0[package_to_user]
)

# Reorder the item probability matrix
P0_package <- P0[
  ,
  package_to_user,
  drop = FALSE
]

# Construct item-level initial probabilities
package_initials <- lapply(
  seq_len(nrow(Q)),
  function(j) {

    keys <- get_group_keys(j, package_A)

    first_members <- which(
      !duplicated(keys)
    )

    as.numeric(
      P0_package[j, first_members]
    )
  }
)

cat("\n========== PACKAGE INITIALIZATION ==========\n")

cat("\nGDINA Latent Attribute Patterns:\n")
print(package_A)

cat("\nGDINA Initial Item Parameters:\n")
print(package_initials)

cat("\nGDINA Initial Class Proportions:\n")
print(package_prior)


# ============================================================
# STEP 5: DEFINE THE GDINA FITTING FUNCTION
# ============================================================

# Each fit starts from the same initial parameters.
# The maximum EM iteration count is varied from 0 to 3.
#
# Cpp = FALSE selects the R estimation path.

fit_gdina_cycles <- function(number_of_cycles) {

  GDINA::GDINA(
    dat = Y,
    Q = Q,
    model = "GDINA",
    att.dist = "saturated",
    att.prior = package_prior,
    catprob.parm = package_initials,
    mono.constraint = FALSE,
    verbose = 0,

    control = list(
      maxitr = number_of_cycles,
      conv.crit = 0.0001,
      conv.type = c("ip", "mp"),
      lower.p = 0.0001,
      upper.p = 0.9999,
      lower.prior = .Machine$double.eps,
      smallNcorrection = c(0.0005, 0.001),
      randomseed = 123456,
      nstarts = 1,
      Cpp = FALSE
    )
  )
}


# ============================================================
# STEP 6: FIT GDINA FOR 0, 1, 2, AND 3 EM CYCLES
# ============================================================

fits <- vector("list", 4)

for (cycle_id in 0:3) {

  cat(
    "\nRunning GDINA with maxitr =",
    cycle_id,
    "\n"
  )

  fit <- fit_gdina_cycles(cycle_id)

  actual_cycles <- as.integer(
    GDINA::extract(fit, "nitr")
  )

  if (actual_cycles != cycle_id) {
    stop("Unexpected number of EM iterations.")
  }

  fits[[cycle_id + 1]] <- fit
}

# Store fitted models
fit0 <- fits[[1]]
fit1 <- fits[[2]]
fit2 <- fits[[3]]
fit3 <- fits[[4]]

cat("\nAll GDINA fits completed.\n")


# ============================================================
# STEP 7: EXTRACT PACKAGE RESULTS
# ============================================================

extract_gdina_state <- function(fit) {

  # Read GDINA latent-class labels
  labels <- as.character(
    GDINA::extract(fit, "LC.labels")
  )

  user_index <- match(
    user_keys,
    labels
  )

  if (anyNA(user_index)) {
    stop("Latent-class labels do not match.")
  }

  # Extract item success probabilities
  P <- as.matrix(
    GDINA::extract(fit, "LCprob.parm")
  )

  P <- P[
    ,
    user_index,
    drop = FALSE
  ]

  rownames(P) <- rownames(P0)
  colnames(P) <- class_names

  # Extract updated latent-class proportions
  pi <- as.numeric(
    GDINA::extract(fit, "struc.parm")
  )

  pi <- pi[user_index]
  names(pi) <- class_names

  # Extract individual posterior probabilities
  log_posterior <- as.matrix(
    GDINA::extract(fit, "logposterior.i")
  )

  posterior <- exp(log_posterior)

  posterior <- posterior[
    ,
    user_index,
    drop = FALSE
  ]

  rownames(posterior) <- rownames(Y)
  colnames(posterior) <- class_names

  # Extract observed-data log-likelihood
  loglik <- as.numeric(
    GDINA::extract(fit, "logLik")
  )

  # Validate extracted dimensions
  stopifnot(
    identical(dim(P), dim(P0)),
    length(pi) == length(pi0),
    identical(
      dim(posterior),
      c(nrow(Y), nrow(A))
    )
  )

  return(list(
    P = P,
    pi = pi,
    posterior = posterior,
    loglik = loglik
  ))
}

states <- lapply(
  fits,
  extract_gdina_state
)


# ============================================================
# STEP 8: VERIFY THE INITIAL PARAMETERS
# ============================================================

initial_P_error <- max(
  abs(states[[1]]$P - P0)
)

initial_pi_error <- max(
  abs(states[[1]]$pi - pi0)
)

cat("\n========== INITIALIZATION VERIFICATION ==========\n")

cat(sprintf(
  "Initial Item Probability Error: %.12g\n",
  initial_P_error
))

cat(sprintf(
  "Initial Class Proportion Error: %.12g\n",
  initial_pi_error
))

if (initial_P_error > 1e-8 ||
    initial_pi_error > 1e-8) {

  stop("GDINA initial parameters do not match.")
}

cat("Initialization Verification: PASS\n")


# ============================================================
# STEP 9: DEFINE AN INDEPENDENT E-STEP VERIFICATION
# ============================================================

verify_E_step <- function(P, pi) {

  N <- nrow(Y)
  C <- nrow(A)

  # Initialize joint probabilities
  joint <- matrix(
    rep(pi, each = N),
    nrow = N,
    ncol = C
  )

  # Multiply conditional response likelihoods
  for (j in seq_len(ncol(Y))) {

    likelihood <- outer(
      Y[, j],
      P[j, ],
      FUN = function(y, p) {
        ifelse(y == 1, p, 1 - p)
      }
    )

    joint <- joint * likelihood
  }

  # Normalize joint probabilities
  posterior <- sweep(
    joint,
    1,
    rowSums(joint),
    "/"
  )

  rownames(posterior) <- rownames(Y)
  colnames(posterior) <- class_names

  return(posterior)
}


# ============================================================
# STEP 10: DEFINE AN INDEPENDENT M-STEP VERIFICATION
# ============================================================

verify_M_step <- function(posterior) {

  # Update latent-class proportions
  pi_new <- colMeans(posterior)

  # Initialize item success probabilities
  P_new <- matrix(
    NA_real_,
    nrow = nrow(Q),
    ncol = nrow(A),
    dimnames = dimnames(P0)
  )

  # Update each item's probabilities
  for (j in seq_len(nrow(Q))) {

    keys <- get_group_keys(j, A)

    for (key in unique(keys)) {

      members <- which(keys == key)

      # Posterior weights for the latent group
      weights <- rowSums(
        posterior[, members, drop = FALSE]
      )

      # Expected correct-response count
      expected_correct <- sum(
        weights * Y[, j]
      )

      # Expected total-response count
      expected_total <- sum(weights)

      # Apply the configured small-sample correction
      if (expected_total < 0.001) {

        expected_correct <- expected_correct + 0.0005
        expected_total <- expected_total + 0.001
      }

      # Update item success probability
      p <- expected_correct / expected_total

      # Apply the configured probability bounds
      p <- max(
        0.0001,
        min(0.9999, p)
      )

      P_new[j, members] <- p
    }
  }

  return(list(
    P = P_new,
    pi = pi_new
  ))
}


# ============================================================
# STEP 11: VERIFY THE FIRST THREE EM ITERATIONS
# ============================================================

results <- vector("list", 3)

tolerance <- 1e-8
convergence_criterion <- 0.0001

for (iteration_id in 1:3) {

  # Parameters before the current EM update
  state_before <- states[[iteration_id]]

  # Parameters after the current EM update
  state_after <- states[[iteration_id + 1]]

  cat("\n")
  cat("========================================\n")
  cat(sprintf("EM ITERATION %d\n", iteration_id))
  cat("========================================\n")


  # ----------------------------------------------------------
  # E-STEP: GDINA PACKAGE OUTPUT
  # ----------------------------------------------------------

  posterior_package <- state_before$posterior

  cat("\nE-STEP\n")

  cat("\nPosterior Class-Probability Matrix:\n")
  print(round(posterior_package, 8))

  cat("\nPosterior Row Sums:\n")
  print(round(rowSums(posterior_package), 8))


  # ----------------------------------------------------------
  # E-STEP: INDEPENDENT VERIFICATION
  # ----------------------------------------------------------

  posterior_manual <- verify_E_step(
    state_before$P,
    state_before$pi
  )

  E_error <- max(
    abs(posterior_package - posterior_manual)
  )

  cat("\nE-STEP VERIFICATION\n")

  cat(sprintf(
    "Maximum Posterior Difference: %.12g\n",
    E_error
  ))


  # ----------------------------------------------------------
  # M-STEP: GDINA PACKAGE OUTPUT
  # ----------------------------------------------------------

  P_package <- state_after$P
  pi_package <- state_after$pi

  cat("\nM-STEP\n")

  cat("\nLatent-Class Proportion Vector:\n")
  print(round(pi_package, 8))

  cat("\nItem Success-Probability Matrix:\n")
  print(round(P_package, 8))


  # ----------------------------------------------------------
  # M-STEP: INDEPENDENT VERIFICATION
  # ----------------------------------------------------------

  M_manual <- verify_M_step(
    posterior_package
  )

  P_error <- max(
    abs(P_package - M_manual$P)
  )

  pi_error <- max(
    abs(pi_package - M_manual$pi)
  )

  cat("\nM-STEP VERIFICATION\n")

  cat(sprintf(
    "Maximum Item Probability Difference: %.12g\n",
    P_error
  ))

  cat(sprintf(
    "Maximum Class Proportion Difference: %.12g\n",
    pi_error
  ))


  # ----------------------------------------------------------
  # CONVERGENCE CHECK
  # ----------------------------------------------------------

  item_change <- max(
    abs(P_package - state_before$P)
  )

  proportion_change <- max(
    abs(pi_package - state_before$pi)
  )

  maximum_change <- max(
    item_change,
    proportion_change
  )

  converged <- (
    maximum_change < convergence_criterion
  )

  cat("\nCONVERGENCE CHECK\n")

  cat(sprintf(
    "Maximum Item Probability Change: %.8f\n",
    item_change
  ))

  cat(sprintf(
    "Maximum Class Proportion Change: %.8f\n",
    proportion_change
  ))

  cat(sprintf(
    "Maximum Parameter Change: %.8f\n",
    maximum_change
  ))

  cat("Converged:", converged, "\n")


  # ----------------------------------------------------------
  # LOG-LIKELIHOOD
  # ----------------------------------------------------------

  cat("\nOBSERVED-DATA LOG-LIKELIHOOD\n")

  cat(sprintf(
    "Before Update: %.10f\n",
    state_before$loglik
  ))

  cat(sprintf(
    "After Update:  %.10f\n",
    state_after$loglik
  ))


  # ----------------------------------------------------------
  # NUMERICAL VERIFICATION
  # ----------------------------------------------------------

  verification_pass <- all(
    is.finite(c(E_error, P_error, pi_error))
  ) &&
    E_error < tolerance &&
    P_error < tolerance &&
    pi_error < tolerance

  status <- if (verification_pass) {
    "PASS"
  } else {
    "FAIL"
  }

  cat("\nNUMERICAL VERIFICATION\n")
  cat("Status:", status, "\n")


  # Store the iteration results
  results[[iteration_id]] <- list(
    posterior = posterior_package,
    P = P_package,
    pi = pi_package,
    E_error = E_error,
    P_error = P_error,
    pi_error = pi_error,
    item_change = item_change,
    proportion_change = proportion_change,
    maximum_change = maximum_change,
    converged = converged,
    verification = status,
    loglik = state_after$loglik
  )

  if (!verification_pass) {
    warning(
      sprintf(
        "Numerical verification failed at iteration %d.",
        iteration_id
      )
    )
  }
}


# ============================================================
# STEP 12: CREATE GLOBAL RESULT VARIABLES
# ============================================================

# Posterior Class-Probability Matrices
posterior1 <- results[[1]]$posterior
posterior2 <- results[[2]]$posterior
posterior3 <- results[[3]]$posterior

# Item Success-Probability Matrices
P1 <- results[[1]]$P
P2 <- results[[2]]$P
P3 <- results[[3]]$P

# Latent-Class Proportion Vectors
pi1 <- results[[1]]$pi
pi2 <- results[[2]]$pi
pi3 <- results[[3]]$pi


# ============================================================
# STEP 13: GENERATE THE FINAL SUMMARY
# ============================================================

pi_summary <- rbind(
  Initial = pi0,
  Iteration_1 = pi1,
  Iteration_2 = pi2,
  Iteration_3 = pi3
)

convergence_summary <- data.frame(
  Iteration = 1:3,

  Item_Change = vapply(
    results,
    function(x) x$item_change,
    numeric(1)
  ),

  Proportion_Change = vapply(
    results,
    function(x) x$proportion_change,
    numeric(1)
  ),

  Maximum_Change = vapply(
    results,
    function(x) x$maximum_change,
    numeric(1)
  ),

  Converged = vapply(
    results,
    function(x) x$converged,
    logical(1)
  )
)

verification_summary <- data.frame(
  Iteration = 1:3,

  E_step_Error = vapply(
    results,
    function(x) x$E_error,
    numeric(1)
  ),

  Item_Parameter_Error = vapply(
    results,
    function(x) x$P_error,
    numeric(1)
  ),

  Class_Proportion_Error = vapply(
    results,
    function(x) x$pi_error,
    numeric(1)
  ),

  Verification = vapply(
    results,
    function(x) x$verification,
    character(1)
  )
)

loglik_summary <- data.frame(
  Iteration = 0:3,

  Log_Likelihood = vapply(
    states,
    function(x) x$loglik,
    numeric(1)
  )
)


# ============================================================
# STEP 14: DISPLAY ALL RESULTS
# ============================================================

cat("\n========================================\n")
cat("FINAL GDINA 2.13.2 RESULTS\n")
cat("========================================\n")

cat("\nPOSTERIOR MATRIX - ITERATION 1\n")
print(round(posterior1, 8))

cat("\nPOSTERIOR MATRIX - ITERATION 2\n")
print(round(posterior2, 8))

cat("\nPOSTERIOR MATRIX - ITERATION 3\n")
print(round(posterior3, 8))

cat("\nLATENT-CLASS PROPORTION SUMMARY\n")
print(round(pi_summary, 8))

cat("\nITEM SUCCESS PROBABILITIES - ITERATION 1\n")
print(round(P1, 8))

cat("\nITEM SUCCESS PROBABILITIES - ITERATION 2\n")
print(round(P2, 8))

cat("\nITEM SUCCESS PROBABILITIES - ITERATION 3\n")
print(round(P3, 8))

cat("\nCONVERGENCE SUMMARY\n")
print(convergence_summary, row.names = FALSE)

cat("\nNUMERICAL VERIFICATION SUMMARY\n")
print(verification_summary, row.names = FALSE)

cat("\nLOG-LIKELIHOOD SUMMARY\n")
print(loglik_summary, row.names = FALSE)


# ============================================================
# STEP 15: VERIFY THE FINAL STATUS
# ============================================================

all_verified <- all(
  verification_summary$Verification == "PASS"
)

cat("\nOVERALL VERIFICATION STATUS\n")

if (all_verified) {
  cat("All three EM iterations verified: PASS\n")
} else {
  cat("At least one EM iteration requires review: FAIL\n")
}

cat("\nREPRODUCIBILITY INFORMATION\n")

cat(
  "GDINA Version:",
  as.character(packageVersion("GDINA")),
  "\n"
)

cat("R Version:", R.version.string, "\n")

cat("Model: GDINA\n")
cat("Attribute Distribution: saturated\n")
cat("Monotonicity Constraint: FALSE\n")
cat("Convergence Criterion: 0.0001\n")
cat("Convergence Types: ip, mp\n")
cat("C++ Acceleration: FALSE\n")

cat("\nEND OF ANALYSIS\n")
