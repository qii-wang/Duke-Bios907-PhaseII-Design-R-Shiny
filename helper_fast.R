library(parallel)
library(doParallel)
library(foreach)


###############################################################################
#  Efficient exact implementation of your two-stage design functions
#  Written to maintain full exactness while eliminating high-dimensional grids.
#
#  Key idea:
#   - Replace 4D enumeration over (x11, x12, x21, x22) with 1D convolutions
#     for the stage-wise total successes:
#         s1 = x11 + x12     (stage 1 total)
#         s2 = x21 + x22     (stage 2 total)
#   - Use exact pmfs of s1 and s2 obtained by convolving component binomial pmfs
#   - Compute conditional error and power by summing tail probabilities
#     over s1 > a1 and s1 + s2 > a
###############################################################################


#-------------------------------------------------------------
# Helper function: convolution of two probability mass functions
#-------------------------------------------------------------
# Given two discrete pmfs (p, q) over counts 0:(length-1),
# returns the pmf of their sum (support 0:(length(p)+length(q)-1)).
# This is mathematically exact (same as expand.grid with x+y).
#-------------------------------------------------------------
conv_pmf <- function(p, q) {
  np <- length(p); nq <- length(q)
  res <- numeric(np + nq - 1)
  for (i in seq_len(np)) {
    # Add contribution of p[i] * q for sum indices (i-1) + (0:(nq-1))
    res[i:(i + nq - 1)] <- res[i:(i + nq - 1)] + p[i] * q
  }
  res
}


#-------------------------------------------------------------
# Compute conditional Type-I error and power given pmfs of s1 and s2
#-------------------------------------------------------------
# Arguments:
#   pmf_s1_0, pmf_s2_0 : pmfs under the null hypothesis
#   pmf_s1_a, pmf_s2_a : pmfs under the alternative
#   a1 : rejection cutoff for stage 1
#   a  : final rejection cutoff for the combined total
#
# Returns:
#   list(cond_e1 = conditional Type-I error, cond_pow = conditional power)
#-------------------------------------------------------------
cal_cond_from_pmfs <- function(pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1, a) {
  max_s1 <- length(pmf_s1_0) - 1
  max_s2 <- length(pmf_s2_0) - 1
  if(a1 >= max_s1 | a >= max_s1 + max_s2) return(list(cond_e1 = 0, cond_pow = 0))
  grid_df = expand.grid(s1=(a1+1):max_s1,s2=max(a-max_s1+1,0):max_s2)
  grid_df = grid_df[grid_df$s1 + grid_df$s2 > a, ]
  idx1 = grid_df$s1+1
  idx2 = grid_df$s2+1
  cond_e1 = sum(pmf_s1_0[idx1] * pmf_s2_0[idx2])
  cond_pow = sum(pmf_s1_a[idx1] * pmf_s2_a[idx2])
  
  list(cond_e1 = cond_e1, cond_pow = cond_pow)
}


#-------------------------------------------------------------
# Given pmfs for s1 and s2, find smallest a ≥ a1 such that cond_e1 ≤ alpha
#-------------------------------------------------------------
find_a_given_pmfs <- function(alpha, pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1) {
  n1 <- length(pmf_s1_0) - 1
  n2 <- length(pmf_s2_0) - 1
  a_values <- seq.int(a1, n1 + n2 - 1)
  for (a in a_values) {
    res <- cal_cond_from_pmfs(pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1, a)
    if (res$cond_e1 <= alpha) {
      return(list(a = a, cond_e1 = res$cond_e1, cond_pow = res$cond_pow))
    }
  }
  return(NULL)
}


#-------------------------------------------------------------
# Compute marginal Type-I error, power, and expected sample size
#-------------------------------------------------------------
# Equivalent to your cal_marg_e_all_cond_e_en(), but exact & faster.
# - Loops over (m11, m21) combinations
# - Computes conditional quantities via convolution instead of grids
#-------------------------------------------------------------
cal_marg_e_all_cond_e_en_fast <- function(alpha, n1, n2, p01, p02, pa1, pa2, gam1) {
  marg_e1 <- 0      # marginal type-I error
  marg_pow <- 0     # marginal power
  total_cells <- (n1 + 1) * (n2 + 1)
  all_cond_e <- vector("list", total_cells)
  
  # Precompute binomial weights for stage-1 and stage-2 cluster allocations
  db_m11_gam1 <- dbinom(0:n1, n1, gam1)
  db_m21_gam1 <- dbinom(0:n2, n2, gam1)
  
  pet <- 0          # probability of early termination (stage 1 stop)
  idx <- 1L         # list index tracker
  
  for (m11 in 0:n1) {
    m12 <- n1 - m11
    
    # Stage-1 pmfs under null/alt
    p11_0 <- dbinom(0:m11, m11, p01); p12_0 <- dbinom(0:m12, m12, p02)
    p11_a <- dbinom(0:m11, m11, pa1); p12_a <- dbinom(0:m12, m12, pa2)
    pmf_s1_0 <- conv_pmf(p11_0, p12_0)
    pmf_s1_a <- conv_pmf(p11_a, p12_a)
    
    # Stage-1 rejection boundary
    a1 <- floor(m11 * p01 + m12 * p02)
    
    # PET: probability of early rejection
    cond_pet <- if (a1 >= 0) sum(pmf_s1_0[1:(min(length(pmf_s1_0), a1 + 1))]) else 0
    pet <- pet + cond_pet * db_m11_gam1[m11 + 1]
    
    for (m21 in 0:n2) {
      m22 <- n2 - m21
      
      # Stage-2 pmfs
      p21_0 <- dbinom(0:m21, m21, p01); p22_0 <- dbinom(0:m22, m22, p02)
      p21_a <- dbinom(0:m21, m21, pa1); p22_a <- dbinom(0:m22, m22, pa2)
      pmf_s2_0 <- conv_pmf(p21_0, p22_0)
      pmf_s2_a <- conv_pmf(p21_a, p22_a)
      
      # Find final rejection boundary a
      res <- find_a_given_pmfs(alpha, pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1)
      if (is.null(res)) {
        stop(sprintf("No 'a' found with cond_e1 <= alpha for m11=%d, m21=%d.", m11, m21))
      }
      
      cond_e1 <- res$cond_e1
      cond_pow <- res$cond_pow
      
      # Weighted accumulation using binomial probabilities of (m11, m21)
      weight <- db_m11_gam1[m11 + 1] * db_m21_gam1[m21 + 1]
      marg_e1 <- marg_e1 + cond_e1 * weight
      marg_pow <- marg_pow + cond_pow * weight
      
      all_cond_e[[idx]] <- data.frame(
        m11 = m11, m12 = m12, m21 = m21, m22 = m22,
        a1 = a1, a = res$a, cond_e1 = cond_e1, cond_pow = cond_pow
      )
      idx <- idx + 1L
    }
  }
  
  # Expected sample size
  EN <- n1 * pet + (n1 + n2) * (1 - pet)
  
  list(
    marg_e1 = marg_e1,
    marg_pow = marg_pow,
    all_cond_e = do.call(rbind, all_cond_e),
    EN = EN
  )
}

###############################################################################
#  Efficient exact implementation of your two-stage design functions
#  Written to maintain full exactness while eliminating high-dimensional grids.
#
#  Key idea:
#   - Replace 4D enumeration over (x11, x12, x21, x22) with 1D convolutions
#     for the stage-wise total successes:
#         s1 = x11 + x12     (stage 1 total)
#         s2 = x21 + x22     (stage 2 total)
#   - Use exact pmfs of s1 and s2 obtained by convolving component binomial pmfs
#   - Compute conditional error and power by summing tail probabilities
#     over s1 > a1 and s1 + s2 > a
###############################################################################


#-------------------------------------------------------------
# Helper function: convolution of two probability mass functions
#-------------------------------------------------------------
# Given two discrete pmfs (p, q) over counts 0:(length-1),
# returns the pmf of their sum (support 0:(length(p)+length(q)-1)).
# This is mathematically exact (same as expand.grid with x+y).
#-------------------------------------------------------------
conv_pmf <- function(p, q) {
  np <- length(p); nq <- length(q)
  res <- numeric(np + nq - 1)
  for (i in seq_len(np)) {
    # Add contribution of p[i] * q for sum indices (i-1) + (0:(nq-1))
    res[i:(i + nq - 1)] <- res[i:(i + nq - 1)] + p[i] * q
  }
  res
}


#-------------------------------------------------------------
# Compute conditional Type-I error and power given pmfs of s1 and s2
#-------------------------------------------------------------
# Arguments:
#   pmf_s1_0, pmf_s2_0 : pmfs under the null hypothesis
#   pmf_s1_a, pmf_s2_a : pmfs under the alternative
#   a1 : rejection cutoff for stage 1
#   a  : final rejection cutoff for the combined total
#
# Returns:
#   list(cond_e1 = conditional Type-I error, cond_pow = conditional power)
#-------------------------------------------------------------
cal_cond_from_pmfs <- function(pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1, a) {
  max_s1 <- length(pmf_s1_0) - 1
  max_s2 <- length(pmf_s2_0) - 1
  if(a1 >= max_s1 | a >= max_s1 + max_s2) return(list(cond_e1 = 0, cond_pow = 0))
  grid_df = expand.grid(s1=(a1+1):max_s1,s2=max(a-max_s1+1,0):max_s2)
  grid_df = grid_df[grid_df$s1 + grid_df$s2 > a, ]
  idx1 = grid_df$s1+1
  idx2 = grid_df$s2+1
  cond_e1 = sum(pmf_s1_0[idx1] * pmf_s2_0[idx2])
  cond_pow = sum(pmf_s1_a[idx1] * pmf_s2_a[idx2])
  
  list(cond_e1 = cond_e1, cond_pow = cond_pow)
}


#-------------------------------------------------------------
# Given pmfs for s1 and s2, find smallest a ≥ a1 such that cond_e1 ≤ alpha
#-------------------------------------------------------------
find_a_given_pmfs <- function(alpha, pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1) {
  n1 <- length(pmf_s1_0) - 1
  n2 <- length(pmf_s2_0) - 1
  a_values <- seq.int(a1, n1 + n2 - 1)
  for (a in a_values) {
    res <- cal_cond_from_pmfs(pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1, a)
    if (res$cond_e1 <= alpha) {
      return(list(a = a, cond_e1 = res$cond_e1, cond_pow = res$cond_pow))
    }
  }
  return(NULL)
}


#-------------------------------------------------------------
# Compute marginal Type-I error, power, and expected sample size
#-------------------------------------------------------------
# Equivalent to your cal_marg_e_all_cond_e_en(), but exact & faster.
# - Loops over (m11, m21) combinations
# - Computes conditional quantities via convolution instead of grids
#-------------------------------------------------------------
cal_marg_e_all_cond_e_en_fast <- function(alpha, n1, n2, p01, p02, pa1, pa2, gam1) {
  marg_e1 <- 0      # marginal type-I error
  marg_pow <- 0     # marginal power
  total_cells <- (n1 + 1) * (n2 + 1)
  all_cond_e <- vector("list", total_cells)
  
  # Precompute binomial weights for stage-1 and stage-2 cluster allocations
  db_m11_gam1 <- dbinom(0:n1, n1, gam1)
  db_m21_gam1 <- dbinom(0:n2, n2, gam1)
  
  pet <- 0          # probability of early termination (stage 1 stop)
  idx <- 1L         # list index tracker
  
  for (m11 in 0:n1) {
    m12 <- n1 - m11
    
    # Stage-1 pmfs under null/alt
    p11_0 <- dbinom(0:m11, m11, p01); p12_0 <- dbinom(0:m12, m12, p02)
    p11_a <- dbinom(0:m11, m11, pa1); p12_a <- dbinom(0:m12, m12, pa2)
    pmf_s1_0 <- conv_pmf(p11_0, p12_0)
    pmf_s1_a <- conv_pmf(p11_a, p12_a)
    
    # Stage-1 rejection boundary
    a1 <- floor(m11 * p01 + m12 * p02)
    
    # PET: probability of early rejection
    cond_pet <- if (a1 >= 0) sum(pmf_s1_0[1:(min(length(pmf_s1_0), a1 + 1))]) else 0
    pet <- pet + cond_pet * db_m11_gam1[m11 + 1]
    
    for (m21 in 0:n2) {
      m22 <- n2 - m21
      
      # Stage-2 pmfs
      p21_0 <- dbinom(0:m21, m21, p01); p22_0 <- dbinom(0:m22, m22, p02)
      p21_a <- dbinom(0:m21, m21, pa1); p22_a <- dbinom(0:m22, m22, pa2)
      pmf_s2_0 <- conv_pmf(p21_0, p22_0)
      pmf_s2_a <- conv_pmf(p21_a, p22_a)
      
      # Find final rejection boundary a
      res <- find_a_given_pmfs(alpha, pmf_s1_0, pmf_s1_a, pmf_s2_0, pmf_s2_a, a1)
      if (is.null(res)) {
        stop(sprintf("No 'a' found with cond_e1 <= alpha for m11=%d, m21=%d.", m11, m21))
      }
      
      cond_e1 <- res$cond_e1
      cond_pow <- res$cond_pow
      
      # Weighted accumulation using binomial probabilities of (m11, m21)
      weight <- db_m11_gam1[m11 + 1] * db_m21_gam1[m21 + 1]
      marg_e1 <- marg_e1 + cond_e1 * weight
      marg_pow <- marg_pow + cond_pow * weight
      
      all_cond_e[[idx]] <- data.frame(
        m11 = m11, m12 = m12, m21 = m21, m22 = m22,
        a1 = a1, a = res$a, cond_e1 = cond_e1, cond_pow = cond_pow
      )
      idx <- idx + 1L
    }
  }
  
  # Expected sample size
  EN <- n1 * pet + (n1 + n2) * (1 - pet)
  
  list(
    marg_e1 = marg_e1,
    marg_pow = marg_pow,
    all_cond_e = do.call(rbind, all_cond_e),
    EN = EN
  )
}


# #-------------------------------------------------------------
# # Main design-search function (exact, annotated)
# #-------------------------------------------------------------
# # Iterates over total sample sizes (n) and stage-1 allocations (n1)
# # Finds designs satisfying:
# #   - Marginal power ≥ 1 - beta
# #   - Type-I error ≤ alpha
# # Among those, keeps one with minimal expected sample size EN.
# #-------------------------------------------------------------
# find_design_marg_ctrl_fast <- function(alpha, my_beta, p01, p02, pa1, pa2, gam1,
#                                         max_n, min_n = 10, progress = NULL) {
#   # Initialize storage for candidate designs
#   cand_n <- integer(0)
#   cand_EN <- numeric(0)
#   cand_n1 <- integer(0)
#   cand_marg_e1 <- numeric(0)
#   cand_marg_pow <- numeric(0)
#   cand_cond_e <- list()
#   
#   total_steps <- max_n - min_n + 1
#   step <- 0
#   # Loop over total sample sizes
#   for (n in seq.int(min_n, max_n)) {
#     step <- step + 1
#     # Update progress bar if available
#     if (!is.null(progress)) {
#       progress$set(value = step / total_steps,
#                    message = paste("Evaluating total n =", n))
#     }
#     best_n1 <- NULL
#     best_marg_e1 <- NULL
#     best_marg_pow <- NULL
#     best_cond_e <- NULL
#     best_EN <- Inf
#     
#     # Try all possible splits (n1, n2)
#     for (n1 in seq_len(n - 1)) {
#       n2 <- n - n1
#       res <- cal_marg_e_all_cond_e_en_fast(alpha, n1, n2, p01, p02, pa1, pa2, gam1)
#       
#       # Check design criteria
#       if (res$marg_pow >= 1 - my_beta) {
#         if (res$EN < best_EN) {
#           best_n1 <- n1
#           best_marg_e1 <- res$marg_e1
#           best_marg_pow <- res$marg_pow
#           best_cond_e <- res$all_cond_e
#           best_EN <- res$EN
#         }
#       }
#     }
#     
#     # Save design if a valid candidate was found
#     if (!is.infinite(best_EN)) {
#       cand_n <- c(cand_n, n)
#       cand_EN <- c(cand_EN, best_EN)
#       cand_n1 <- c(cand_n1, best_n1)
#       cand_marg_e1 <- c(cand_marg_e1, best_marg_e1)
#       cand_marg_pow <- c(cand_marg_pow, best_marg_pow)
#       cand_cond_e <- append(cand_cond_e, list(best_cond_e))
#     }
#   }
#   
#   # Return candidate designs as a structured list
#   list(
#     n = cand_n,
#     EN = cand_EN,
#     n1 = cand_n1,
#     marg_e1 = cand_marg_e1,
#     marg_pow = cand_marg_pow,
#     cond_e = cand_cond_e
#   )
# }


find_design_marg_ctrl_fast_parallel <- function(alpha, my_beta, p01, p02, pa1, pa2, gam1,
                                                max_n, min_n = 10, cl, progress = NULL, 
                                                n_cores = NULL) {
  
  # Determine number of cores to use
  if (is.null(n_cores)) {
    n_cores <- max(1, detectCores() - 1)
  }
  
  # Initialize storage for candidate designs
  cand_n <- integer(0)
  cand_EN <- numeric(0)
  cand_n1 <- integer(0)
  cand_marg_e1 <- numeric(0)
  cand_marg_pow <- numeric(0)
  cand_cond_e <- list()
  
  total_steps <- max_n - min_n + 1
  step <- 0
  
  # Set up parallel backend
  
  clusterExport(cl, c("conv_pmf", "cal_cond_from_pmfs", "find_a_given_pmfs",
                      "cal_marg_e_all_cond_e_en_fast"),
                envir = environment())
  
  # Loop over total sample sizes
  for (n in seq.int(min_n, max_n)) {
    step <- step + 1
    
    # Update progress bar if available
    if (!is.null(progress)) {
      progress$set(value = step / total_steps,
                   message = paste("Evaluating total n =", n))
    }
    
    # Parallelize the inner loop over n1 splits
    n1_values <- seq_len(n - 1)
    
    results_list <- foreach(n1 = n1_values, .packages = "stats", 
                            .combine = "list", .multicombine = TRUE) %dopar% {
                              n2 <- n - n1
                              res <- cal_marg_e_all_cond_e_en_fast(alpha, n1, n2, p01, p02, pa1, pa2, gam1)
                              
                              # Return results in a structured way
                              if (res$marg_pow >= 1 - my_beta) {
                                list(
                                  n1 = n1,
                                  marg_e1 = res$marg_e1,
                                  marg_pow = res$marg_pow,
                                  cond_e = res$all_cond_e,
                                  EN = res$EN,
                                  valid = TRUE
                                )
                              } else {
                                list(
                                  n1 = n1,
                                  EN = Inf,
                                  valid = FALSE
                                )
                              }
                            }
    
    # Find the best design for this n
    best_n1 <- NULL
    best_marg_e1 <- NULL
    best_marg_pow <- NULL
    best_cond_e <- NULL
    best_EN <- Inf
    
    for (res in results_list) {
      if (res$valid && res$EN < best_EN) {
        best_n1 <- res$n1
        best_marg_e1 <- res$marg_e1
        best_marg_pow <- res$marg_pow
        best_cond_e <- res$cond_e
        best_EN <- res$EN
      }
    }
    
    # Save design if a valid candidate was found
    if (!is.infinite(best_EN)) {
      cand_n <- c(cand_n, n)
      cand_EN <- c(cand_EN, best_EN)
      cand_n1 <- c(cand_n1, best_n1)
      cand_marg_e1 <- c(cand_marg_e1, best_marg_e1)
      cand_marg_pow <- c(cand_marg_pow, best_marg_pow)
      cand_cond_e <- append(cand_cond_e, list(best_cond_e))
    }
  }
  
  
  # Return candidate designs as a structured list
  list(
    n = cand_n,
    EN = cand_EN,
    n1 = cand_n1,
    marg_e1 = cand_marg_e1,
    marg_pow = cand_marg_pow,
    cond_e = cand_cond_e
  )
}