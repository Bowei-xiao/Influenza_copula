library('foreach')
library('doParallel')
library('data.table')
library('dplyr')      
library('tidyr')
registerDoParallel(cores = 20)
source('utils.R')

args = commandArgs(trailingOnly = TRUE)
job_id = as.integer(args[1])
# here the plan is we submit 200 jobs, each job run 50 genes, then we don't need to bother using foreach
N_JOBS = 200
OUTPUT_DIR = './permutation_intermediate_results_forPvals'

final_inference=fread("Step1_Results_allgenes_lm_copula_inferences.csv",stringsAsFactors=F)
final_theta=fread("Step1_Results_allgenes_Theta_covar.csv",stringsAsFactors=F)
setkey(final_theta, GeneID, DataType)
step2_prefix='Step2_Results_allgenes'

# sort final_theta (by ID) after filtering for phase 1 data
df_theta_byInd=final_theta[Phase == "Phase1",]
setkeyv(df_theta_byInd, c("GeneID", "DataType", "individual"))

# pre-process inference file
df_step1_stats = process_step1_stats(as.data.frame(final_inference))

unique_theta_pairs = unique(df_theta_byInd[, .(GeneID, DataType)])
df_step2 = df_step1_stats %>% inner_join(unique_theta_pairs, by = c("GeneID", "DataType"))

total_genes = nrow(unique_theta_pairs)
# split jobs
chunk_size = ceiling(total_genes / N_JOBS)
start_idx = ((job_id - 1) * chunk_size) + 1
end_idx = min(job_id * chunk_size, total_genes)

gene_chunk_list=df_step2[start_idx:end_idx, ]

# we need to use matrix operation
## observed result took 30 mins to finish. And assume we need 10k permutation
## SO instead of looping through genes then loop through permutations, we do pre-calculations for the fixed parts and record it for 100 jobs

# permutation plan:
## 1) fit Y ~ P + E , record Y_hat and epsilon. 
## 2) Permute epsilon across individuals and within individuals (keep the paired design), you can eps_p
## 3) calculate Y_p = Y_hat + eps_p
## 4) fit Y_p ~ P + E + theta_hat, Get p2_p for theta_hat and store it.
## 5) After all permutations (n=10k) count #(p2_p<=p2_obs)/10000.

# mainly we saved time by getting permuted indices in on go instead of actually shuflling many times.
# Then we took advantage of matrix multiplications


run_permutation_matrix=function(gene_id, data_type, dt_sub, p1_val,n_perms = 10000,seed=1020){
  set.seed(seed)
  

  # first split singletons and pairs
  dt_sub[, Root_Ind := sub("_(Flu|NI)$", "", individual)]
  dt_sub[, Ind_Count := .N, by = Root_Ind]
  # here we sort the IDs in the following orders:
  # Group 1: Pairs (Count == 2)
  # Group 2: Singleton NI (Count == 1 & is NI)
  # Group 3: Singleton Flu (Count == 1 & is Flu)
  dt_sub[, Group_ID := fcase(
    Ind_Count == 2, 1,
    Ind_Count == 1 & grepl("_NI$", individual), 2,
    Ind_Count == 1 & grepl("_Flu$", individual), 3
  )]
  setkeyv(dt_sub, c("Group_ID", "Root_Ind", "individual"))
  # count by group
  n_pairs = sum(dt_sub$Group_ID == 1, na.rm=TRUE) / 2
  n_sing_ni = sum(dt_sub$Group_ID == 2, na.rm=TRUE)
  n_sing_flu = sum(dt_sub$Group_ID == 3, na.rm=TRUE)
  
  # extract values from df_sub 
  y_vec = dt_sub$RNA_seq_log_std
  p_vec = dt_sub$promoter_log_std
  e_vec = dt_sub$enhancer_log_std
  theta_vec = dt_sub$Theta_Hat

  n = length(y_vec)
  # first calculate observed
  X_full = cbind(1, p_vec, e_vec, theta_vec)
  qr_full = qr(X_full)
  if (qr_full$rank < ncol(X_full)) {return(NULL) }
  # beta
  beta_obs = qr.coef(qr_full, y_vec)
  # se (df = n-1-3)
  resid_obs = qr.resid(qr_full, y_vec)
  sigma2_obs = sum(resid_obs^2) / (n - 4)
  cov_unscaled = chol2inv(qr.R(qr_full))
  se_theta_obs = sqrt(sigma2_obs * cov_unscaled[4, 4])
  # p-val
  t_obs = beta_obs[4] / se_theta_obs
  p_obs = 2 * pt(-abs(t_obs), df = n - 4)

  # Now permutation steps
  # step1: fit baseline
  X_base = cbind(1, p_vec, e_vec)
  qr_base = qr(X_base)
  beta_base = qr.coef(qr_base, y_vec)
  y_hat0 = qr.fitted(qr_base, y_vec)
  # get r_0 for permutation
  r_0 = qr.resid(qr_base, y_vec)
  # if NA exists after the qr protection, then it will screw up the refit later.
  if (anyNA(y_hat0) || anyNA(r_0)) return(NULL)
  # step2: permutation. Across individual and within individual
  ## first get a pool of ids (ignore _NI/Flu suffix), reshuffle them then decide randomly whether to flip within the same ID
  R_perm_mat = matrix(NA, nrow = n, ncol = n_perms)

  # G1: Pairs (1 to 2*n_pairs)
  idx_pairs = if(n_pairs > 0) 1:(2 * n_pairs) else integer(0)
  # G2: Singleton NI (Starts after pairs)
  start_ni = length(idx_pairs) + 1
  idx_ni = if(n_sing_ni > 0) start_ni:(start_ni + n_sing_ni - 1) else integer(0)
  # G3: Singleton Flu (Starts after NI)
  start_flu = start_ni + length(idx_ni)
  idx_flu = if(n_sing_flu > 0) start_flu:(start_flu + n_sing_flu - 1) else integer(0)
  
  # Pre-calc pair order
  seq_pairs = if(n_pairs > 0) 1:n_pairs else integer(0)
  # we get all the permuted epislon here (called r)
  for(b in 1:n_perms) {
    perm_pairs = integer(0)
    if(n_pairs > 0) {
      # shuffles ID, then fill in 2* (for NI/flu)
      pair_ord = seq_pairs[sample.int(length(seq_pairs))]
      new_idx = as.vector(rbind(2*pair_ord - 1, 2*pair_ord))
      
      # flip to decide whether to flip within the same sample
      do_swap = sample(c(0, 1), n_pairs, replace = TRUE)
      swap_mask = rep(do_swap, each = 2)
      
      direction = 1 - 2*(new_idx %% 2 == 0)
      # new index (this includes 0 i.e don't swap)
      perm_pairs = new_idx + (swap_mask * direction)
    }
    perm_ni = if(n_sing_ni > 0) idx_ni[sample.int(length(idx_ni))] else integer(0)
    perm_flu = if(n_sing_flu > 0) idx_flu[sample.int(length(idx_flu))] else integer(0)
    # combine all indices
    final_idx = c(perm_pairs, perm_ni, perm_flu)
    R_perm_mat[, b] = r_0[final_idx]
  }

  # step3: get Y_p
  Y_perm_mat = as.vector(y_hat0) + R_perm_mat
  # step4: re-fit
  ## Uses matrix operations (since it's OLS, we use analytic form instead of fit lm())
  # get beta
  H_all = backsolve(qr.R(qr_full), t(qr.Q(qr_full)))
  Beta_all = H_all %*% Y_perm_mat
  
  # get error
  Y_pred_all = X_full %*% Beta_all
  E_mat = Y_perm_mat - Y_pred_all
  # get se
  RSS_vec = colSums(E_mat^2)
  V_theta = cov_unscaled[4, 4] 
  Sigma2_vec = RSS_vec / (n - 4)
  SE_perm_vec = sqrt(Sigma2_vec * V_theta)
  # get t-stat and then p-val
  T_perm_vec = Beta_all[4, ] / SE_perm_vec
  P_perm_vec = 2 * pt(-abs(T_perm_vec), df = n - 4)
  # lastly get p-max
  P_Max_perm_vec = pmax(p1_val, P_perm_vec)
  # output
  raw_dt = data.table(
      GeneID = gene_id,
      DataType = data_type,
      Perm_ID = 1:n_perms,
      Beta_Perm = as.vector(Beta_all[4, ]),
      SE_Perm = SE_perm_vec,
      T_Perm = T_perm_vec,
      P2_Perm = P_perm_vec,
      P_Max_Perm = P_Max_perm_vec
    )
  # this is true observed result (permID=0)
  obs_row = data.table(
    GeneID = gene_id,
    DataType = data_type,
    Perm_ID = 0,
    Beta_Perm = beta_obs[4],
    SE_Perm = se_theta_obs,
    T_Perm = t_obs,
    P2_Perm = p_obs,
    P_Max_Perm = max(p1_val, p_obs)
  )
  return(rbind(obs_row, raw_dt))
}


# now run this for all the genes subtracted
results_list = lapply(1:nrow(gene_chunk_list), function(i) {
  
  gid = gene_chunk_list$GeneID[i]
  dtype = gene_chunk_list$DataType[i]
  p1 = gene_chunk_list$P_Val_Adj_Step1[i] 
  
  # Subset & Sort
  dt_sub = df_theta_byInd[.(gid, dtype), nomatch=0]
  
  if(nrow(dt_sub) > 0) {
    res = run_permutation_matrix(
      gene_id = gid,
      data_type = dtype,
      dt_sub=dt_sub,
      p1_val = p1
    )
    return(res)
  } else {
    return(NULL)
  }
})

results_list = results_list[!sapply(results_list, is.null)]

if(length(results_list) > 0) {
  job_results = rbindlist(results_list)
  outfile = file.path(OUTPUT_DIR, paste0("Perm_Results_Job_", job_id, ".csv"))
  fwrite(job_results, outfile)
  print(paste("Saved", nrow(job_results)/10001, "genes."))
} else {
  print("No valid genes in this chunk.")
}



if (F){
  # this is post summary after all the permutations has been calculated
  library(data.table)
  library(dplyr)
  library(ggplot2)

  input_dir = "./permutation_intermediate_results_forPvals/"
  files = list.files(input_dir, pattern = "Perm_Results_Job_.*\\.csv", full.names = TRUE)

  process_file = function(f) {
    # Load raw chunk
    dt = fread(f)
    
    # Calculate Empirical P-Value 
    # (#(Perm <= Obs) + 1) / (N_Perms + 1)

    summary_dt = dt[, .(
      # Extract the original observed P-value 
      Obs_Asymptotic_P = P_Max_Perm[Perm_ID == 0],
      # Count numerator
      Empirical_P = (sum(P_Max_Perm[Perm_ID != 0] <= P_Max_Perm[Perm_ID == 0]) + 1) / (sum(Perm_ID != 0) + 1),
      N_Perms = sum(Perm_ID != 0)
    ), by = .(GeneID, DataType)]
    
    return(summary_dt)
  }

  results_list = lapply(files, process_file)
  final_results = rbindlist(results_list)
  
  final_results[, FDR_Empirical := p.adjust(Empirical_P, method = "BH")]
  final_results[, FDR_observed := p.adjust(Obs_Asymptotic_P, method = "BH")]

  # plots
  # first p-value empirical vs observed
  p1 = ggplot(final_results, aes(x = -log10(Obs_Asymptotic_P), y = -log10(Empirical_P))) +
    geom_point(alpha = 0.3, size = 1) +
    geom_abline(intercept = 0, slope = 1, color = "red", linetype = "dashed") +
    theme_minimal() +
    labs(title = "Validation: observed vs Empirical P-values",
        x = "-log10(Original observed P)",
        y = "-log10(Permutation Empirical P)")

  ggsave("Step3_checkPvals_Compare_observe_empirical.png", p1, width = 6, height = 6,bg='white')


  n = nrow(final_results)
  final_results = final_results[order(Empirical_P)]
  final_results[, Expected_P := (1:.N) / (n + 1)] 

  p2 = ggplot(final_results, aes(x = -log10(Expected_P), y = -log10(Empirical_P))) +
    geom_point(size = 1) +
    geom_abline(intercept = 0, slope = 1, color = "red") +
    theme_minimal() +
    labs(title = "QQ Plot: Empirical P-values",
        x = "Expected -log10(P)",
        y = "Observed -log10(P)")

  ggsave("Step3_checkPvals_qqplot_EmpiricalP.png", p2, width = 6, height = 6,bg='white')
}