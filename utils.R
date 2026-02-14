library('GJRM')
library('dplyr')
library('tidyr')
library('purrr')
library('stringr')
library('stats')

# helper function to create P/E group name
shorten_label = function(x, type) {
  x = gsub(paste0(" ", type), "", x) 
  x = gsub("Unclassified", "Unclass", x) 
  return(paste0(x, substr(type, 1, 1))) 
}

load_gene_data_split=function(gene_id,pheno=pheno_sub,full_genome_df=allchr_df,p1_ids = phase1_ids) {  
  # load the full genome data and subset to gene
  # then remove samples with NA for RNA seq (Note we don't remove samples with NA in data types yet)
  # subset gene
  gene_raw = full_genome_df %>% filter(gene_name == gene_id)
  
  # wide format then merge with phenotype. Drop samples with missing RNA
  gene_wide = gene_raw %>%
    pivot_wider(names_from = category, values_from = value)
  merged_data = gene_wide %>%
    inner_join(pheno, by = c("individual" = "id")) %>% filter(!is.na(RNA))
  # if no one has any RNA data, early exit
  if(nrow(merged_data) == 0) return(NULL)
  
  # split samples to original 27 and the rest
  df_phase1 = merged_data %>% filter(individual %in% p1_ids)
  df_phase2 = merged_data %>% filter(!individual %in% p1_ids)
  
  all_cols = names(merged_data)
  methy_cols = all_cols[grepl("methy_promoter$|methy_enhancer$", all_cols)]
  # Count columns are the other promoter/enhancer columns (atac, histone) + RNA
  # We exclude methylation from this list
  count_cols = all_cols[grepl("_promoter$|_enhancer$|^RNA$", all_cols) & !grepl("methy", all_cols)]
  
  # treat methylation and chip/atac/rna-seq data differently: other data scale(log(1+x)); methylation: scale(log(1/(1-x)))
  # for age and admixture, just directly scale()
  # Now we have split into df_phase 1 and df_phase2, so the scaling will have to be done 
  
  # now apply transformation for epigenetics
  logit_trans = function(x) {
    x[x > 1] = NA 
    x = pmax(0.001, pmin(0.999, x)) # Clip to avoid Inf
    log(x / (1 - x))
  }
  df_phase1_log = df_phase1 %>%
    mutate(across(all_of(methy_cols), logit_trans, .names = "{.col}_log")) %>%
    mutate(across(all_of(count_cols), ~ log1p(.), .names = "{.col}_log"))
  
  df_phase2_log = df_phase2 %>%
    mutate(across(all_of(methy_cols), logit_trans, .names = "{.col}_log")) %>%
    mutate(across(all_of(count_cols), ~ log1p(.), .names = "{.col}_log"))

  # now standardization. Note the mean and sd for both df_phase1 & 2 will have to come from df_phase1
  cols_to_scale = c(names(df_phase1_log)[grepl("_log$", names(df_phase1_log))], "age", "Admixture")
  # also note there are NA in there. We will not remove it here, since the NA will preserve after transformation. The NA removal happens later
  p1_means = sapply(df_phase1_log[cols_to_scale], mean, na.rm = TRUE)
  p1_sd   = sapply(df_phase1_log[cols_to_scale], sd, na.rm = TRUE)
  # scale (include age and admixture)
  scale_vector = function(vec, col_name, means, sds) {
    if (is.na(means[col_name]) || is.na(sds[col_name]) || sds[col_name] == 0) {
      return(rep(NA, length(vec)))
    }
    return((vec - means[col_name]) / sds[col_name])
  }
  
  df_phase1_std = df_phase1_log %>%
    mutate(across(all_of(cols_to_scale), 
                  ~ scale_vector(., cur_column(), p1_means, p1_sd), 
                  .names = "{.col}_std")) %>%
    rename(AGE_std = age_std, Admixture_std = Admixture_std) %>%
    mutate(pheno_num = ifelse(phenotype == "Flu", 1, 0))
  df_phase2_std = df_phase2_log %>%
    mutate(across(all_of(cols_to_scale), 
                  ~ scale_vector(., cur_column(), p1_means, p1_sd), 
                  .names = "{.col}_std")) %>%
    rename(AGE_std = age_std, Admixture_std = Admixture_std) %>%
    mutate(pheno_num = ifelse(phenotype == "Flu", 1, 0))  
  return(list(phase1 = df_phase1_std, phase2 = df_phase2_std))
}




get_bounds = function(x,c=3) {
  # helper function; calculate IQR, then get bound for outlier (c*IQR)
  q1 = quantile(x, 0.25, na.rm = TRUE)
  q3 = quantile(x, 0.75, na.rm = TRUE)
  iqr = q3 - q1
  lower = q1 - c * iqr  
  upper = q3 + c * iqr  
  return(c(lower, upper))
  }

get_clean_data_gjrm = function(gene_df, dataType) {
  # helper function to find and remove outliers
  # then output cleaned data for modelling fitting
  # select covariate and subset
  col_promoter = paste0(dataType, "_promoter_log_std")
  col_enhancer = paste0(dataType, "_enhancer_log_std")
  
  data_subset_withNA = gene_df %>%
    select(
      individual,
      RNA_seq_log_std  = RNA_log_std, 
      promoter_log_std = all_of(col_promoter), 
      enhancer_log_std = all_of(col_enhancer), 
      AGE_std, Admixture_std, pheno_num
    ) 
  data_subset=data_subset_withNA %>% na.omit() %>% as.data.frame()

  # if no gene is fit, just skip
  if (nrow(data_subset) == 0) {
      return(NULL)
  }

  # remove outliers (using 3*IQR rules)
  pls_b = get_bounds(data_subset$promoter_log_std)
  els_b = get_bounds(data_subset$enhancer_log_std)
  data_clean=data_subset %>% 
    filter(promoter_log_std >= pls_b[1] & promoter_log_std <= pls_b[2]) %>%
    filter(enhancer_log_std >= els_b[1] & enhancer_log_std <= els_b[2])
  
  # Calculate stats
  n_orig = nrow(data_subset)
  n_out  = n_orig - nrow(data_clean)
  
  # Return a list containing the data and the stats
  return(list(
    data = data_clean,
    n_NAsample=nrow(data_subset_withNA)-n_orig,
    n_outliers = n_out,
    n_original = n_orig
  ))
}

fit_gjrm_model=function(data_clean){
    # main function to fit the gjrm model
    # the input is assumed to come from the above function get_clean_data_gjrm(); output model object
    # create necessary formula to run gjrm
    ## mu
    covariates_mu = " ~ AGE_std + Admixture_std + pheno_num"
    eq_promoter_mu = as.formula(paste0("promoter_log_std", covariates_mu))
    eq_enhancer_mu = as.formula(paste0("enhancer_log_std", covariates_mu))
    ## sigma (no assumption, so constant)
    eq_sigma = ~ 1
    ## dependence structure (same covariates)
    eq_theta = as.formula(covariates_mu)
    
    # for 2 responses (pls, els)
    fl = list(eq_promoter_mu, eq_enhancer_mu, eq_sigma, eq_sigma, eq_theta)

    # Naturally you should just call res=gjrm(formula = fl, data = data_clean, model = "B", margins = c("N", "N"))
    # But, there is a bug in their function that it will not be able to find data_clean when calling gjrm() if data_clean is not in global enviornment
    # Somehow wrapping do.call for this function will be able to fix it
    args_list = list(
        formula = fl,
        data    = data_clean, 
        model   = "B",         
        margins = c("N", "N")
    )
    
    # Wrap in tryCatch to handle convergence errors
    res = tryCatch({
        do.call("gjrm", args_list)
    }, error = function(e) {
        print(paste("GJRM Crashed:", e$message))
        return(NULL)
    })
    return(res)
}

extract_gjrm_output=function(res_gjrm, gene_id, dataType,n_miss,n_out,n_orig){
    # input from fit_gjrm_model() object and output its inference summary 
    # load data without outlier and organize output
    gjrm_results = data.frame()
    if (!is.null(res_gjrm)) {
        summ = summary(res_gjrm)
        idx_keep = c(1, 2, 5); names_eq = c("Mean_Promoter", "Mean_Enhancer", "Correlation_PE")
        
        for (i in seq_along(idx_keep)) {
            tbl = summ[[paste0("tableP", idx_keep[i])]]
            if (!is.null(tbl)) {
                tmp = as.data.frame(tbl)
                tmp$Predictor = rownames(tmp)
                tmp$Response  = names_eq[i]
                tmp$Method    = "Copula_GJRM"
                if(ncol(tmp) >= 4) {
                    colnames(tmp)[1:4] = c("Estimate", "StdError", "Statistic", "P_Value")
                    tmp = tmp %>% select(Method, Response, Predictor, Estimate, StdError, P_Value)
                    gjrm_results = rbind(gjrm_results, tmp)
                }
            }
        }
    }
    
    # Add metadata if results exist
    if (nrow(gjrm_results) > 0) {
        gjrm_results$GeneID     = gene_id
        gjrm_results$DataType   = dataType
        gjrm_results$N_miss     = n_miss
        gjrm_results$N_Outliers = n_out
        gjrm_results$N_Obs      = n_orig
    }
    
    return(gjrm_results)
}


predict_theta=function(res_gjrm,clean_df,phase_label){
  # helper function. Load gjrm model object (output from fit_gjrm_model()), make prediction, then create a df with predicted theta stored
  if(is.null(clean_df) || nrow(clean_df) == 0) return(NULL)
  theta_vals = tanh(predict(res_gjrm, eq = 5, newdata = clean_df))
  out = clean_df %>%
        select(individual, RNA_seq_log_std, promoter_log_std, enhancer_log_std, AGE_std, Admixture_std, pheno_num) %>%
        mutate(
            Theta_Hat = theta_vals,
            Phase = phase_label
        )
        
    return(out)
}

run_one_gene_datatype=function(dlist, gene_id, dataType,combined_label){
    # This is the main execution function in step1 for one gene-data type
    # It will output a list including inference and prediction results for lm and for copula.
    # First it split the samples to phase 1 and 2, then
    # Using phase1, fit 3 lm() [3 way interaction for 3 covariates separately] and 1 gjrm() for one gene-data type
    # Based on copula fit, it will also predict theta hat for both phases. 
    # Based on lm fit, it will predict RNA on phase2 data
    # load data and remove outliers
    data_p1 = tryCatch(get_clean_data_gjrm(dlist$phase1, dataType), 
                      error=function(e) NULL)
    data_p2 = tryCatch(get_clean_data_gjrm(dlist$phase2, dataType), 
                      error=function(e) NULL)
    if (is.null(data_p1) || is.null(data_p1$data)) return(NULL)
    
        
    # run gjrm using phase1 data
    mod_gjrm = tryCatch(fit_gjrm_model(data_p1$data), error=function(e) NULL)

    if(is.null(mod_gjrm)) return(NULL)  
    # extract copula info
    res_inference = extract_gjrm_output(
        res_gjrm =mod_gjrm, gene_id=gene_id, dataType=dataType, 
        n_miss=data_p1$n_NAsample, n_out=data_p1$n_outliers, n_orig=data_p1$n_original
    )
    # run 3 lms
    covariates = c("pheno_num", "AGE_std", "Admixture_std")
    lm_predictions_list = list()
    for (covar in covariates) {

        full_formula_str = paste("RNA_seq_log_std ~ promoter_log_std * enhancer_log_std * ", covar)
        lm_mod = lm(as.formula(full_formula_str), data = data_p1$data)
        
        #extract summary coefficientd
        summ_lm = summary(lm_mod)
        all_terms = rownames(summ_lm$coefficients)
        coefs   = summ_lm$coefficients 
        # add labels to distinguish same main effect (i.e. pls/els) in different covariate models
        model_label = paste0("Linear_Model_", sub("_.*", "", covar))

        lm_res = data.frame(
            Method    = model_label,
            Response  = "RNA_Seq",
            Predictor = rownames(coefs),
            Estimate  = coefs[, "Estimate"],
            StdError  = coefs[, "Std. Error"],
            P_Value   = coefs[, "Pr(>|t|)"]
        )
        
        lm_res$GeneID     = gene_id
        lm_res$DataType   = dataType
        lm_res$N_miss     = data_p1$n_NAsample
        lm_res$N_Outliers = data_p1$n_outliers
        lm_res$N_Obs      = data_p1$n_original

        res_inference = rbind(res_inference, lm_res)

        # linear model prediction here
        if(!is.null(data_p2) && !is.null(data_p2$data) && nrow(data_p2$data) > 0) {
          pred_rna = predict(lm_mod, newdata = data_p2$data)
          pred_df = data.frame(
                GeneID           = gene_id,
                DataType         = dataType,
                individual       = data_p2$data$individual, 
                Model_Covariate  = covar,                   
                Observed_RNA     = data_p2$data$RNA_seq_log_std,
                Predicted_RNA    = pred_rna,
                AGE_std          = data_p2$data$AGE_std,
                Admixture_std    = data_p2$data$Admixture_std,
                pheno_num        = data_p2$data$pheno_num,
                promoter_log_std = data_p2$data$promoter_log_std,
                enhancer_log_std = data_p2$data$enhancer_log_std,
                stringsAsFactors = FALSE
            )
            
            lm_predictions_list[[length(lm_predictions_list) + 1]] = pred_df
        }

    }
    # add group label in.
    res_inference$Combined_State = combined_label
    rownames(res_inference) = NULL
    # lm prediction
    df_lm_preds = do.call(rbind, lm_predictions_list)

    # So now here it concludes all the inferences. Now we want to calculate theta_hat for copula.
    t1 = predict_theta(res_gjrm=mod_gjrm, clean_df=data_p1$data, phase_label="Phase1")
    # Note here we might not have any complete record to make prediction (only predict based on whats available)
    t2=NULL
    if(!is.null(data_p2) && !is.null(data_p2$data)){
        t2 = predict_theta(res_gjrm=mod_gjrm, clean_df=data_p2$data, phase_label="Phase2")
    }

    df_theta = rbind(t1, t2)

    if(!is.null(df_theta)){
        df_theta$GeneID = gene_id
        df_theta$DataType = dataType
    }

    return(list(inference = res_inference, theta = df_theta,lm_pred=df_lm_preds))
}

process_step1_stats= function(inf_df) {
  # this function processes the result from res_inference of the above function
  # so it output 3 pvalues from 3 covariate, calculated adjusted p=min(1,3*min(p1,p2,p3)) then pass on a few other information needed
  target_covars = c("AGE_std", "Admixture_std", "pheno_num")
  
  # select the corr(P,E) estimate, and obtail corresponding p-values
  wide_stat= inf_df %>% 
    # filter the corr(P,E)
    filter(
        Method == "Copula_GJRM",
        Response == "Correlation_PE", 
        Predictor %in% target_covars
    ) %>% select(GeneID, DataType, Predictor, P_Value) %>% group_by(GeneID, DataType) %>%
    # calculate min P
    mutate(
        Min_P_Raw = min(P_Value, na.rm=TRUE),
        # Trace-back the minP covaraite
        Top_Covariate_Raw = Predictor[which.min(P_Value)],
        # Bonferroni Adjustment: min(1, 3 * min_p)
        P_Val_Adj_Step1 = pmin(1, 3 * Min_P_Raw)
    ) %>% ungroup() %>%
    # convert to wide format
    pivot_wider(
      names_from = Predictor, 
      values_from = P_Value,
      names_prefix = "P_Val_"
    ) %>%
    # Clean up Column Names
    rename_with(~ gsub("P_Val_AGE_std", "P_Val_Age", .), starts_with("P_Val_AGE")) %>%
    rename_with(~ gsub("P_Val_Admixture_std", "P_Val_Admix", .), starts_with("P_Val_Admix")) %>%
    rename_with(~ gsub("P_Val_pheno_num", "P_Val_Infection", .), starts_with("P_Val_pheno")) %>%
    mutate(Top_Covariate = case_when(
      Top_Covariate_Raw == "AGE_std" ~ "Age",
      Top_Covariate_Raw == "Admixture_std" ~ "Admixture",
      Top_Covariate_Raw == "pheno_num" ~ "Infection",
      TRUE ~ Top_Covariate_Raw
    )) %>%
    select(-Top_Covariate_Raw)

  # pass on the N counts
  metadata = inf_df %>% select(GeneID, DataType, N_Miss = N_miss, N_Outliers, N_Training = N_Obs) %>% distinct()
  df_final= wide_stat %>% inner_join(metadata, by = c("GeneID", "DataType"))
  return(df_final)
}


fit_step2_noCovar=function(df_train){
  # here we fit a full model RNA~P+E+theta and a base model RNA~P+E
  # return summary stats, adjusted R2, and both model itself (later for prediction use)
  mod_base = tryCatch(
    lm(RNA_seq_log_std ~ promoter_log_std + enhancer_log_std, data = df_train),
    error = function(e) NULL
  )
  mod_full = tryCatch(
    lm(RNA_seq_log_std ~ promoter_log_std + enhancer_log_std + Theta_Hat, data = df_train),
    error = function(e) NULL
  )
  if(is.null(mod_base) || is.null(mod_full)) return(NULL)

  # extract summary stats
  sum_base = summary(mod_base)
  sum_full = summary(mod_full)

  get_term_stats = function(coef_mat, term) {
    if(term %in% rownames(coef_mat)) {
      return(list(
        Beta = coef_mat[term, "Estimate"],
        SE   = coef_mat[term, "Std. Error"],
        PVal = coef_mat[term, "Pr(>|t|)"]
      ))
    } else {
      return(list(Beta=NA, SE=NA, PVal=NA))
    }
  }
  
  stats_base_P = get_term_stats(sum_base$coefficients, "promoter_log_std")
  stats_base_E = get_term_stats(sum_base$coefficients, "enhancer_log_std")
  stats_full_P = get_term_stats(sum_full$coefficients, "promoter_log_std")
  stats_full_E = get_term_stats(sum_full$coefficients, "enhancer_log_std")
  stats_full_T = get_term_stats(sum_full$coefficients, "Theta_Hat")
  # exit if pvalue is NA for theta.
  if(is.na(stats_full_T$PVal)) return(NULL)
  # return them
  return(list(
    mod_base = mod_base,
    mod_full = mod_full,
    stats = list(
      # Model Fit
      AdjR2_Base = sum_base$adj.r.squared,
      AdjR2_Full = sum_full$adj.r.squared,
      
      # Base Model Coefficients 
      Base_Beta_P = stats_base_P$Beta, Base_SE_P = stats_base_P$SE, Base_PVal_P = stats_base_P$PVal,
      Base_Beta_E = stats_base_E$Beta, Base_SE_E = stats_base_E$SE, Base_PVal_E = stats_base_E$PVal,
      
      # Full Model Coefficients 
      Full_Beta_P = stats_full_P$Beta, Full_SE_P = stats_full_P$SE, Full_PVal_P = stats_full_P$PVal,
      Full_Beta_E = stats_full_E$Beta, Full_SE_E = stats_full_E$SE, Full_PVal_E = stats_full_E$PVal,
      
      # Theta Coefficients 
      Full_Beta_Theta = stats_full_T$Beta, 
      Full_SE_Theta   = stats_full_T$SE, 
      Full_PVal_Theta = stats_full_T$PVal # This is p(2)
    )
  ))
}

fit_step2_withCovar=function(df_train){
  # Similar function as fit_step2_withCovar(), but fit both baseline and full model have covariates
  # return summary stats, adjusted R2, and both model itself (later for prediction use)
  mod_base = tryCatch(
    lm(RNA_seq_log_std ~ promoter_log_std + enhancer_log_std + AGE_std + Admixture_std + pheno_num, data = df_train),
    error = function(e) NULL
  )
  mod_full = tryCatch(
    lm(RNA_seq_log_std ~ promoter_log_std + enhancer_log_std + AGE_std + Admixture_std + pheno_num + Theta_Hat, data = df_train),
    error = function(e) NULL
  )
  if(is.null(mod_base) || is.null(mod_full)) return(NULL)

  # extract summary stats
  sum_base = summary(mod_base)
  sum_full = summary(mod_full)

  get_term_stats = function(coef_mat, term) {
    if(term %in% rownames(coef_mat)) {
      return(list(
        Beta = coef_mat[term, "Estimate"],
        SE   = coef_mat[term, "Std. Error"],
        PVal = coef_mat[term, "Pr(>|t|)"]
      ))
    } else {
      return(list(Beta=NA, SE=NA, PVal=NA))
    }
  }
  
  stats_base_P = get_term_stats(sum_base$coefficients, "promoter_log_std")
  stats_base_E = get_term_stats(sum_base$coefficients, "enhancer_log_std")
  stats_full_P = get_term_stats(sum_full$coefficients, "promoter_log_std")
  stats_full_E = get_term_stats(sum_full$coefficients, "enhancer_log_std")
  stats_full_T = get_term_stats(sum_full$coefficients, "Theta_Hat")
  # exit if pvalue is NA for theta.
  if(is.na(stats_full_T$PVal)) return(NULL)
  # return them
  return(list(
    mod_base = mod_base,
    mod_full = mod_full,
    stats = list(
      # Model Fit
      AdjR2_Base = sum_base$adj.r.squared,
      AdjR2_Full = sum_full$adj.r.squared,
      
      # Base Model Coefficients 
      Base_Beta_P = stats_base_P$Beta, Base_SE_P = stats_base_P$SE, Base_PVal_P = stats_base_P$PVal,
      Base_Beta_E = stats_base_E$Beta, Base_SE_E = stats_base_E$SE, Base_PVal_E = stats_base_E$PVal,
      
      # Full Model Coefficients 
      Full_Beta_P = stats_full_P$Beta, Full_SE_P = stats_full_P$SE, Full_PVal_P = stats_full_P$PVal,
      Full_Beta_E = stats_full_E$Beta, Full_SE_E = stats_full_E$SE, Full_PVal_E = stats_full_E$PVal,
      
      # Theta Coefficients 
      Full_Beta_Theta = stats_full_T$Beta, 
      Full_SE_Theta   = stats_full_T$SE, 
      Full_PVal_Theta = stats_full_T$PVal # This is p(2)
    )
  ))
}

predict_rna_withTheta=function(mod_base, mod_full, df_test){
  # Predict RNA with both baseline model and full model
  # inputs are the model objects for baseline and full (from one of the fit_step2_xx() function)
  # output summary stats as well as the prediction results
  if(nrow(df_test) == 0) return(NULL)
  pred_base = predict(mod_base, newdata = df_test)
  pred_full = predict(mod_full, newdata = df_test)
  # output prediction
  df_pred = df_test %>%
    select(GeneID, DataType, individual, RNA_Observed = RNA_seq_log_std) %>%
    mutate(
      RNA_Pred_Base = pred_base,
      RNA_Pred_Full = pred_full
    )
  return(df_pred)
}

run_step2_fitRNA=function(theta_subset, inference_row,withCovar=T){
  # split data 
  df_train = theta_subset %>% filter(Phase == "Phase1")
  df_test  = theta_subset %>% filter(Phase == "Phase2")
  
  # fit second step model
  if (withCovar){
    fit_res = fit_step2_withCovar(df_train)
  } else {
    fit_res = fit_step2_noCovar(df_train)
  }
  if(is.null(fit_res)) return(NULL)

  # prediction using df_test
  df_predictions = NULL
  n_test = 0
  if(nrow(df_test) > 0) {
    df_predictions = predict_rna_withTheta(
      fit_res$mod_base, 
      fit_res$mod_full, 
      df_test
    )
    n_test = nrow(df_test)
  }
  # combine summary stats
  stats_df = as.data.frame(fit_res$stats)
  # here we added how many sample are used in step 2 (should be the same with the output from step1)
  summary_row = bind_cols(inference_row, stats_df) %>%
    mutate(N_Test = n_test)
    
  return(list(
    summary = summary_row,
    predictions = df_predictions
  ))
}

