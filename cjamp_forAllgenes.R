library('foreach')
library('doParallel')
library('data.table')
library('dplyr')      
library('tidyr')
registerDoParallel(cores = 20)
source('utils.R')

if (T){ # This chunk is step 1. Final output is stored.
  
  #load weightSum_3d matrix and transform to df
  all_chromosome_data = lapply(list.files(path='./extracted_3darray/',pattern='WeightSums_3dmat_chr*'), function(file) {
    load(paste0('./extracted_3darray/',file))
    as.data.frame.table(weightSum_3d, responseName = "value")
  })
  # remove mock samples
  allchr_df = bind_rows(all_chromosome_data); colnames(allchr_df)=c('gene_name','category','individual','value')
  allchr_df = allchr_df %>% filter(!grepl("Mock", individual))

  # these are the IDs in the original Arcena paper. They will be phase 1 data and rest will be phase 2.
  target_list = c('AF12', 'AF30', 'EU13', 'EU39', 'EU07', 'AF20', 'AF16', 
                  'AF08', 'EU47', 'EU03', 'AF28', 'EU21', 'AF34', 'AF18', 
                  'EU38', 'EU05', 'EU19', 'EU33', 'EU25', 'AF26', 'EU22', 
                  'EU41', 'EU27', 'AF24', 'EU15', 'EU36', 'EU09')
  phase1_ids = as.vector(outer(target_list, c("_Flu", "_NI"), paste0))

  # load phenotypes (remove mock sample as well)
  pheno=read.csv('/project/greenwood/share/EMC/COVARIATES/CovariateModified.csv',stringsAsFactors=F)
  pheno_sub=pheno %>% filter(phenotype != "Mock") %>% select(id,phenotype,Admixture,age)

  # classify pe states by genes and mark their group
  pe_state = read.csv('Gene_individual_PEstates.csv', stringsAsFactors = FALSE)
  gene_consensus_df_withTie = pe_state %>%
    mutate(GeneID = sub("_.*", "", gene_individual)) %>%
    # create group name
    mutate(
      Short_P = shorten_label(promoter_state, "Promoter"), # "ActiveP"
      Short_E = shorten_label(enhancer_state, "Enhancer"), # "PoisedE"
      Combined_State = paste0(Short_P, "_", Short_E)       # "ActiveP_PoisedE"
    ) %>% add_count(GeneID, name = "Total_Samples") %>%
    # now count by P/E group
    count(GeneID, Combined_State, Total_Samples, name = "State_Count") %>%
    # filter with 50% rule
    mutate(Prop = State_Count / Total_Samples) %>% filter(Prop >= 0.5) %>% ungroup()

  # note here there are ties. We need tie breaking rule.
  gene_consensus_df = gene_consensus_df_withTie %>%
    mutate(
      # so prioirty state with less unclassified group
      Unclass_Count = str_count(Combined_State, "Unclass"),
      # If still tie, choose active > Poised > Inactive
      Activity_Rank = case_when(
        grepl("Active", Combined_State) ~ 1,
        grepl("Poised", Combined_State) ~ 2,
        grepl("Inactive", Combined_State) ~ 3,
        TRUE ~ 4 # this never happens
      )
    ) %>% 
    # now create preference and choose the first one
    group_by(GeneID) %>%
    arrange(
      desc(Prop),       # Priority 0: The 50% rule 
      Unclass_Count,    # Priority 1: Fewer Unclassified 
      Activity_Rank     # Priority 2: active > Poised > Inactive
    ) %>% slice(1) %>% ungroup() %>% select(-Unclass_Count, -Activity_Rank)

  # run pipeline for all gene-data types 
  data_types = c("atac", "h3k27ac", "h3k4me1", "h3k4me3", "h3k27me3","methy")
  print("Starting Parallel Loop...")
  # parallel through all genes
  final_results = foreach(i = 1:nrow(gene_consensus_df), .packages=c('dplyr','tidyr','GJRM')) %dopar% {

    gid = gene_consensus_df$GeneID[i]
    lbl = gene_consensus_df$Combined_State[i]
    
    # Load Phase 1 Data
    dlist = load_gene_data_split(gid, pheno, allchr_df, phase1_ids)
    if(is.null(dlist)) return(NULL)
    # Run All data type
    gene_inf_list = list(); gene_theta_list = list(); lm_pred_list=list()
    for(dt in data_types){
        res = run_one_gene_datatype(dlist, gid, dt, lbl)
        if(!is.null(res)){
          gene_inf_list[[dt]]   = res$inference
          gene_theta_list[[dt]] = res$theta
          lm_pred_list[[dt]]   = res$lm_pred
        }
      }
    
    return(list(
      inference = do.call(rbind, gene_inf_list), 
      theta     = do.call(rbind, gene_theta_list),
      lm_pred   = do.call(rbind, lm_pred_list)
    ))
  }

  raw_results_list = final_results[!sapply(final_results, is.null)]
  # bind each element in the list separately
  final_inference = do.call(rbind, lapply(raw_results_list, function(x) x$inference))
  final_theta = do.call(rbind, lapply(raw_results_list, function(x) x$theta))
  final_lmpred=do.call(rbind, lapply(raw_results_list, function(x) x$lm_pred))
  
  # save
  write.csv(final_inference, "Step1_Results_allgenes_lm_copula_inferences.csv", row.names=FALSE,quote=F)
  write.csv(final_theta,     "Step1_Results_allgenes_Theta_covar.csv", row.names=FALSE,quote=F)
  write.csv(final_lmpred,    "Step1_Results_allgenes_lm_predictions.csv", row.names=FALSE,quote=F)
}


# now continue with step2: fit RNA~P+E+theta_hat
if (T){
  # if this is a different session than above, load the two csv files saved
  #final_inference=fread("Step1_Results_allgenes_lm_copula_inferences.csv",stringsAsFactors=F)
  #final_theta=fread("Step1_Results_allgenes_Theta_covar.csv",stringsAsFactors=F)
  setkey(final_theta, GeneID, DataType)
  # distinguish whether step 2 to include covariate or not (default NO)
  step2_prefix='Step2_Results_allgenes'
  #step2_prefix='Step2_Results_allgenes_withCovar_inModel'
  
  # pre-process inference result
  df_step1_stats = process_step1_stats(as.data.frame(final_inference))
  

  # parallel running step2 by gene-data type
  # safety add-on: make sure two files match exactly (no reason it won't be)
  unique_theta_pairs = unique(final_theta[, .(GeneID, DataType)])
  df_step2 = df_step1_stats %>%
    inner_join(unique_theta_pairs, by = c("GeneID", "DataType"))
  
  results_list = foreach(i = 1:nrow(df_step2), .packages = c('dplyr', 'stats', 'data.table')) %dopar% {
    row_inf = df_step2[i, ]
    gid = row_inf$GeneID
    dtype = row_inf$DataType
    
    # subset for data from final_theta
    # nomatch=0 ensures we don't get NA rows if missing
    theta_subset = final_theta[.(gid, dtype), nomatch = 0]
    theta_subset_df = as.data.frame(theta_subset)
    res = run_step2_fitRNA(theta_subset_df, row_inf,withCovar=F)
    return(res)
  }
  # organize outputs
  results_list = results_list[!sapply(results_list, is.null)]
  # summary of estimates
  summary_list = lapply(results_list, function(x) x$summary)
  final_summary = rbindlist(summary_list, use.names=TRUE, fill=TRUE)
  
  # summary of predictions
  pred_list = lapply(results_list, function(x) x$predictions)
  final_predictions = rbindlist(pred_list, use.names=TRUE, fill=TRUE)
  # output prediction
  fwrite(final_predictions, paste0(step2_prefix,"_Validation_RNA_Predictions.csv"))
  
  # for summary now we have p1 and p2, we should get p-max and R2 gain
  final_summary[, `:=`(R2_Gain = AdjR2_Full - AdjR2_Base,P_Combined = pmax(P_Val_Adj_Step1, Full_PVal_Theta))]

  # get FDR
  final_summary[!is.na(P_Combined), FDR := p.adjust(P_Combined, method = "BH")]
  # sort by significances
  setorder(final_summary, P_Combined)
  fwrite(final_summary, paste0(step2_prefix,"_SummaryStats_withFDR.csv"))

  # now subset predictions with only gene-datatypes passing FDR
  sig_keys = final_summary[!is.na(FDR) & FDR < 0.05, .(GeneID, DataType)]
  if(nrow(sig_keys) > 0) {
    sig_predictions = final_predictions[sig_keys, on = .(GeneID, DataType), nomatch = 0]
    fwrite(sig_predictions, paste0(step2_prefix,"_Validation_RNA_Predictions_onlyFDRsubset.csv"))
  } else {
    print("No significant hits found (FDR < 0.05). Skipping subset file.")
  }
}

