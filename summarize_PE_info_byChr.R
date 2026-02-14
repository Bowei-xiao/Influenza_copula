library('dplyr')
library('tidyr')
library('purrr')
library('abind')
library('foreach')
library('doMC')
library('data.table')
library('GenomicRanges')
library('tibble')
#num_cores = parallel::detectCores() - 1
num_cores=10
registerDoMC(cores = num_cores)


args=(commandArgs(TRUE))
chr_num=as.numeric(args[1])
# chipseq map file (this is used to distinguish no data vs no overlap peak later in the code)
sample_map = read.csv("Maps_forChipseq_peaks_exist_bySample.csv", stringsAsFactors = FALSE)

# order of the chip-seq data
chipTypes = c('atac', 'h3k27ac', 'h3k4me1', 'h3k27me3', 'h3k4me3')


# somehow the case for ID are not consistent. Let's unify to match phenotype AF02_Flu & AF02_NI
standardize_ids = function(ids) {
    sub("^([A-Za-z0-9]+)_", "\\U\\1_", ids, perl = TRUE)
  }

swap_af_to_eu = function(ids) {
  # Targets: AF38, AF22, AF34 -> EU38, EU22, EU36
  ids = sub("^AF38_", "EU38_", ids, ignore.case = TRUE)
  ids = sub("^AF22_", "EU22_", ids, ignore.case = TRUE)
  ids = sub("^AF36_", "EU36_", ids, ignore.case = TRUE)
  return(ids)
}
clean_sample_ids = function(ids) {
  s = standardize_ids(ids)
  s = swap_af_to_eu(s)
  return(s)
}

extract_info_from_V4 = function(v4_vector) {
  # split the name column to get individual ID and data type.
  split_parts = strsplit(v4_vector, split='/')
  
  # Extract the sample ID (index 2) and the chip type (index 3)
  ind_vector = sapply(split_parts, '[[', 2)
  type_vector = sapply(split_parts, '[[', 3)
  
  return(list(ind = ind_vector, type_extracted = type_vector))
}

process_readPeaks = function(df, cisTag_gr_gene){
  # identify read peaks by enhancer/prompter

  # ignore empty files
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }
  # split the name column to get individual ID and data type
  v4_info = extract_info_from_V4(df$V4)

  d1 = GRanges(
    seqnames = df$V1,
    ranges = IRanges(start = df$V2, end = df$V3),
    peak = df$V5,
    ind = v4_info$ind
  )
  # standardize ID here
  d1$ind = clean_sample_ids(d1$ind)
  
  overlaps = findOverlaps(d1, cisTag_gr_gene)
  # mark peak type: promoter/enhancer/other
  d1$regType = 'other'
  
  if (length(overlaps) > 0){
    aggregated_labels = aggregate(cisTag_gr_gene$regType[subjectHits(overlaps)],
                                  by = list(queryHits(overlaps)),
                                  FUN = function(x) {
                                    freq_table = table(x)
                                    max_freq = max(freq_table)
                                    candidates = names(freq_table)[freq_table == max_freq]
                                    # Tie-Breaking Logic ( I don't think this ever happened)
                                    # but if a read belongs to multiple categories, preference: promoter > enhancer > other
                                    if (length(candidates) == 1) {
                                      return(candidates)
                                    } else {
                                      if ("promoter" %in% candidates){ 
                                        return("promoter") 
                                      } else if ("enhancer" %in% candidates) { 
                                        return("enhancer") 
                                      } else { 
                                        return(candidates[1])
                                      }
                                    }
                                  })
    d1$regType[aggregated_labels$Group.1] = aggregated_labels$x
  }
  return(as.data.frame(d1))
}


# starting to process data
# load gene list by chr
file_pattern=paste0('Multiomics_chr', chr_num, '_gene_(.*)_V2.RData')
all_files = list.files(path = './MULTIOMICS/', pattern =file_pattern, full.names = TRUE)
# extract names
gene_list = data.frame(filePath = all_files, stringsAsFactors = FALSE) %>%
  mutate(
    baseFile = basename(filePath),
    geneName = sub(file_pattern, '\\1', baseFile)
  ) %>%
  # remove empty files and filter out genes that accidentally captured "_V2" inside them
  filter(geneName != "" & !is.na(geneName)) %>%
  filter(!grepl("_V2$", geneName))

# process promomter/enhancer scores by gene. 
# summaryList is a list with 3 elements, in which 2nd element is the promoter/enhancer score of each data type. 
summaryList=foreach(geneInx = 1:nrow(gene_list),.packages = c('dplyr', 'tidyr', 'GenomicRanges','tibble')) %dopar% {
  geneName = gene_list$geneName[geneInx]
  filePath = gene_list$filePath[geneInx]
  print(paste0('gene name: ',geneName))
  if (file.exists(filePath)){
    
    load(filePath)
    # add a safety check (if there is any promoter/enhancer labelled)
    if (!exists("oneGene_file") || is.null(oneGene_file) || nrow(oneGene_file) == 0) {
      print(paste("Skipping", geneName, "- Annotation file (cisTag) is empty."))
      return(NULL)
    }

    # now we will need to create the identification file for promoter and enhancer here
    # for every oneGene_file, last entry is promoter, and everything before is enhancer
    cisTag_file = oneGene_file
    cisTag_file$regType = 'enhancer'
    if (nrow(cisTag_file) > 0) {
      cisTag_file$regType[nrow(cisTag_file)] = 'promoter'
    }

    # convert this to GRange object (later merge needs it)
    cisTag_gr_gene = GRanges(
      seqnames = cisTag_file$chr,
      ranges = IRanges(start = cisTag_file$start, end = cisTag_file$end)
    )
    mcols(cisTag_gr_gene)$regType = cisTag_file$regType

    if (F){ # safety check. Can be removed
      # although we know the order of the chip-seq (chipTypes), we should still check with v4 info when we can (i.e. not null)
      # we get this from V4 string
      list_types = sapply(oneGene_list[1:5], function(df) {
        if (is.null(df) || nrow(df) == 0) return(NA_character_)
        type_ext = extract_info_from_V4(df$V4[1])$type_extracted
        return(tolower(type_ext[1]))
      })
      # check the non-NA entries
      has_data = !is.na(list_types)
      extracted_types_present = list_types[has_data]
      reference_types_present = tolower(chipTypes[has_data])

      if (length(extracted_types_present) > 0 && !all(extracted_types_present == reference_types_present)) {
          # This warning triggers if any of the non-NA types do not match the expected type
          warning(paste0("Mismatched ChIP-seq type order for gene: ", geneName, 
                        ". Extracted types (remove NA): ", paste(extracted_types_present, collapse=", "),
                        ". Expected types (remove NA): ", paste(reference_types_present, collapse=", ")))
          # NOTE: We proceed using assumed order (chipTypes) since our check returned no mismatch at all
      }

    }
    # this is the ID we will need to check with chip-seq data
    ids_from_map = sample_map$SampleID
    # here we first get a union of all samples across chip-seq,atac-seq, methylation, rna 
    # methylation and rna-seq get id clean first. Save the id clean for chip-seq/atac-seq after extracting values
    ids_from_rna = character(0)
    if (!is.null(oneGene_list[[6]])) {
      ids_from_rna = clean_sample_ids(names(oneGene_list[[6]]))
    }
    ids_from_methy1 = character(0); ids_from_methy2 = character(0)
    if (!is.null(oneGene_list[[7]])) {
      ids_from_methy1 = clean_sample_ids(colnames(oneGene_list[[7]]))
    }
    if (!is.null(oneGene_list[[8]])) {
      ids_from_methy2 = clean_sample_ids(colnames(oneGene_list[[8]]))

    }
    
    
    # now start to process atac-seq/chip-seq

    # check if at least one chip-seq data exist. If not we should skip to next gene 
    # also we need to distinguish between no data vs no hits so we need to record which individual have which data by matching with sample map file
    # store peak reads or NA (not distinguish 0 or NA yet)
    chip_list_processed = vector("list", 5) 
    # store IDs to construct union of samples
    ids_from_chip_raw = character(0)        
    # count chip for early exit
    n_valid_chip = 0                        
    
    for (i in 1:5) {
      df_raw = oneGene_list[[i]]
      ctype = chipTypes[i]
      
      if (!is.null(df_raw) && is.data.frame(df_raw) && nrow(df_raw) > 0){
        n_valid_chip = n_valid_chip + 1
        
        # Extract IDs for union (and clean along the way when calling process_readPeaks)
        v4_split = strsplit(df_raw$V4, split='/')
        raw_inds = sapply(v4_split, '[[', 2)
        
        ids_from_chip_raw = union(ids_from_chip_raw, clean_sample_ids(unique(raw_inds)))
        
        # overlap peaks with promoter/enhancer regions
        df_proc = process_readPeaks(df_raw, cisTag_gr_gene)
        if (!is.null(df_proc)) {
          df_proc$type = ctype
          chip_list_processed[[i]] = df_proc
        }
      }
    }
    # skip to next gene if there is no chipseq  
    if (n_valid_chip == 0) {
      return(NULL)
    }
    # union of all samples: 
    all_sample_universe = unique(c(ids_from_map, ids_from_rna, ids_from_methy1, ids_from_methy2,ids_from_chip_raw))
    # Filter out NULL elements and combine
    nonNA_dfs = chip_list_processed[!sapply(chip_list_processed, is.null)]
    d_allhistone = do.call(rbind, nonNA_dfs)
    
    
    if (T){
      # another safety check here. So far we only load the peaks and assign them to promoter/enhancer/other. 
      raw_chip_n_rows = sapply(oneGene_list[1:5], function(df) {
        if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(0)
        return(nrow(df))
      })
      expected_rows = sum(raw_chip_n_rows)
      actual_rows = nrow(d_allhistone)

      if (actual_rows != expected_rows) {
        # This should ideally never happen
        warning(paste0("DATA INTEGRITY WARNING for gene: ", geneName, 
                      ". Expected rows (raw input) = ", expected_rows, 
                      ", Actual rows (d_allhistone) = ", actual_rows,
                      ". Check process_readPeaks for unexpected row filtering."))
      } else {
        print(paste0("Data integrity check passed for gene: ", geneName, " (", actual_rows, " entries)."))
      }
    }

    # count how many entries are overlapped with promoter/enhancer
    count_per_category = d_allhistone %>% group_by(regType, type) %>%summarise(count = n(),.groups = 'drop')

    # now we create scaffold for union of samples: all_sample_universe
    scaffold = expand_grid(ind = all_sample_universe, type = chipTypes, regType = c("promoter", "enhancer"))
    # now merge with scaffold. (initialiate a zero for everything in the case where d_allhistone has no data
    d_merged = scaffold %>% mutate(weightSum = 0, entry_count = 0, total_width = 0)
    if (!is.null(d_allhistone)) {
    # per individual, per data type, we want to compute weighted sum and properly distinguish 0 vs NA
      d_weighted=d_allhistone %>%group_by(ind,type,regType) %>%  summarise(weightSum = sum(peak*width),entry_count = n(),total_width = sum(width),.groups='drop')
    
      # Now, join data with scaffold
      # Note output of left_join will have missing, so use mutate to change to 0 (So now both true missing and no overlap peak are 0), we will distinguish next
      d_merged = scaffold %>% left_join(d_weighted, by = c("ind", "type", "regType")) %>% mutate(weightSum = coalesce(weightSum, 0),entry_count = coalesce(entry_count, 0L),total_width = coalesce(total_width, 0))
    }
    # distinguish 0 vs NA with map sample file
    map_long = sample_map %>% 
      pivot_longer(cols = all_of(chipTypes), names_to = "type", values_to = "has_data")
    
    d_final_chip = d_merged %>%
      left_join(map_long, by = c("ind" = "SampleID", "type")) %>%
      mutate(
        is_valid = !is.na(has_data) & has_data == 1,
        weightSum = ifelse(is_valid, weightSum, NA),
        entry_count = ifelse(is_valid, entry_count, NA_integer_),
        total_width = ifelse(is_valid, total_width, NA_real_)
      ) %>%
      select(ind, type, regType, weightSum,entry_count,total_width)
    
    d_chip_ready = d_final_chip %>%
      mutate(matrix_row_type = paste(type, regType, sep = "_")) %>%
      select(ind, matrix_row_type, weightSum,entry_count, total_width)

    print(paste0('Chipseq processed for gene: ',geneName))

    # load RNA-seq to include in the 3d array
    rna_counts = oneGene_list[[6]]; rna_df_tidy = NULL
    if (length(rna_counts) > 0) {
      # fix capitalization of ID
      names(rna_counts) = ids_from_rna
      
      if (length(rna_counts)>0){
        # convert to long format for later merging
        rna_df_tidy = data.frame(
          ind = names(rna_counts),
          matrix_row_type = 'RNA',
          weightSum = as.numeric(rna_counts),
          stringsAsFactors = FALSE
        )
      }}
    print(paste0('RNAseq processed for gene: ',geneName))

    # Now process methylation
    # Treat it as a different data type. Calculate by PLS and ELS, using weighted beta: sum(methyl)/sum(total)
    # note the sum can contain NAs. one CpG has NA != Gene is NA.
    methy_counts = oneGene_list[[7]]
    methy_totals = oneGene_list[[8]]
    methy_tidy_summary = NULL
    methy_tidy_details = NULL

    if (!is.null(methy_counts) && !is.null(methy_totals) > 0) {
      # fix capitalization of ID 
      colnames(methy_counts) = ids_from_methy1
      colnames(methy_totals) = ids_from_methy2
      # subset samples to match scaffold, then in both lists (this is most likely a safety net)
      common_individuals = Reduce(intersect, list(colnames(methy_counts), colnames(methy_totals), all_sample_universe))
      if (length(common_individuals) > 0) {
        # just a safety check. Should not have any inconsistency
        common_cpgs = intersect(rownames(methy_counts), rownames(methy_totals))
        
        if (length(common_cpgs) > 0) {
          # Map CpGs to 'promoter' or 'enhancer'. First convert to GRange object
          cpg_locs = data.frame(location = common_cpgs, stringsAsFactors = FALSE) %>%
            separate(location, into = c("chr", "range"), sep = ":", remove = FALSE) %>%
            separate(range, into = c("start", "end"), sep = "-", remove = TRUE) %>%
            mutate(
                start = as.numeric(start),
                end = as.numeric(end)
            )
          
          cpg_gr = GRanges(seqnames = cpg_locs$chr, ranges = IRanges(start = cpg_locs$start, end = cpg_locs$end))
          mcols(cpg_gr)$location = cpg_locs$location
          
          hits = findOverlaps(cpg_gr, cisTag_gr_gene)
          # annotation to p/e type
          if (length(hits) > 0) {
              loc_to_type = data.frame(
                  location = mcols(cpg_gr)$location[queryHits(hits)],
                  regType = mcols(cisTag_gr_gene)$regType[subjectHits(hits)],
                  stringsAsFactors = FALSE
              ) %>% filter(regType != 'other')

              # Pivot to long format 
              mc_long = methy_counts[common_cpgs, common_individuals, drop = FALSE] %>% 
                  as.data.frame() %>% tibble::rownames_to_column(var = "location") %>%
                  pivot_longer(cols = -location, names_to = "ind", values_to = "m_count")
              
              mt_long = methy_totals[common_cpgs, common_individuals, drop = FALSE] %>% 
                  as.data.frame() %>% tibble::rownames_to_column(var = "location") %>%
                  pivot_longer(cols = -location, names_to = "ind", values_to = "t_count")
              
              # Aggregate to Beta (weighted by depth)
              methy_aggregated = mc_long %>%
                  inner_join(mt_long, by = c("location", "ind")) %>%
                  inner_join(loc_to_type, by = "location") %>%
                  group_by(ind, regType) %>%
                  summarise(
                      sum_m = sum(m_count, na.rm = TRUE),
                      sum_t = sum(t_count, na.rm = TRUE),
                      n_cpgs = n(),
                      all_na = all(is.na(t_count)), # check if all CpGs are NA
                      .groups = 'drop'
                  ) %>%
                  mutate(matrix_row_type = paste0("methy_", regType))

              # Create scaffold again (added in sample has data but no overlapping with P/E)
              methy_scaffold = expand_grid(
                ind = common_individuals,
                regType = c("promoter", "enhancer")
              ) %>% mutate(matrix_row_type = paste0("methy_", regType))
              
              # now calculate aggregated beta
              methy_final = methy_scaffold %>%
                left_join(methy_aggregated, by = c("ind", "regType", "matrix_row_type")) %>%
                mutate(
                  weightSum = case_when(
                    # Case: Sample has data but ALL CpGs in P/E region were NA. Should be NA for the corresponding gene
                    !is.na(sum_t) & all_na == TRUE ~ NA_real_,
                    # Case: Valid data (Sum > 0) -> Calculate Beta
                    !is.na(sum_t) & sum_t > 0 ~ sum_m / sum_t,
                    # Case: reads Not in P/E -> results in counts 0/0 -> NaN
                    is.na(sum_t) ~ NaN,
                    TRUE ~ NA_real_
                  ),
                  entry_count = case_when(
                    !is.na(all_na) & all_na == TRUE ~ NA_integer_, 
                    is.na(n_cpgs)                   ~ 0L, # no overlap
                    TRUE                            ~ as.integer(n_cpgs)
                  ),
                  total_width = case_when(
                    !is.na(all_na) & all_na == TRUE ~ NA_real_,
                    is.na(sum_t)                    ~ 0,  # no overlap
                    TRUE                            ~ as.numeric(sum_t)
                  )    
                ) %>% select(ind, matrix_row_type, weightSum,entry_count,total_width)
            }

        }
      }
    }
    
    # now manually add the ncount and total width for RNA-seq
    rna_ready = NULL
    if (!is.null(rna_df_tidy)) {
      rna_ready = rna_df_tidy %>%
        transmute(
          ind = ind, 
          matrix_row_type = matrix_row_type,
          weightSum = weightSum,
          # RNA has no concept of "Peaks" or "Width", Always NA
          entry_count = NA_real_,
          total_width = NA_real_
        )
    }
    # we now merge RNA-seq, methylation in, and create output matrix
    d_all_features_long = bind_rows(d_chip_ready, methy_final, rna_ready)
    # split weighted sum and details (ncount, total_width )
    # Note here, every sample in all_samples_universe is in d_chip_ready, but not the others. So fill in NA for the rest
    summary_mat = d_all_features_long %>%
      select(ind, matrix_row_type, weightSum) %>%
      pivot_wider(
        names_from = ind,
        values_from = weightSum,
        # Fill NA for any sample completely missing from a data type (e.g. A sample that exists in ChIP but was never run for RNA/methylation)
        values_fill = NA 
      )

    details_mat = d_all_features_long %>%
      rowwise() %>%
      mutate(details_vector = list(c(entry_count, total_width))) %>%
      ungroup() %>%
      select(ind, matrix_row_type, details_vector) %>%
      pivot_wider(
        names_from = ind,
        values_from = details_vector,
        # Safety: If sample is missing, fill with NA pair c(NA, NA)
        values_fill = list(details_vector = list(c(NA, NA)))
      )

    print(paste0('Merging completed for gene: ',geneName))
    return(list(counts=count_per_category,summaryMat=summary_mat,detailMat=details_mat))
  }
}



# now we unpack list and combine the elements of the two elements inside the list for different uses
# The first element in each list (called by $counts) will be summed up based on categories (both regType_modified and type)
# THe second element in each list (called by $summaryMat) will be combined into a 3D matrix.
# The last element in each list (called by $detailMat) will containdescriptive stats (i.e. num of reads/width etc.)
## Currently each of the small matrix fromm summaryMat has each row being a category and each column being one individual. 
## We will unpack and repack this into a 3D matrix where the 3 dimensions are geneName, categories, individual. 



# Treat first element. Note different genes might end up with different combinations, so it would be safer to expand the combination first
# firstly, extract all the $counts into one large dataframe
# Note our ensembleID might have more than what our data have, so we would thus create a NULL for that element, it needs removing.
summaryList_noNull=purrr::compact(summaryList)
gene_indices = which(!sapply(summaryList, is.null))
processed_gene_list = gene_list[gene_indices, ]
if (length(summaryList_noNull) > 0) {
  # record Overlaps withPE byCategories (chip-seq/atac-seq only)
  print(paste0("Aggregating results from ", length(summaryList_noNull), " genes."))
  all_counts_df = purrr::imap_dfr(summaryList_noNull, function(.x, .y) {
    # Get name from the filtered gene list
    current_gene_name = processed_gene_list$geneName[.y]
    if (!is.null(.x$counts)) {
      .x$counts %>% mutate(gene_name = current_gene_name)
    }
  })
  if (nrow(all_counts_df) > 0) {
    scaffold_counts = all_counts_df %>% distinct(regType, type)
    
    total_counts_summary = all_counts_df %>% 
      group_by(regType, type) %>% 
      summarise(total_count = sum(count), .groups = "drop") %>% 
      right_join(scaffold_counts, by = c("regType", "type")) %>% 
      mutate(total_count = coalesce(total_count, 0L))
    
    write.csv(total_counts_summary, 
              paste0('Overlaps_withPE_byCategories_chr', chr_num, '.csv'), 
              quote = FALSE, row.names = FALSE)
  }
  
# treat 2nd and 3rd element together: 3d array and details array
sumCount_list = list(); nCount_list = list()

for (i in seq_along(summaryList_noNull)) {
  item = summaryList_noNull[[i]]
  gName = processed_gene_list$geneName[i]
  # weightedSum
  if (!is.null(item$summaryMat)) {
    sumCount_list[[i]] = item$summaryMat %>%
      pivot_longer(
        cols = -matrix_row_type, 
        names_to = "individual", 
        values_to = "value"
      ) %>%
      dplyr::rename(category = matrix_row_type) %>%
      mutate(gene_name = gName, .before = 1)
  }
  
  # counts
  if (!is.null(item$detailMat)) {
    nCount_list[[i]] = item$detailMat %>%
      pivot_longer(
        cols = -matrix_row_type, 
        names_to = "individual", 
        values_to = "value" 
      ) %>%
      dplyr::rename(category = matrix_row_type) %>%
      mutate(gene_name = gName, .before = 1)
  }
}
# combine
temp_sum_tidy_df = bind_rows(sumCount_list)
temp_n_tidy_df   = bind_rows(nCount_list)

# transform manually to 3rd array
all_genes = unique(temp_sum_tidy_df$gene_name)
all_cats  = unique(temp_sum_tidy_df$category)
all_inds  = unique(temp_sum_tidy_df$individual)

weightSum_3d = array(
  data = NA_real_, 
  dim = c(length(all_genes), length(all_cats), length(all_inds)),
  dimnames = list(all_genes, all_cats, all_inds)
)

# Map Data to Array Indices
idx_mat_w = cbind(
  match(temp_sum_tidy_df$gene_name, all_genes),
  match(temp_sum_tidy_df$category, all_cats),
  match(temp_sum_tidy_df$individual, all_inds)
)  
# Assign Values
weightSum_3d[idx_mat_w] = temp_sum_tidy_df$value
save(weightSum_3d, file=paste0('WeightSums_3dmat_chr', chr_num, '_by_gene_category_ind.Rdata'))


# create details array (same dimension as weightSum_3d)
details_3d_array = array(
  list(NULL), 
  dim = c(length(all_genes), length(all_cats), length(all_inds)),
  dimnames = list(all_genes, all_cats, all_inds)
)

idx_mat_d = cbind(
  match(temp_n_tidy_df$gene_name, all_genes),
  match(temp_n_tidy_df$category, all_cats),
  match(temp_n_tidy_df$individual, all_inds)
)
details_3d_array[idx_mat_d] = temp_n_tidy_df$value
# add name for the value vector
details_3d_array[] = lapply(details_3d_array, function(x) {
  if (!is.null(x)) { 
    names(x) = c('n', 'total_width')
  }
  return(x)
})
save(details_3d_array, file=paste0('CombinedDetails_3dmat_chr', chr_num, '_by_gene_category_ind.Rdata'))
}