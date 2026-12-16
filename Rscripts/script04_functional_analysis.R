# 2022.06.18. Anna Lovrics - finalized 2024.02.26.
# rank aggregation
# the input file is 33.1Gb, you may choose to work with the output files
# of this script: <ctype>_reduced_aggregated_drug_ranks.rds,
# where <ctype> is a core cell type or "all"

library(tibble)
library(dplyr)
library(readr) # to read files into tibble
library(TopKLists) # for rank aggregations
library(cmapR) # to read the cmap gctx files
library(here) # to handle file paths
library(fgsea)
library(msigdbr) # for the gene sets
#############################################

# folders
data_phase <-  file.path("Data", "CLUE")
data_repurpose <-  file.path("Data", "RepurposingHub")
data_calc <- file.path("Data","CLUE_calculated")
figfolder <- "Figures"
resfolder <- "Results"
folderFA <- file.path(resfolder, "Enrichment")
if (!file.exists(folderFA)) dir.create(folderFA)

# utility functions
source(here('Rscripts', 'utils.R'))
############################

# read in genes universe
geneinfo_file <- here(data_phase, "geneinfo_beta.txt") 
geneinfo <- read.table(geneinfo_file, sep="\t", header=T, quote = "") # 12328*7
# note - some ensembl id is missing which(geneinfo$ensembl_id=="\"\"")

#find the indices for the genes used
bing_indices <- which(geneinfo$feature_space == "best inferred")
bing_genes_ID <- geneinfo$ensembl_id[bing_indices]

am_both_file <- here(resfolder, "AMdrugs_top_bottom_genes.xlsx")
am_drug_both <- list()
am_drug_both[["upregulated"]] <- openxlsx::read.xlsx(am_both_file, sheet="upregulated")
am_drug_both[["downregulated"]] <- openxlsx::read.xlsx(am_both_file, sheet="downregulated")

#GSEA analysis for the contrasts with selected gene sets
# selected gene sets (GO:BP, CP:KEGG, hallmark)
category_names <- c("C5", "C2", "H")
subcategory_names <- c("GO:BP","CP:KEGG_MEDICUS", "")
prefix <- c("gobp_", "kegg_", "hallmark_")


# repeat for different coefficients
FA_list<- list()
for (gsi in c(1:length(category_names))){
  broad_name <- subcategory_names[gsi]
  folder_name <- ifelse(nchar(broad_name) > 0, broad_name, category_names[gsi])
  # create a folder
  folderenrres <- here(folderFA, folder_name)
  if (!file.exists(folderenrres)) dir.create(folderenrres)
  # use the actual genesets
  if (nchar(subcategory_names[gsi])>0){
    GO_db <- msigdbr(species= "Homo sapiens",
                     collection=category_names[gsi], subcollection = subcategory_names[gsi])
  } else {
    GO_db <- msigdbr(species= "Homo sapiens",  collection=category_names[gsi])
  }
 
  GO_db_list <- unique(GO_db[, c("ensembl_gene","gs_name")])
  GO_db_list <- split(x=GO_db_list$ensembl_gene, f=GO_db_list$gs_name)
  print(paste("GO_db_list ", folder_name, " created", sep = ""))
  for (direction in names(am_drug_both)){
    for (am_drug in names(am_drug_both[[direction]])){
      lname <- paste(am_drug, direction, sep="_")
      print(paste("processing", lname, sep=" "))
      # replace gene symbol with ensembl ID
      upreg_ID <- geneinfo$ensembl_id[match(
        am_drug_both[["upregulated"]][[am_drug]], geneinfo$gene_symbol
      )] 
      upreg_rank <- c(1:length(upreg_ID))
      names(upreg_rank) <- upreg_ID
      
      # remove genes not in universe 
      for (gsname in names(GO_db_list)){
        # keepgene <- which(GO_db_list[[gsname]] %in% names(fite$Amean))
        keepgene <- which(GO_db_list[[gsname]] %in% names(upreg_rank))
        GO_db_list[[gsname]] <- GO_db_list[[gsname]][keepgene]
      }
      # now the gene enrichment analysis
      # genes_universe <- names(fite$Amean)
      genes_universe <- bing_genes_ID
      set.seed(99)
      system.time( # keep track of elapsed time
        fgsea_res <- fgseaMultilevel(pathways = GO_db_list,
                                     stats = upreg_rank, 
                                     minSize = 0, 
                                     maxSize = 500, 
                                     eps = 0, 
                                     nPermSimple = 50000)
      )
      # if nonempty
      if (nrow(fgsea_res)>0){
        fgsea_res <- arrange(fgsea_res, -NES)
        # remove na rows
        omit <- which(is.na(fgsea_res$pval))
        if (length(omit) > 0) fgsea_res <- fgsea_res[-omit,]
        # write out leading edge genes' symbol as well
        fgsea_res$leadingSymbols <- fgsea_res$leadingEdge
        for (ri in 1:nrow(fgsea_res)){
          gsymbols <- geneinfo$gene_symbol[match(
            fgsea_res$leadingEdge[[ri]], geneinfo$ensembl_id)]
          fgsea_res$leadingEdge[[ri]] <- gsymbols
        }
        
        # add number of leading edge genes
        fgsea_res$count = lengths(fgsea_res$leadingEdge)
        
        # # add gene ratio & background ratio - review!!! also, do I really need it?
        # Nval <- nrow(fite$coefficients)
        # nval <- length(which(toptt_orig[[mcf]]$adj.P.Val<=0.05 & 
        #                        toptt_orig[[mcf]]$logFC>=1))
        # fgsea_res$GeneRatio <- fgsea_res$count/nval
        # fgsea_res$BgRatio <- fgsea_res$size/Nval
        
        # write to file (TO DO: for each antimalarial drug, write to a seperate tab)
        
        FA_list[[lname]] <- fgsea_res
      } else {
        FA_list[[lname]] <- NULL
        print(paste("no geneset found for", lname, sep=" "))
      }

    }
  }
  
  outfile <- file.path(folderenrres, "enriched_genesets_fgsea.xlsx")
  openxlsx::write.xlsx(FA_list, file = outfile, colNames=T, rowNames=F)
}
