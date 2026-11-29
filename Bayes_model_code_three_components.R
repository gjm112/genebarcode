#KCN: https://loyolauniversitychicago-my.sharepoint.com/personal/mizilliox_luc_edu/_layouts/15/onedrive.aspx?id=%2Fpersonal%2Fmizilliox%5Fluc%5Fedu%2FDocuments%2FKCN&viewid=591186eb%2D43f5%2D4efe%2D854a%2D8e3831ef4667&sharingv2=true&fromShare=true&at=9&CID=476a767e%2D7028%2D4c6a%2D93c0%2D0031fd48f067&FolderCTID=0x0120001558966890C86F4BBAFA8B41E55465CF&view=0
#One drive folder: https://loyolauniversitychicago-my.sharepoint.com/personal/mizilliox_luc_edu/_layouts/15/onedrive.aspx?viewid=591186eb%2D43f5%2D4efe%2D854a%2D8e3831ef4667&sharingv2=true&fromShare=true&at=9&CID=f7935c6f%2Dd453%2D43ea%2D8b4b%2Df543f475ed55&FolderCTID=0x0120001558966890C86F4BBAFA8B41E55465CF&view=0

#KCN/Ramirez: https://loyolauniversitychicago-my.sharepoint.com/:x:/r/personal/mizilliox_luc_edu/_layouts/15/Doc.aspx?sourcedoc=%7BAAB8ED3A-50BE-4CD4-B478-2782578A051B%7D&file=GSE29402_Ramirez_BC_calls.xlsx&action=default&mobileredirect=true
#KCN/You: https://loyolauniversitychicago-my.sharepoint.com/:x:/r/personal/mizilliox_luc_edu/_layouts/15/Doc.aspx?sourcedoc=%7B248F9BA7-ACAC-496A-9AA3-526E133E72B2%7D&file=GSE112155_You_counts_table.xlsx&action=default&mobileredirect=true

#AMD/Kim: https://loyolauniversitychicago-my.sharepoint.com/:x:/r/personal/mizilliox_luc_edu/_layouts/15/Doc.aspx?sourcedoc=%7BD5AA0E57-1E17-4DC8-A0B6-840DD394E807%7D&file=GSE99248_Kim_norm_TPM.xlsx&action=default&mobileredirect=true
#AMD/Lyu: https://loyolauniversitychicago-my.sharepoint.com/:x:/r/personal/mizilliox_luc_edu/_layouts/15/Doc.aspx?sourcedoc=%7BD2086AFF-93B7-4FA7-B6CA-BCB6F569BF9F%7D&file=GSE155154_Lyu_norm_TPM.xlsx&action=default&mobileredirect=true

#keratoconus
#GSE112155 = You
#GSE77938 = Kabza

#AMD:
#GSE99248 = Kim

library(tidyverse)
library(densityClust)
library(readr)
library(readxl)
library(tidylog)
library(gmodels)
library(gtsummary)
library(multimode)


GSE77938_raw <- read_delim("./RNA-Seq Algorithm/GSE77938/GSE77938_raw_counts_GRCh38.p13_NCBI.tsv", 
                           delim = "\t", escape_double = FALSE, guess_max = 100000,
                           trim_ws = TRUE)

GSE77938_metadata = read_xlsx("./RNA-Seq Algorithm/GSE77938/metadata.xlsx") %>%
  mutate(group = substr(GroupId, 1, 2))

# Differential expression analyses were performed separately for the discovery and replication data sets
# using DESeq2 and edgeR packages
#n = 8 + 8 discovery
GSE77938_discovery <- read_excel("./RNA-Seq Algorithm/GSE77938/GSE77938_discovery_gene_tpm_protein_coding_edit.xlsx", 
                                 sheet = "GSE77938_discovery_gene_tpm")
#n = 17 + 17 replication
GSE77938_replication <- read_excel("./RNA-Seq Algorithm/GSE77938/GSE77938_replication_gene_tpm_protein_coding.xlsx")



mismatch1 = anti_join(GSE77938_discovery, GSE77938_replication, by = c("GeneID", "Gene symbol", "Gene biotype"))
mismatch2 = anti_join(GSE77938_replication, GSE77938_discovery, by = c("GeneID", "Gene symbol", "Gene biotype"))

#Fix excel nonsense
fix <- mismatch2 %>% select(GeneID,`Gene symbol`)
GSE77938_discovery <- GSE77938_discovery %>%  left_join(fix, by = "GeneID")
GSE77938_discovery <- GSE77938_discovery %>% mutate(`Gene symbol.x` = ifelse(is.na(`Gene symbol.y`),`Gene symbol.x`, `Gene symbol.y`)) %>% rename(`Gene symbol` = `Gene symbol.x`)  %>% select(-`Gene symbol.y`)

GSE77938 = inner_join(GSE77938_discovery, GSE77938_replication, by = c("GeneID", "Gene symbol", "Gene biotype"))

#Remove columns I don't need
GSE77938 = GSE77938 %>% select(-c(`Gene biotype`, KR_sum:`KC StdDev.x`, KC:`KR StdDev.y`))

#Pivot longer
GSE77938_long <- GSE77938 %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) %>% mutate(group = substring(name, 1, 2))

# GSE77938_long %>% filter(name == id) %>% filter(value > 0) %>% ggplot(aes(x = log(value), group = name)) + geom_density() + geom_vline(xintercept = 2.64, color = "red")
# GSE77938_long %>% ggplot(aes(x = log(value+1), group = name)) + geom_density()
# GSE77938_long %>% filter(name == id) %>% ggplot(aes(x = log(value+1,2), group = name)) + geom_density() + geom_vline(xintercept = 2.64, color = "red")

fit_list <- results <- list()
ids <- unique(GSE77938_long$name)
for (id in ids){ print(id)
  #Pull out a single individual
  y <- GSE77938_long %>% filter(name == id) %>% pull(value)
  logy <- log(y+1,2)
  
  data = list(
    N = length(logy),
    logy = logy
  )
  
  #Stan test
  library(rstan)
  fit_list[[id]] <- stan(file = "./normalmixture_withzeroes.stan.stan", data = data)
}
save(fit_list, file = "./fit_list_77938.RData")

results <- list()
#Now compute posterior probabilities
for (id in ids){ print(id)
  # Extract only what you need
  post <- rstan::extract(
    fit_list[[id]],
    pars = c("theta", "mu1", "delta", "sigma")
  )
  
  y <- GSE77938_long %>% filter(name == id) %>% pull(value)
  logy <- log(y+1,2)
  
  save(GSE77938_long, file = "./GSE77938_long.RData")
  
  library(parallel)
  
  S <- length(post$mu1)
  start <- Sys.time()
  prob_list <- mclapply(seq_len(S), function(s) {
    
    mu1_s   <- post$mu1[s]
    mu2_s   <- mu1_s + post$delta[s]
    sigma_s <- post$sigma[s]
    theta_s <- post$theta[s, ]
    
    out <- matrix(0, nrow = length(logy), ncol = 3)
    
    for (i in seq_along(logy)) {
      
      if (logy[i] == 0) {
        
        out[i, ] <- c(1, 0, 0)
        
      } else {
        
        logp <- c(
          -Inf,
          log(theta_s[2]) +
            dnorm(logy[i], mu1_s, sigma_s, log = TRUE),
          log(theta_s[3]) +
            dnorm(logy[i], mu2_s, sigma_s, log = TRUE)
        )
        
        out[i, ] <- exp(logp - max(logp))
        out[i, ] <- out[i, ] / sum(out[i, ])
      }
    }
    
    out
    
  }, mc.cores = detectCores() - 4)
  end <- Sys.time()
  end-start
  prob <- simplify2array(prob_list)
  prob <- aperm(prob, c(3,1,2))   # S × N × 3
  
  posterior_prob <- apply(prob, c(2,3), mean)
  
  colnames(posterior_prob) <- c(
    "zero",
    "low",
    "high"
  )
  
  
  y <- GSE77938_long %>% filter(name == id) %>% pull(value)
  logy <- log(y+1,2)
  gg <- GSE77938_long %>% filter(name == id) %>% pull(`Gene symbol`)
  results[[id]] <- data.frame(cbind(data.frame(id = id, gene_symbol = gg, y, logy),posterior_prob))
  
}

save(results, file = "./results_77938.RData")
load("./results_77938.RData")

results_stack <- do.call(rbind,results)

#Full list of genes were are interested in. 
#Get a list of unique genes from these
library(readxl)
KCN_genes <- read_xlsx("./Manuscript- Genomics/KCN_Genomics_Supplemental_Table_1.xlsx")
#Manual fixes
KCN_genes$Gene.Symbol[KCN_genes$Gene.Symbol == "ADGRV1 (GPR98)"] <- "GPR98"
KCN_genes$Gene.Symbol[KCN_genes$Gene.Symbol == "LOC100652886 /// LOC100653157 /// TGFBI"] <- "TGFBI"
KCN_genes$Gene.Symbol[KCN_genes$Gene.Symbol == "LOC100653024 /// LOC100653146 /// PTK2"] <- "PTK2"
KCN_genes$Gene.Symbol[KCN_genes$Gene.Symbol == "MAP3K19 (YSK4)"] <- "MAP3K19"

vec <- unique(KCN_genes$Gene.Symbol)
#These three genes are not in my results: "LTB2"   "MAP2KI" "PIK3RI"
#vec <- c("ANGPTL7","COL17A1","IL1RN","KERA","KRT12","KRT24","KRT3","LOX","PAX6","TACSTD2","PAX8","SLC39A5","TMEM106A")

out <- results_stack  %>% select(gene_symbol, id, high) %>% filter(gene_symbol %in% vec) %>% pivot_wider(names_from = "id", values_from = "high")

out_binary <- out %>% mutate(across(KC_35:KR_52, ~ as.integer(.x >= .5)))
out_binary  %>% view()

write.csv(out, "./out_77938.csv",row.names = FALSE)
write.csv(out_binary, "./out_binary_77938.csv",row.names = FALSE)


# 
# 
# 
# 
# post <- rstan::extract(fit_list[[id]])
# 
# phigh <- apply(post$p_high, 2,mean)
# plow <- apply(post$p_low, 2,mean)
# pzero <- apply(post$p_zero, 2,mean)
# 
# gg <- GSE77938_long %>% filter(name == id) %>% pull(`Gene symbol`)
# results[[id]] <- data.frame(gene_symbol = gg, y, logy,phigh,plow,pzero)
# 
# 
# library(rstan)
# 
# #Show that this is a reasonable model
# mu1 <- mean(post$mu1)
# mu2 <- mean(post$mu2)
# sigma <- mean(post$sigma)
# theta <- apply(post$theta,2,mean)
# 
# test <- c(rep(0,theta[1]*10000),rnorm(theta[2]*10000,mu1,sigma),rnorm(theta[3]*10000,mu2,sigma))
# ggplot(aes(x = test),data = data.frame(test)) + geom_density() + xlim(0,10)
# 
# # #test on ANGPTL7
# # ANGPTL7
# # COL17A1
# # IL1RN
# # KERA
# # KRT12
# # KRT24
# # KRT3
# # LOX
# # PAX6
# # TACSTD2
# # PAX8
# # SLC39A5
# # TMEM106A
