#https://cran.r-project.org/web/packages/mixtools/vignettes/mixtools.pdf
library(mixtools)
library(flexmix)
library(mclust)
library(tidyverse)
library(densityClust)
#library(limma)
#library(affy)
library(readr)
library(readxl)
library(tidylog)
#library(DESeq2)
library(gmodels)
library(gtsummary)
library(multimode)

### Kabza et al 2015
# To understand better the factors contributing to keratoconus (KTCN), we performed comprehensive 
# transcriptome profiling of human KTCN corneas for the first time using an RNA-Seq approach. 
# Twenty-five KTCN and 25 non-KTCN corneas were enrolled # in this study. 
# After RNA extraction, total RNA libraries were prepared and sequenced. The discovery RNA-Seq analysis 
# (in eight KTCN and eight non-KTCN corneas) was conducted first, 
# after which the replication RNA-Seq experiment was performed on a 
# second set of samples (17 KTCN and 17 non-KTCN corneas). 
# Over 82% of the genes and almost 75% of the transcripts detected as differentially expressed 
# in KTCN and non-KTCN corneas were confirmed in the replication study using another set of samples. 
# We used these differentially expressed genes to generate a network of KTCN-deregulated genes. 
# We found an extensive disruption of collagen synthesis and maturation pathways, 
# as well as downregulation of the core elements of the TGF-β, Hippo, and Wnt signaling pathways 
# influencing corneal organization. This first comprehensive transcriptome profiling of human KTCN
# corneas points further to a complex etiology of KTCN

#50 subjects
GSE77938_raw <- read_delim("./RNA-Seq Algorithm/GSE77938/GSE77938_raw_counts_GRCh38.p13_NCBI.tsv", 
                           delim = "\t", escape_double = FALSE, guess_max = 100000,
                           trim_ws = TRUE)

#25 per group
GSE77938_metadata = read_xlsx("./RNA-Seq Algorithm/GSE77938/metadata.xlsx") %>%
  mutate(group = substr(GroupId, 1, 2))
#from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE77938
table(GSE77938_metadata$group)

# Differential expression analyses were performed separately for the discovery and replication data sets
# using DESeq2 and edgeR packages
#n = 8 + 8 discovery
GSE77938_discovery <- read_excel("./RNA-Seq Algorithm/GSE77938/GSE77938_discovery_gene_tpm_protein_coding_edit.xlsx", 
                                 sheet = "GSE77938_discovery_gene_tpm")
#n = 17 + 17 replication
GSE77938_replication <- read_excel("./RNA-Seq Algorithm/GSE77938/GSE77938_replication_gene_tpm_protein_coding.xlsx")

table(GSE77938_discovery$`Gene biotype`)

GSE77938 = full_join(GSE77938_discovery, GSE77938_replication, by = c("GeneID", "Gene symbol", "Gene biotype"))

#Fix the mismatches
#28 mismatches? it's EXCEL!!! SEP2 SEP15 MARCH1 
mismatch1 = anti_join(GSE77938_discovery, GSE77938_replication, by = c("GeneID", "Gene symbol", "Gene biotype"))
mismatch2 = anti_join(GSE77938_replication, GSE77938_discovery, by = c("GeneID", "Gene symbol", "Gene biotype"))

GSE77938 = inner_join(GSE77938_discovery, GSE77938_replication, by = c("GeneID", "Gene symbol", "Gene biotype"))

GSE77938 = GSE77938 %>% select(-c(`Gene biotype`, KR_sum:`KC StdDev.x`, KC:`KR StdDev.y`))

#We want to know which genes are expressed in an individual
dat_long <-  GSE77938  %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) 
dat_long %>% ggplot(aes(x = value, color = name)) + geom_density() + theme(legend.position = "none")
dat_long %>% ggplot(aes(x = log(value + 1,2), color = name)) + geom_density() + theme(legend.position = "none")
dat_long %>%filter(name == "KC_35") %>%  ggplot(aes(x = log(value + 1,2), color = name)) + geom_density() + theme(legend.position = "none")
dat_long %>%filter(name == "KC_35") %>%  ggplot(aes(x = value , color = name)) + geom_density() + theme(legend.position = "none")
dat_long %>% filter(name == "KC_35") %>% pull(value)
#Can we do latent class model with two classes? 
test <- Mclust(data = log(dat_long %>% filter(name == "KC_35") %>% pull(value) + 1,2), 2)
BIC(test)
summary(test)
str(test)
test$parameters$mean
summary(test$z[,2])
table(test$classification)

#Questions: 
#Do I want to find the cute t off separately for each speciman?  

#Mode 
res <- locmodes(log(dat_long %>% filter(name == "KC_35") %>% pull(value) + 1,2), mod0 = 2, display = TRUE)
#Where do these come from?  
res$locations     # estimated mode locations
res$fvalue  # estimated cutpoints between modes
#This is all I see in the data.  
#res$locations


genes <- dat_long %>% filter(name == "KC_35")  %>% mutate(clust = test$classification)
genes %>% ggplot(aes(x = log(value+1,10), color = factor(clust))) + geom_density() + facet_wrap(~factor(clust), scales = "free_y")
mean(genes$value[test$classification == 1])
mean(genes$value[test$classification == 2])
mean(genes$value[test$classification == 3])

testnpEm <- npEM(log(dat_long %>% filter(name == "KC_35") %>% pull(value) + 1,2), mu0 = 2, maxiter = 10000)
testgammamixEm <- gammamixEM(log(dat_long %>% filter(name == "KC_35") %>% pull(value) + 1,2) + 0.01, k = 2)
plot(testgammamixEm)
str(testgammamixEm)
summary(testgammamixEm$posterior[,1] > 0.5)
#For visualization: 
#Split into two groups and then fit density estimates for each group.  
data <- log(dat_long %>% filter(name == "KC_35") %>% pull(value) + 1,2)
mix <- normalmixEM(data, k = 2, maxit = 1000)
plot(mix, which = 2)
summary(mix)


str(testnpEm)
table(testnpEm$posteriors[,1] > 0.5)

ctgf = GSE77938 %>% filter(`Gene symbol` == "CTGF") %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) %>%
  mutate(CTGF = value)












res <- locmodes(ctgf$CTGF, mod0 = 2, display = TRUE)
#Where do these come from?  
res$modes      # estimated mode locations
res$antimodes  # estimated cutpoints between modes
#This is all I see in the data.  
#res$locations


modetest(ctgf$CTGF, mod0 = 1)   # test for unimodality; small p-value would mean > 1 mode
modetest(ctgf$CTGF, mod0 = 2)   # test for bimodality


bwSJ = bw.SJ(ctgf$CTGF)
bwNRD = bw.nrd0(ctgf$CTGF)
nmodes(ctgf$CTGF, bw = bwSJ)
nmodes(ctgf$CTGF, bw = bwNRD)

ctgf %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = CTGF)) + 
  geom_density(color = "black", linewidth = 1, alpha = 0.4) +
  geom_density(aes(fill = Group), alpha = 0.4, color = NA) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal()

ctgf %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = CTGF)) + 
  geom_histogram() +
  theme_minimal()

d = density(ctgf$CTGF)
plot(d)

#estimated density at each point in the range below
dens_y <- d$y
#512 equally spaced values, starting slightly below and going slightly above the min and max of real data
dens_x <- d$x
#take the first global minimum
threshold <- dens_x[which.min(dens_y)]
threshold

local_min_idx <- which(diff(sign(diff(dens_y))) > 0) + 1
valleys_x <- dens_x[local_min_idx]
valleys_y <- dens_y[local_min_idx]

min(valleys_x)
sum(ctgf$value >= 81.88683)

plot(d, main = "CTGF")
rug(ctgf$value)

# add vertical lines at each valley
abline(v = valleys_x, col = "red", lwd = 2, lty = 2)

ctgf = ctgf %>%
  mutate(on = as.numeric(CTGF >= 81.88683)) %>%
  mutate(Group = substr(name, 1,2))

ctgf %>% select(on, Group) %>% tbl_summary(by = Group) %>% add_p()



tgfb3 = GSE77938 %>% filter(`Gene symbol` == "TGFB3") %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) %>%
  mutate(TGFB3 = value)


res <- locmodes(tgfb3$TGFB3, mod0 = 2, display = TRUE)
res$modes      # estimated mode locations
res$antimodes  # estimated cutpoints between modes

modetest(tgfb3$TGFB3, mod0 = 1)   # test for unimodality; small p-value would mean > 1 mode
modetest(tgfb3$TGFB3, mod0 = 2)   # test for bimodality

tgfb3 %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = TGFB3)) + 
  geom_density(color = "black", linewidth = 1, alpha = 0.4) +
  geom_density(aes(fill = Group), alpha = 0.4, color = NA) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal()

tgfb3 %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = TGFB3)) + 
  geom_histogram() +
  theme_minimal() 

d = density(tgfb3$TGFB3)
plot(d)

#estimated density at each point in the range below
dens_y <- d$y
#512 equally spaced values, starting slightly below and going slightly above the min and max of real data
dens_x <- d$x
#take the first global minimum
threshold <- dens_x[which.min(dens_y)]
threshold

local_min_idx <- which(diff(sign(diff(dens_y))) > 0) + 1
valleys_x <- dens_x[local_min_idx]
valleys_y <- dens_y[local_min_idx]

min(valleys_x)
sum(tgfb3$value >= 6.943603)

plot(d, main = "TGFB3")
rug(tgfb3$value)

# add vertical lines at each valley
abline(v = valleys_x, col = "red", lwd = 2, lty = 2)

tgfb3 = tgfb3 %>%
  mutate(on = as.numeric(TGFB3 >= 6.943603)) %>%
  mutate(Group = substr(name, 1,2))

tgfb3 %>% select(on, Group) %>% tbl_summary(by = Group) %>% add_p()


col21a1 = GSE77938 %>% filter(`Gene symbol` == "COL21A1") %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) %>%
  mutate(COL21A1 = value)

col21a1 %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = COL21A1)) + 
  geom_density(color = "black", linewidth = 1, alpha = 0.4) +
  geom_density(aes(fill = Group), alpha = 0.4, color = NA) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal()

col21a1 %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = COL21A1)) + 
  geom_histogram() +
  theme_minimal() 

d = density(col21a1$COL21A1)
plot(d)

#estimated density at each point in the range below
dens_y <- d$y
#512 equally spaced values, starting slightly below and going slightly above the min and max of real data
dens_x <- d$x
#take the first global minimum
threshold <- dens_x[which.min(dens_y)]
threshold

local_min_idx <- which(diff(sign(diff(dens_y))) > 0) + 1
valleys_x <- dens_x[local_min_idx]
valleys_y <- dens_y[local_min_idx]

min(valleys_x)
sum(col21a1$value >= 6.943603)

plot(d, main = "COL21A1")
rug(col21a1$value)

# add vertical lines at each valley
abline(v = valleys_x, col = "red", lwd = 2, lty = 2)


#GSE77938 = GSE77938 %>% filter(`Gene symbol` %in% c("CTGF", "TGFB3", )) 

stack = data.frame(
  gene_name = as.character(),
  threshold = as.numeric(),
  n_KC = as.numeric(),
  n_KR = as.numeric(),
  on_KC = as.numeric(),
  on_KR = as.numeric(),
  pct_kc = as.numeric(),
  pct_kr = as.numeric(),
  diff = as.numeric()
)

for (i in 1:19864) {
  
  curr_gene = GSE77938 %>% filter(row_number() == i) %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) 
  gene_name = curr_gene$`Gene symbol`[1]
  
  d = density(curr_gene$value)
  dens_y <- d$y
  dens_x <- d$x
  
  local_min_idx <- which(diff(sign(diff(dens_y))) > 0) + 1
  valleys_x <- dens_x[local_min_idx]
  valleys_y <- dens_y[local_min_idx]
  
  min = min(valleys_x)
  
  curr_gene = curr_gene %>%
    mutate(on = as.numeric(value >= min)) %>%
    mutate(Group = substr(name, 1,2)) %>%
    group_by(Group) %>%
    summarise(n = n(), on = sum(on), gene_name = gene_name, threshold = min)
  
  curr_gene = curr_gene %>% 
    pivot_wider(id_cols = c(gene_name, threshold), names_from = Group, values_from = c(n, on)) %>%
    mutate(pct_kc = on_KC / n_KC, pct_kr = on_KR / n_KR, diff = abs(pct_kc - pct_kr))
  
  stack = rbind(stack, curr_gene)
  
}

#Summarize across all genes
stack = stack %>% arrange(desc(diff), pct_kc)
write_csv(stack, "kabza_density.csv")


### largest difference detected

GPM6A = GSE77938 %>% filter(`Gene symbol` == "GPM6A") %>% pivot_longer(cols = c(starts_with("KC_"), starts_with("KR_"))) %>%
  mutate(GPM6A = value)

GPM6A %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = GPM6A)) + 
  geom_density(color = "black", linewidth = 1, alpha = 0.4) +
  geom_density(aes(fill = Group), alpha = 0.4, color = NA) +
  scale_fill_brewer(palette = "Set1") +
  theme_minimal()

GPM6A %>% mutate(Group = substr(name, 1,2)) %>% 
  ggplot(aes(x = GPM6A)) + 
  geom_histogram() +
  theme_minimal()

d = density(GPM6A$GPM6A)
plot(d)

#estimated density at each point in the range below
dens_y <- d$y
#512 equally spaced values, starting slightly below and going slightly above the min and max of real data
dens_x <- d$x
#take the first global minimum
threshold <- dens_x[which.min(dens_y)]
threshold

local_min_idx <- which(diff(sign(diff(dens_y))) > 0) + 1
valleys_x <- dens_x[local_min_idx]
valleys_y <- dens_y[local_min_idx]

min(valleys_x)
sum(GPM6A$value >= 10.39839)

plot(d, main = "GPM6A")
rug(GPM6A$value)

# add vertical lines at each valley
abline(v = valleys_x, col = "red", lwd = 2, lty = 2)

GPM6A = GPM6A %>%
  mutate(on = as.numeric(GPM6A >= 10.39839)) %>%
  mutate(Group = substr(name, 1,2))

GPM6A %>% select(on, Group) %>% tbl_summary(by = Group) %>% add_p()

res <- locmodes(GPM6A$GPM6A, mod0 = 2, display = TRUE)
res$modes      # estimated mode locations
res$antimodes  # estimated cutpoints between modes

modetest(GPM6A$GPM6A, mod0 = 1)   # test for unimodality; small p-value would mean > 1 mode
modetest(GPM6A$GPM6A, mod0 = 2)   # test for bimodality


bwSJ = bw.SJ(GPM6A$GPM6A)
bwNRD = bw.nrd0(GPM6A$GPM6A)
nmodes(GPM6A$GPM6A, bw = bwSJ)
nmodes(GPM6A$GPM6A, bw = bwNRD)


stack %>% summarise(nonident = sum(is.infinite(threshold)),
                    pos10 = sum(pct_kc > pct_kr + 0.10),
                    pos25 = sum(pct_kc > pct_kr + 0.25),
                    neg10 = sum(pct_kr > pct_kc + 0.10),
                    neg25 = sum(pct_kr > pct_kc + 0.25),
)

stack %>%
  mutate(Difference = pct_kc - pct_kr) %>%
  ggplot(aes(x = Difference)) +
  geom_histogram() +
  geom_vline(xintercept = c(-0.25, -0.1, 0.1, 0.25), 
             linetype = "dashed", 
             color = "red", 
             linewidth = 1) +
  theme_minimal()
