## 03_region_age.R -- Step 4: Tier 1 family T1-B (region x age interaction: STR vs other regions), per-region age effects,
## comparator sensitivities, and genome-wide STR-specific developmental shifts (Tier 3).
source(file.path("ga1/scripts","00_config.R"))
R <- readRDS(file.path(CACHE,"rnaseq.rds")); E <- R$E; logE <- R$logE; cs <- R$cs; rs <- R$rs
sym <- setNames(rs$gene_symbol, rs$ensembl_gene_id); ens_of <- setNames(rs$ensembl_gene_id, rs$gene_symbol)
q <- fread(file.path(OUT,"data/processed/rnaseq_quality_proxy.csv")); cs <- merge(cs, q[,.(sample,qual_ncRNA)], by="sample")
REG16 <- c("A1C","AMY","CBC","DFC","HIP","IPC","ITC","M1C","MD","MFC","OFC","S1C","STC","STR","V1C","VFC")
NEO <- c("A1C","DFC","IPC","ITC","M1C","MFC","OFC","S1C","STC","V1C","VFC"); SUB <- c("AMY","HIP","MD")
t1ens <- ens_of[c("AASS","AADAT","DHTKD1","SLC13A3","GRIN2B","GRIN2A","SLC1A2","SLC1A3")]
dir_obs <- function(x) ifelse(x>0,"early>late","early<late"); SESOI <- 0.5
post_all <- cs[window %in% c("0-6y",">6y") & region %in% REG16]
post_all[, grp := factor(ifelse(window=="0-6y","early","late"), levels=c("late","early"))]
post_all[, isSTR := as.integer(region=="STR")]
keep <- rowSums(E[, post_all$sample] >= 1) >= 0.2*nrow(post_all); genes <- union(names(keep)[keep], ens_of[STUDY])

fit_int <- function(sm, covars=NULL, genes_use=genes) {
  sm <- copy(sm); sm[, region := factor(region)]
  f <- as.formula(paste("~ region + grp + grp:isSTR", if (length(covars)) paste("+", paste(covars, collapse="+")) else ""))
  des <- model.matrix(f, sm); des <- des[, colnames(des) != "grplate:isSTR", drop=FALSE]
  des <- des[, qr(des)$pivot[seq_len(qr(des)$rank)], drop=FALSE]
  Y <- logE[genes_use, sm$sample]; Y <- rbind(Y, RATIO = Y[t1ens["GRIN2B"],]-Y[t1ens["GRIN2A"],])
  dc <- duplicateCorrelation(Y, des, block=sm$donor)
  fit <- lmFit(Y, des, block=sm$donor, correlation=dc$consensus)
  fit$Amean["RATIO"] <- mean(fit$Amean[t1ens[c("GRIN2B","GRIN2A")]]); fit <- eBayes(fit, trend=TRUE)
  cn <- grep("grpearly:isSTR", colnames(des), value=TRUE)
  tt <- as.data.table(topTable(fit, coef=cn, number=Inf, sort.by="none", confint=TRUE)); tt[, feature_id := rownames(Y)]
  tt[, consensus_cor := dc$consensus]; tt }

prim <- post_all[donor != "H376.VIII.53"]
tt <- fit_int(prim)
tt[, symbol := ifelse(feature_id=="RATIO","GRIN2B/GRIN2A ratio", sym[feature_id])]
## Per-region early-late effects (cell-means model with donor block) for figure/interpretation
cm_fit <- function(sm) { sm <- copy(sm); sm[, rg := factor(paste(region, grp, sep="_"))]
  des <- model.matrix(~ 0 + rg, sm); colnames(des) <- levels(sm$rg)
  Y <- logE[union(t1ens, ens_of[STUDY]), sm$sample]; Y <- rbind(Y, RATIO = Y[t1ens["GRIN2B"],]-Y[t1ens["GRIN2A"],])
  dc <- duplicateCorrelation(logE[genes, sm$sample], des, block=sm$donor)
  fit <- lmFit(Y, des, block=sm$donor, correlation=dc$consensus)
  regs <- sort(unique(as.character(sm$region)))
  cmx <- makeContrasts(contrasts=paste0(regs,"_early-",regs,"_late"), levels=des)
  f2 <- eBayes(contrasts.fit(fit, cmx))
  rbindlist(lapply(seq_along(regs), function(i) { x <- as.data.table(topTable(f2, coef=i, number=Inf, sort.by="none", confint=TRUE))
    x[, `:=`(feature_id=rownames(Y), region=regs[i])] })) }
reg_eff <- cm_fit(prim)
reg_eff[, symbol := ifelse(feature_id=="RATIO","GRIN2B/GRIN2A ratio", sym[feature_id])]
nreg <- prim[, .(n_early=sum(grp=="early"), n_late=sum(grp=="late")), by=region]
reg_eff <- merge(reg_eff, nreg, by="region")
fwrite(reg_eff[, .(symbol, feature_id, region, n_early, n_late, log2FC_early_minus_late=logFC, ci_low=CI.L, ci_high=CI.R, p=P.Value)][order(symbol, region)],
       file.path(OUT,"results/tables/T1B_per_region_age_effects.csv"))

t1 <- merge(TIER1, tt, by.x="feature", by.y="symbol", sort=FALSE)[order(hyp)]
t1[, fdr := p.adjust(P.Value,"BH")]
## STR effect and mean comparator effect (from per-region table) for interpretation
sE <- reg_eff[region=="STR", .(feature_id, str_lfc=logFC)]; oE <- reg_eff[region!="STR", .(other_mean_lfc=mean(logFC)), by=feature_id]
t1 <- merge(merge(t1, sE, by="feature_id"), oE, by="feature_id")[order(hyp)]
t1[, outcome := ifelse(fdr<0.05 & dir_obs(str_lfc)==direction_predicted & dir_obs(logFC)==direction_predicted, "striatum-specific, consistent with prediction",
                ifelse(fdr<0.05, "region-specific difference, not in predicted pattern", ifelse(CI.L > -SESOI & CI.R < SESOI, "negligible", "inconclusive")))]
T1B <- t1[, .(feature_id, symbol=feature, hypothesis=hyp, module=ifelse(feature=="GRIN2B/GRIN2A ratio","Glutamatergic",module_of[feature]), tier="Tier 1",
  dataset="BrainSpan RNA-seq", contrast="interaction: (STR early-late) - (other regions early-late)", effect_size=logFC, ci_low=CI.L, ci_high=CI.R,
  p=P.Value, fdr, fdr_family="T1-B (7 tests)", n=sprintf("%d samples / %d donors", nrow(prim), uniqueN(prim$donor)),
  direction_predicted, direction_observed=dir_obs(logFC), str_early_minus_late=str_lfc, other_regions_mean_early_minus_late=other_mean_lfc,
  donor_consensus_correlation=consensus_cor, outcome)]
write_std(T1B, "T1B_region_by_age_tier1")

## Sensitivities (Tier 1 features only -> restrict gene set for speed but keep >=5000 genes for the trend prior)
gs <- union(sample(genes, 6000), c(t1ens, ens_of[STUDY]))
sens <- list()
add <- function(tt, lab) { x <- tt[feature_id %in% T1B$feature_id]; data.table(feature_id=x$feature_id, analysis=lab, estimate=x$logFC, ci_low=x$CI.L, ci_high=x$CI.R, p=x$P.Value) }
sens$prim <- add(tt, "primary (15 comparator regions)")
sens$noCBC <- add(fit_int(prim[region!="CBC"], genes_use=gs), "comparator excl. CBC")
sens$neo <- add(fit_int(prim[region %in% c("STR",NEO)], genes_use=gs), "comparator neocortex (11)")
sens$sub <- add(fit_int(prim[region %in% c("STR",SUB)], genes_use=gs), "comparator AMY/HIP/MD")
sens$with53 <- add(fit_int(post_all, genes_use=gs), "incl. donor VIII.53")
sens$sex <- add(fit_int(prim, covars="sex", genes_use=gs), "+ sex")
sens$qual <- add(fit_int(prim, covars="qual_ncRNA", genes_use=gs), "+ RNA-quality proxy")
S <- merge(rbindlist(sens), T1B[,.(feature_id, symbol)], by="feature_id")
fwrite(S[order(symbol, analysis)], file.path(OUT,"results/tables/T1B_sensitivity_long.csv"))

## Genome-wide Tier 3: STR-specific developmental shift
gw <- tt[feature_id!="RATIO"]; gw[, fdr := p.adjust(P.Value,"BH")]
write_std(gw[, .(feature_id, symbol, module=module_of[symbol], tier="Tier 3", dataset="BrainSpan RNA-seq",
  contrast="interaction STR vs other regions x (0-6 y vs >6 y)", effect_size=logFC, ci_low=CI.L, ci_high=CI.R, p=P.Value, fdr,
  fdr_family="genome-wide", n=sprintf("%d samples / %d donors", nrow(prim), uniqueN(prim$donor)), direction_observed=dir_obs(logFC), moderated_t=t)],
  "T3_region_by_age_genomewide")
saveRDS(list(tt=tt, prim=prim, genes=genes), file.path(CACHE,"t1b_fit.rds"))
cat("done 03\n")

