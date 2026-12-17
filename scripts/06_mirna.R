## 06_mirna.R -- Step 8: miRNA arm. voom on raw counts (mean CPM>1), STR 0-6 y vs >6 y (6 vs 6), region x age (16 regions,
## donor block), hemisphere (L/R suffix) sensitivity, TargetScan 8.0 conserved targets among Tier-1 genes (miRTarBase not retrievable,
## decision D-017), miRNA-mRNA association over matched donor-region pairs (lmer, donor random intercept).
source(file.path("ga1/scripts","00_config.R")); suppressPackageStartupMessages({library(lme4); library(lmerTest)})
MR <- readRDS(file.path(CACHE,"mirna.rds")); M <- MR$M; mi <- as.data.table(MR$mi)
R <- readRDS(file.path(CACHE,"rnaseq.rds")); logE <- R$logE; cs <- R$cs; rs <- R$rs; ens_of <- setNames(rs$ensembl_gene_id, rs$gene_symbol)
mi[, `:=`(sample=sample_name, hemisphere=suffix)]
mi <- mi[!is.na(age_years_since_birth)]                       # drops H376.VII.50 (no age)
mi[, grp := factor(ifelse(window=="0-6y","early","late"), levels=c("late","early"))]; mi[, isSTR := as.integer(region=="STR")]
M <- M[, mi$sample]
keep <- rowMeans(cpm(M)) > 1; dge <- calcNormFactors(DGEList(M[keep,]))
cat("miRNAs kept:", sum(keep), "\n")
## ---- STR 6 vs 6 ----
sm <- mi[region=="STR"]; d1 <- dge[, sm$sample]; d1 <- calcNormFactors(d1)
v1 <- voom(d1, model.matrix(~ grp, sm)); f1 <- eBayes(lmFit(v1, model.matrix(~ grp, sm)))
strDE <- as.data.table(topTable(f1, coef="grpearly", number=Inf, sort.by="none", confint=TRUE), keep.rownames="mirna")
v1h <- voom(d1, model.matrix(~ grp + hemisphere, sm)); f1h <- eBayes(lmFit(v1h, model.matrix(~ grp + hemisphere, sm)))
strDE[, `:=`(logFC_hemi_adj = topTable(f1h, coef="grpearly", number=Inf, sort.by="none")$logFC, p_hemi_adj = topTable(f1h, coef="grpearly", number=Inf, sort.by="none")$P.Value)]
## ---- Region x age (all 16 regions), donor block ----
des <- model.matrix(~ factor(region) + grp + grp:isSTR, mi); des <- des[, colnames(des)!="grplate:isSTR"]
v2 <- voom(dge, des); dc <- duplicateCorrelation(v2, des, block=mi$donor)
v2 <- voom(dge, des, block=mi$donor, correlation=dc$consensus); dc <- duplicateCorrelation(v2, des, block=mi$donor)
f2 <- eBayes(lmFit(v2, des, block=mi$donor, correlation=dc$consensus))
intDE <- as.data.table(topTable(f2, coef="grpearly:isSTR", number=Inf, sort.by="none", confint=TRUE), keep.rownames="mirna")
ageDE <- as.data.table(topTable(f2, coef="grpearly", number=Inf, sort.by="none"), keep.rownames="mirna")
cat("miRNA donor consensus correlation", dc$consensus, "\n")
## ---- TargetScan conserved targets of Tier-1 genes ----
ts <- fread(file.path(CACHE,"ts","Summary_Counts.default_predictions.txt"))[`Species ID`==9606]
fam <- fread(file.path(CACHE,"ts","miR_Family_Info.txt"))[`Species ID`==9606, .(family=`Seed+m8`, mirna=`MiRBase ID`)]  # Summary_Counts keys families by seed
T1G <- c("AASS","AADAT","DHTKD1","SLC13A3","GRIN2A","GRIN2B","SLC1A2","SLC1A3")
tg <- unique(ts[`Gene Symbol` %in% T1G & `Total num conserved sites` >= 1, .(gene=`Gene Symbol`, family=`miRNA family`, n_cons=`Total num conserved sites`, wcs=`Cumulative weighted context++ score`)])
tg <- merge(tg, fam, by="family", allow.cartesian=TRUE)[mirna %in% rownames(dge)]
tg <- tg[, .(n_cons=max(n_cons), wcs=min(wcs)), by=.(gene, mirna, family)]
fwrite(tg, file.path(OUT,"results/tables/mirna_targetscan_tier1_targets.csv"))
cand <- unique(tg$mirna); cat("expressed miRNAs with conserved Tier-1 targets:", length(cand), "pairs:", nrow(tg), "\n")
## FDR families: Tier 2 = candidate miRNAs (targeting Tier-1 genes); Tier 3 = all expressed miRNAs
for (x in list(strDE, intDE, ageDE)) { x[, fdr_all := p.adjust(P.Value,"BH")]; x[mirna %in% cand, fdr_cand := p.adjust(P.Value,"BH")] }
mk <- function(x, contrast, nlab) x[, .(feature_id=mirna, symbol=mirna, module="miRNA", tier=ifelse(mirna %in% cand,"Tier 2","Tier 3"),
  dataset="BrainSpan small RNA-seq", contrast, effect_size=logFC, ci_low=if ("CI.L" %in% names(x)) CI.L else NA, ci_high=if ("CI.R" %in% names(x)) CI.R else NA,
  p=P.Value, fdr=ifelse(mirna %in% cand, fdr_cand, fdr_all), fdr_family=ifelse(mirna %in% cand, sprintf("T2-miR (%d candidate miRNAs)", length(cand)), sprintf("all %d expressed miRNAs", nrow(x))),
  n=nlab, direction_observed=ifelse(logFC>0,"early>late","early<late"), fdr_all_mirnas=fdr_all, targets_tier1=sapply(mirna, function(m) paste(sort(unique(tg[mirna==m]$gene)), collapse=";")))]
mirDE <- rbind(mk(strDE, "STR 0-6 y vs >6 y (log2FC)", "6 vs 6")[, `:=`(logFC_hemisphere_adjusted=strDE$logFC_hemi_adj, p_hemisphere_adjusted=strDE$p_hemi_adj)],
               mk(intDE, "interaction STR vs other regions x age", sprintf("%d samples / %d donors", nrow(mi), uniqueN(mi$donor))),
               mk(ageDE, "age main effect, non-STR regions (0-6 y vs >6 y)", sprintf("%d samples / %d donors", nrow(mi), uniqueN(mi$donor))), fill=TRUE)
write_std(mirDE, "T2_mirna_age_region")

## ---- miRNA-mRNA association over matched donor-region pairs ----
cs2 <- cs[donor != "H376.VIII.53"]                           # QC-flagged donor (D-013)
mp <- merge(mi[, .(msample=sample, donor, region, grp)], cs2[, .(rsample=sample, donor, region)], by=c("donor","region"))
cat("matched pairs used:", nrow(mp), "donors:", uniqueN(mp$donor), "\n")
lc <- cpm(dge, log=TRUE, prior.count=1)
assoc <- rbindlist(lapply(seq_len(nrow(tg)), function(i) { g <- tg$gene[i]; m <- tg$mirna[i]
  d <- data.table(y=logE[ens_of[g], mp$rsample], x=as.numeric(scale(lc[m, mp$msample])), region=mp$region, donor=mp$donor, grp=mp$grp)
  f0 <- suppressMessages(lmer(y ~ x + region + (1|donor), d)); f1 <- suppressMessages(lmer(y ~ x + region + grp + (1|donor), d))
  c0 <- summary(f0)$coefficients["x",]; c1 <- summary(f1)$coefficients["x",]
  data.table(gene=g, mirna=m, n_pairs=nrow(d), beta=c0["Estimate"], se=c0["Std. Error"], p=c0["Pr(>|t|)"],
             beta_age_adj=c1["Estimate"], p_age_adj=c1["Pr(>|t|)"],
             r_STR=suppressWarnings(cor(d[region=="STR"]$x, d[region=="STR"]$y)), n_STR=sum(d$region=="STR")) }))
assoc[, `:=`(fdr=p.adjust(p,"BH"), fdr_age_adj=p.adjust(p_age_adj,"BH"))]
fwrite(assoc[order(p)], file.path(OUT,"results/tables/T2_mirna_mrna_association.csv"))
## Candidate regulators: negative association (FDR<0.10), miRNA age effect in STR or STR-specific (p<0.05), target with Tier-1 age signal
cr <- merge(assoc[beta<0 & fdr<0.10], strDE[, .(mirna, str_logFC=logFC, str_p=P.Value)], by="mirna")
cr <- merge(cr, intDE[, .(mirna, int_logFC=logFC, int_p=P.Value)], by="mirna")[str_p<0.05 | int_p<0.05]
fwrite(cr[order(fdr)], file.path(OUT,"results/tables/T2_mirna_candidate_regulators.csv"))
saveRDS(list(strDE=strDE, intDE=intDE, assoc=assoc, tg=tg, mi=mi, lc=lc, mp=mp), file.path(CACHE,"mirna_results.rds"))
cat("done 06\n")

