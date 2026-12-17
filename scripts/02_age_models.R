## 02_age_models.R -- Step 3: Tier 1 family T1-A (STR 0-6 y vs >6 y), Tier 2 descriptive genes, genome-wide (Tier 3),
## prespecified sensitivity analyses (LOO, sex, 2-y cutoff, continuous log-age, RNA-quality proxy, exon array, E-MTAB-6814).
source(file.path("ga1/scripts","00_config.R"))
R <- readRDS(file.path(CACHE,"rnaseq.rds")); E <- R$E; logE <- R$logE; cs <- R$cs; rs <- R$rs; keep_str <- R$keep_str
sym <- setNames(rs$gene_symbol, rs$ensembl_gene_id); ens_of <- setNames(rs$ensembl_gene_id, rs$gene_symbol)
## RNA-quality proxy: log2 share of RPKM in rRNA/snRNA/7SL/Y/snoRNA genes (see decisions D-013)
nc <- grepl("^(RN5-8S|RN18S|RN28S|RNA5|RNU|RNY|RN7S|SNOR|MTRNR)", rs$gene_symbol)
cs[, qual_ncRNA := log2(colSums(E[nc, sample]) / colSums(E[, sample]))]
str <- cs[region=="STR" & window %in% c("0-6y",">6y")][order(age_years_since_birth)]
str[, grp := factor(ifelse(window=="0-6y","early","late"), levels=c("late","early"))]
str[, lage := log2(age_years_since_birth + 40/52)]
t1ens <- ens_of[c("AASS","AADAT","DHTKD1","SLC13A3","GRIN2B","GRIN2A","SLC1A2","SLC1A3")]
genes <- union(names(keep_str)[keep_str], ens_of[STUDY])

hedges <- function(x, g) { a <- x[g=="early"]; b <- x[g=="late"]; n1 <- length(a); n2 <- length(b)
  sp <- sqrt(((n1-1)*var(a)+(n2-1)*var(b))/(n1+n2-2)); d <- (mean(a)-mean(b))/sp; J <- 1-3/(4*(n1+n2)-9); g <- J*d
  se <- sqrt((n1+n2)/(n1*n2) + g^2/(2*(n1+n2))); c(g=g, g_lo=g-1.96*se, g_hi=g+1.96*se) }

## Fit limma-trend on a matrix Y (genes x samples) with design; adds the GRIN2B/GRIN2A ratio row; returns topTable for coef
fit_lt <- function(Y, design, coef, ratio=TRUE) {
  if (ratio) { r <- Y[t1ens["GRIN2B"],] - Y[t1ens["GRIN2A"],]; Y <- rbind(Y, RATIO=r) }
  fit <- lmFit(Y, design)
  if (ratio) fit$Amean["RATIO"] <- mean(fit$Amean[c(t1ens["GRIN2B"], t1ens["GRIN2A"])])
  fit <- eBayes(fit, trend=TRUE); tt <- topTable(fit, coef=coef, number=Inf, sort.by="none", confint=TRUE)
  tt$feature_id <- rownames(Y); as.data.table(tt) }  # sort.by='none' keeps row order

## ---------- Primary T1-A ----------
Y <- logE[genes, str$sample]
des <- model.matrix(~ grp, str)
tt <- fit_lt(Y, des, "grpearly")
tt[, symbol := ifelse(feature_id=="RATIO","GRIN2B/GRIN2A ratio", sym[feature_id])]
Yr <- rbind(Y, RATIO = Y[t1ens["GRIN2B"],]-Y[t1ens["GRIN2A"],])
hg <- t(apply(Yr[tt$feature_id,], 1, hedges, g=as.character(str$grp))); tt <- cbind(tt, hg)
dir_obs <- function(lfc) ifelse(lfc>0,"early>late","early<late")
SESOI <- 0.5
outcome <- function(lfc, lo, hi, fdr, pred) ifelse(fdr<0.05 & dir_obs(lfc)==pred & abs(lfc)>=SESOI, "consistent with prediction",
  ifelse(fdr<0.05 & dir_obs(lfc)!=pred, "opposite to prediction", ifelse(lo > -SESOI & hi < SESOI, "negligible", "inconclusive")))
t1 <- merge(TIER1, tt, by.x="feature", by.y="symbol", sort=FALSE)[order(hyp)]
t1[, `:=`(fdr = p.adjust(P.Value, "BH"), fdr_family="T1-A (7 tests)")]
t1[, `:=`(direction_observed = dir_obs(logFC))]
t1[, outcome := outcome(logFC, CI.L, CI.R, fdr, direction_predicted)]
T1A <- t1[, .(feature_id, symbol=feature, hypothesis=hyp, module=ifelse(feature=="GRIN2B/GRIN2A ratio","Glutamatergic",module_of[feature]),
  tier="Tier 1", dataset="BrainSpan RNA-seq", contrast="STR 0-6 y vs >6 y (log2FC early-late)", effect_size=logFC,
  ci_low=CI.L, ci_high=CI.R, p=P.Value, fdr, fdr_family, n="5 vs 9", direction_predicted, direction_observed,
  moderated_t=t, hedges_g=g, hedges_g_lo=g_lo, hedges_g_hi=g_hi, mean_log2rpkm=AveExpr, outcome)]
write_std(T1A, "T1A_striatum_age_tier1")

## ---------- Tier 2 descriptive: remaining study genes ----------
oth <- setdiff(STUDY, c("AASS","AADAT","DHTKD1","SLC13A3","SLC1A2","SLC1A3"))
t2 <- tt[symbol %in% oth]; t2[, fdr := p.adjust(P.Value,"BH")]
lev <- fread(file.path(OUT,"results/tables/qc_study_gene_levels_STR.csv"))
t2 <- merge(t2, lev[,.(symbol, median_rpkm_STR_postnatal, floor_flag)], by="symbol")
T2 <- t2[, .(feature_id, symbol, module=module_of[symbol], tier="Tier 2", dataset="BrainSpan RNA-seq",
  contrast="STR 0-6 y vs >6 y (log2FC early-late)", effect_size=logFC, ci_low=CI.L, ci_high=CI.R, p=P.Value, fdr,
  fdr_family=paste0("T2-desc (",.N," genes)"), n="5 vs 9", direction_predicted=NA, direction_observed=dir_obs(logFC),
  hedges_g=g, hedges_g_lo=g_lo, hedges_g_hi=g_hi, median_rpkm_STR_postnatal, floor_flag, added_gene = symbol %in% ADDED)][order(module, symbol)]
write_std(T2, "T2_striatum_age_study_genes")
## Genome-wide (Tier 3)
gw <- tt[feature_id!="RATIO"]; gw[, fdr := p.adjust(P.Value,"BH")]
write_std(gw[, .(feature_id, symbol, module=module_of[symbol], tier="Tier 3", dataset="BrainSpan RNA-seq",
  contrast="STR 0-6 y vs >6 y", effect_size=logFC, ci_low=CI.L, ci_high=CI.R, p=P.Value, fdr, fdr_family="genome-wide",
  n="5 vs 9", direction_observed=dir_obs(logFC), moderated_t=t, mean_log2rpkm=AveExpr)], "T3_striatum_age_genomewide")
saveRDS(list(tt=tt, str=str), file.path(CACHE,"t1a_fit.rds"))

## ---------- Sensitivity analyses (Tier 1 features) ----------
t1ids <- T1A$feature_id; sens <- list()
grab <- function(tt, label, coef_label="log2FC early-late") { x <- tt[feature_id %in% t1ids]
  data.table(feature_id=x$feature_id, analysis=label, estimate=x$logFC, ci_low=x$CI.L, ci_high=x$CI.R, p=x$P.Value, scale=coef_label) }
sens[["primary"]] <- grab(tt, "primary")
sens[["sex"]] <- grab(fit_lt(Y, model.matrix(~ grp + sex, str), "grpearly"), "+ sex")
sens[["quality"]] <- grab(fit_lt(Y, model.matrix(~ grp + qual_ncRNA, str), "grpearly"), "+ RNA-quality proxy")
str2 <- copy(str)[, grp2 := factor(ifelse(age_years_since_birth<=2,"early","late"), levels=c("late","early"))]
sens[["cut2"]] <- grab(fit_lt(Y, model.matrix(~ grp2, str2), "grp2early"), "cutoff 2 y (3 vs 11)")
cont <- fit_lt(Y, model.matrix(~ lage, str), "lage")
sens[["cont"]] <- grab(cont, "continuous log2 age (slope)", "log2FC per doubling of age")
for (i in seq_len(nrow(str))) { s <- str[-i]
  sens[[paste0("loo",i)]] <- grab(fit_lt(Y[, s$sample], model.matrix(~ grp, s), "grpearly"), paste0("LOO -", str$donor[i])) }
## Exon array cross-check (STR 4 vs 9)
AR <- readRDS(file.path(CACHE,"array.rds")); A <- AR$A; ca <- AR$ca
sa <- ca[region=="STR" & window %in% c("0-6y",">6y")]; sa[, grp := factor(ifelse(window=="0-6y","early","late"), levels=c("late","early"))]
Ya <- A[, sa$sample]; Ya <- Ya[rowMeans(Ya) > quantile(rowMeans(Ya), .2) | rownames(Ya) %in% t1ens, ]
ta <- fit_lt(Ya, model.matrix(~ grp, sa), "grpearly"); sens[["array"]] <- grab(ta, "exon array (4 vs 9)", "log2 difference (array)")
## E-MTAB-6814 forebrain (postnatal 8 vs 15), voom on raw counts
e <- new.env(); load(file.path(RAW,"E-MTAB-6814-atlasExperimentSummary.Rdata"), envir=e)
se <- e$experiment_summary$rnaseq; cd <- as.data.table(as.data.frame(SummarizedExperiment::colData(se)), keep.rownames="run")
cnt <- SummarizedExperiment::assay(se, "counts")
cd[, yrs := sapply(age, function(a){v<-as.numeric(sub(" .*","",a)); u<-sub(".* ","",a)
   switch(u, day=v/365.25, month=v/12, year=v, week=(v-40)/52, NA)})]
fb <- cd[organism_part=="forebrain" & yrs >= 0]; fb[, grp := factor(ifelse(yrs<=6,"early","late"), levels=c("late","early"))]
## Map Tier-1 symbols to current Ensembl IDs via the Atlas table (IDs changed since Gencode v10, e.g. GRIN2B)
amap <- fread(file.path(RAW,'E-MTAB-6814-query-results.tpmss.tsv'), skip='Gene ID', select=1:2, col.names=c('id','name'))
t1ens_e <- setNames(amap$id[match(names(t1ens), amap$name)], names(t1ens)); stopifnot(!anyNA(t1ens_e), all(t1ens_e %in% rownames(cnt)))
dge <- DGEList(cnt[, fb$run]); kk <- filterByExpr(dge, group=fb$grp) | rownames(dge) %in% t1ens_e; dge <- calcNormFactors(dge[kk,, keep.lib.sizes=FALSE])
v <- voom(dge, model.matrix(~ grp, fb)); Ye <- v$E
r <- Ye[t1ens_e["GRIN2B"],]-Ye[t1ens_e["GRIN2A"],]; fe <- eBayes(lmFit(rbind(Ye, RATIO=r), model.matrix(~ grp, fb)))
te <- as.data.table(topTable(fe, coef="grpearly", number=Inf, sort.by="none", confint=TRUE), keep.rownames="feature_id")
te[, feature_id := ifelse(feature_id=="RATIO","RATIO", t1ens[match(feature_id, t1ens_e)])]; te <- te[!is.na(feature_id)]
sens[["emtab"]] <- grab(te, sprintf("E-MTAB-6814 forebrain (%d vs %d)", sum(fb$grp=="early"), sum(fb$grp=="late")), "log2FC (voom)")
S <- rbindlist(sens); S <- merge(S, T1A[,.(feature_id, symbol, direction_predicted)], by="feature_id")
S[, direction_observed := dir_obs(estimate)]
fwrite(S[order(symbol, analysis)], file.path(OUT,"results/tables/T1A_sensitivity_long.csv"))
loo <- S[grepl("^LOO", analysis), .(loo_min=min(estimate), loo_max=max(estimate), loo_sign_flips=sum(sign(estimate)!=sign(T1A[feature_id==.BY$feature_id]$effect_size))), by=feature_id]
wide <- dcast(S[!grepl("^LOO", analysis)], feature_id + symbol ~ analysis, value.var="estimate")
fwrite(merge(wide, loo, by="feature_id"), file.path(OUT,"results/tables/T1A_sensitivity_summary.csv"))
## Trajectory data (all STR incl. prenatal) for figures
traj <- cs[region=="STR", .(sample, donor, age_years_since_birth, window, sex)]
for (g in c("AASS","AADAT","DHTKD1","SLC13A3","GRIN2B","GRIN2A","SLC1A2","SLC1A3")) traj[[g]] <- logE[ens_of[g], traj$sample]
traj[, `GRIN2B/GRIN2A ratio` := GRIN2B - GRIN2A]
fwrite(traj, file.path(OUT,"data/processed/str_tier1_log2rpkm_all_ages.csv"))
fwrite(cs[,.(sample, donor, region, window, qual_ncRNA)], file.path(OUT,"data/processed/rnaseq_quality_proxy.csv"))
cat("done 02\n")

