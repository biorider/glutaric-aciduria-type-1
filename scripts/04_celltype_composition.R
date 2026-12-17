## 04_celltype_composition.R -- Step 5: marker-based cell-type composition (BRETIGEA, McKenzie et al. 2018) and
## composition-adjusted re-tests of T1-A and T1-B. Replaces reference-based deconvolution (see decisions D-014).
source(file.path("ga1/scripts","00_config.R")); suppressPackageStartupMessages(library(BRETIGEA))
R <- readRDS(file.path(CACHE,"rnaseq.rds")); logE <- R$logE; cs <- R$cs; rs <- R$rs
ens_of <- setNames(rs$ensembl_gene_id, rs$gene_symbol); sym <- setNames(rs$gene_symbol, rs$ensembl_gene_id)
B <- readRDS(file.path(CACHE,"t1b_fit.rds")); prim <- B$prim; genes <- B$genes
t1ens <- ens_of[c("AASS","AADAT","DHTKD1","SLC13A3","GRIN2B","GRIN2A","SLC1A2","SLC1A3")]
X <- logE[, prim$sample]; s <- sym[rownames(X)]; o <- order(-rowMeans(X)); X <- X[o,]; s <- s[o]
X <- X[!duplicated(s) & !is.na(s) & s!="",]; rownames(X) <- sym[rownames(X)]
mk <- as.data.frame(markers_df_human_brain); mk <- mk[!mk$markers %in% STUDY,]   # study genes removed from marker sets
sc <- findCells(X, markers=mk, nMarker=50, method="SVD", scale=TRUE)
sc <- as.data.table(sc, keep.rownames="sample"); setnames(sc, c("sample","ast","end","mic","neu","oli","opc"))
prim <- merge(prim, sc, by="sample"); CT <- c("ast","end","mic","neu","oli","opc")
ctab <- rbindlist(lapply(CT, function(ct) rbindlist(lapply(c("STR","other"), function(rg) {
  d <- if (rg=="STR") prim[region=="STR", .(v=get(ct), grp)] else prim[region!="STR", .(v=mean(get(ct)), grp=grp[1]), by=donor]
  tt <- t.test(d$v[d$grp=="early"], d$v[d$grp=="late"])
  data.table(cell_type=ct, region=rg, n_early=sum(d$grp=="early"), n_late=sum(d$grp=="late"),
    mean_diff_early_minus_late=unname(tt$estimate[1]-tt$estimate[2]), ci_low=tt$conf.int[1], ci_high=tt$conf.int[2], p=tt$p.value) }))))
fwrite(ctab, file.path(OUT,"results/tables/celltype_scores_age_difference.csv"))
fwrite(prim[, c("sample","donor","region","window",CT), with=FALSE], file.path(OUT,"data/processed/celltype_scores_bretigea.csv"))
cor_tab <- rbindlist(lapply(names(t1ens), function(g) data.table(symbol=g, t(sapply(CT, function(ct) cor(logE[t1ens[g], prim$sample], prim[[ct]]))))))
fwrite(cor_tab, file.path(OUT,"results/tables/tier1_gene_celltype_correlation.csv"))
str <- prim[region=="STR"]
Y <- logE[union(names(R$keep_str)[R$keep_str], t1ens), str$sample]; Y <- rbind(Y, RATIO=Y[t1ens["GRIN2B"],]-Y[t1ens["GRIN2A"],])
adjA <- function(cov) { des <- model.matrix(as.formula(paste("~ grp +", paste(cov, collapse="+"))), str); fit <- lmFit(Y, des)
  fit$Amean["RATIO"] <- mean(fit$Amean[t1ens[c("GRIN2B","GRIN2A")]]); fit <- eBayes(fit, trend=TRUE)
  x <- as.data.table(topTable(fit, coef="grpearly", number=Inf, sort.by="none", confint=TRUE)); x[, feature_id := rownames(Y)]
  x[feature_id %in% c(t1ens,"RATIO")][, analysis := paste("T1-A +", paste(cov, collapse=" + "))] }
adjB <- function(cov) { sm <- copy(prim); sm[, region := factor(region)]
  des <- model.matrix(as.formula(paste("~ region + grp + grp:isSTR +", paste(cov, collapse="+"))), sm)
  des <- des[, colnames(des)!="grplate:isSTR"]; des <- des[, qr(des)$pivot[seq_len(qr(des)$rank)]]
  set.seed(SEED); gs <- union(sample(genes, 6000), t1ens); Yb <- logE[gs, sm$sample]; Yb <- rbind(Yb, RATIO=Yb[t1ens["GRIN2B"],]-Yb[t1ens["GRIN2A"],])
  dc <- duplicateCorrelation(Yb, des, block=sm$donor); fit <- lmFit(Yb, des, block=sm$donor, correlation=dc$consensus)
  fit$Amean["RATIO"] <- mean(fit$Amean[t1ens[c("GRIN2B","GRIN2A")]]); fit <- eBayes(fit, trend=TRUE)
  x <- as.data.table(topTable(fit, coef="grpearly:isSTR", number=Inf, sort.by="none", confint=TRUE)); x[, feature_id := rownames(Yb)]
  x[feature_id %in% c(t1ens,"RATIO")][, analysis := paste("T1-B +", paste(cov, collapse=" + "))] }
adj <- rbindlist(list(adjA(c("ast","neu")), adjA("ast"), adjB(c("ast","neu","oli","mic","end")), adjB(c("ast","neu"))), fill=TRUE)
adj[, symbol := ifelse(feature_id=="RATIO","GRIN2B/GRIN2A ratio", sym[feature_id])]; adj <- adj[!symbol %in% c("GRIN2B","GRIN2A")]
fwrite(adj[, .(symbol, feature_id, analysis, estimate=logFC, ci_low=CI.L, ci_high=CI.R, p=P.Value)], file.path(OUT,"results/tables/tier1_composition_adjusted.csv"))
saveRDS(prim, file.path(CACHE,"prim_with_celltypes.rds"))
cat("done 04\n")

