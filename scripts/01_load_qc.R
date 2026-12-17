## 01_load_qc.R -- Step 2: load BrainSpan RNA-seq, exon array and miRNA; QC; PCA; matching; Figure 1.
## Inputs : data/genes_matrix_csv.zip, data/gene_array_matrix_csv.zip, data/MicroRNA.xls,
##          data/processed/sample_table_*.csv (from 00_metadata_audit.py)
## Outputs: cache/*.rds; results/tables/qc_*.csv; results/figures/Fig1_study_design.*
source(file.path(dirname(sys.frame(1)$ofile %||% "ga1/scripts/x"), "00_config.R"))
read_zip <- function(z, f) { td <- file.path(CACHE, sub(".zip","",z)); dir.create(td, showWarnings=FALSE)
  p <- file.path(td, f); if (!file.exists(p)) unzip(file.path(RAW, z), files=f, exdir=td); fread(p) }

## ---- RNA-seq (RPKM) ----
rs  <- read_zip("genes_matrix_csv.zip","rows_metadata.csv")
cs  <- fread(file.path(PROJ,"data/processed/sample_table_rnaseq.csv"))
ex  <- read_zip("genes_matrix_csv.zip","expression_matrix.csv")
stopifnot(ncol(ex)==nrow(cs)+1, nrow(ex)==nrow(rs), all(ex[[1]]==rs$row_num))
E <- as.matrix(ex[,-1]); rownames(E) <- rs$ensembl_gene_id; colnames(E) <- paste0("S", cs$column_num); rm(ex)
cs[, sample := paste0("S", column_num)]
logE <- log2(E + 1)
## ---- Exon array (log2 already per BrainSpan) ----
ra  <- read_zip("gene_array_matrix_csv.zip","rows_metadata.csv")
ca  <- fread(file.path(PROJ,"data/processed/sample_table_array.csv")); ca[, sample := paste0("A", column_num)]
ea  <- read_zip("gene_array_matrix_csv.zip","expression_matrix.csv")
A <- as.matrix(ea[,-1]); rownames(A) <- ra$ensembl_gene_id; colnames(A) <- ca$sample; rm(ea)
## ---- miRNA raw counts ----
mx <- readxl::read_excel(file.path(RAW,"MicroRNA.xls"), sheet="miRNA_rawCount")
M  <- as.matrix(mx[,-1]); rownames(M) <- mx[[1]]; mode(M) <- "numeric"
mi <- fread(file.path(PROJ,"data/processed/sample_table_mirna.csv")); stopifnot(all(mi$sample_name==colnames(M)))
mcpm <- cpm(M); n_cpm1 <- sum(rowMeans(mcpm) > 1)

qc <- list()
qc$rnaseq_range <- range(E); qc$array_range <- range(A); qc$mirna_libsize <- summary(colSums(M))
## ---- Gene filter (prespecified): RPKM>=1 in >=5 of 14 postnatal STR samples ----
strp <- cs[region=="STR" & window %in% c("0-6y",">6y")]
keep_str <- rowSums(E[, strp$sample] >= 1) >= 5
## ---- PCA, postnatal samples, top 2000 variable expressed genes ----
post <- cs[window %in% c("0-6y",">6y")]
keep_post <- rowSums(E[, post$sample] >= 1) >= 0.2*nrow(post)
X <- logE[keep_post, post$sample]; X <- X[order(-apply(X,1,var))[1:2000],]
pc <- prcomp(t(X), scale.=FALSE); post[, `:=`(PC1=pc$x[,1], PC2=pc$x[,2])]
var_expl <- round(100*pc$sdev[1:5]^2/sum(pc$sdev^2),1)
## Outlier rule (prespecified): distance to region centroid in PC1-5 > median + 4*MAD of all such distances
P5 <- pc$x[,1:5]; cen <- apply(P5, 2, function(v) ave(v, post$region)); dd <- sqrt(rowSums((P5-cen)^2))
post[, centroid_dist := dd]; thr <- median(dd)+4*mad(dd); post[, pca_outlier := centroid_dist > thr]
## PCA within postnatal STR
Xs <- logE[keep_str, strp$sample]; Xs <- Xs[order(-apply(Xs,1,var))[1:2000],]
pcs <- prcomp(t(Xs)); strp[, `:=`(PC1=pcs$x[,1], PC2=pcs$x[,2])]
## Study-gene expression levels in postnatal STR (for floor flags)
sg <- rs[gene_symbol %in% STUDY, .(ensembl_gene_id, symbol=gene_symbol)]
sg[, `:=`(module = module_of[symbol], median_rpkm_STR_postnatal = apply(E[ensembl_gene_id, strp$sample, drop=FALSE],1,median),
          max_rpkm_STR_postnatal = apply(E[ensembl_gene_id, strp$sample, drop=FALSE],1,max),
          passes_filter = keep_str[ensembl_gene_id])]
sg[, floor_flag := median_rpkm_STR_postnatal < 1]
fwrite(sg[order(module,symbol)], file.path(OUT,"results/tables/qc_study_gene_levels_STR.csv"))
fwrite(post[,.(sample,donor,region,age_raw,window,PC1,PC2,centroid_dist,pca_outlier)], file.path(OUT,"results/tables/qc_pca_postnatal.csv"))
fwrite(data.table(item=c("RNA-seq genes","RNA-seq samples","RNA-seq genes passing STR filter","array genes","array samples",
  "array value range","miRNAs","miRNA samples","miRNAs mean CPM>1","miRNA library size median","PCA outliers (postnatal)",
  "PC1/PC2 % variance (postnatal)"),
  value=c(nrow(E),ncol(E),sum(keep_str),nrow(A),ncol(A),paste(round(qc$array_range,2),collapse=" to "),nrow(M),ncol(M),n_cpm1,
  median(colSums(M)), paste(post[pca_outlier==TRUE, paste0(donor,":",region)],collapse="; "), paste(var_expl[1:2],collapse="/"))),
  file.path(OUT,"results/tables/qc_summary.csv"))
saveRDS(list(E=E, logE=logE, cs=cs, rs=rs, keep_str=keep_str), file.path(CACHE,"rnaseq.rds"))
saveRDS(list(A=A, ca=ca, ra=ra), file.path(CACHE,"array.rds"))
saveRDS(list(M=M, mi=mi), file.path(CACHE,"mirna.rds"))

## ---- Figure 1: sample map (age x region x dataset) ----
reg_order <- c("STR","AMY","HIP","MD","CBC","DFC","VFC","MFC","OFC","M1C","S1C","IPC","A1C","STC","ITC","V1C")
smap <- rbind(cs[,.(dataset="RNA-seq",region,age=age_years_since_birth,window)],
              ca[,.(dataset="Exon array",region,age=age_years_since_birth,window)],
              mi[!is.na(age_years_since_birth),.(dataset="small RNA-seq",region,age=age_years_since_birth,window)])[region %in% reg_order]
smap[, region := factor(region, levels=rev(reg_order))]; smap[, dataset := factor(dataset, levels=c("RNA-seq","Exon array","small RNA-seq"))]
smap[, agep := log2(age + 40/52)]   # log2 years since conception
brks <- c(-0.5+40/52, 40/52, 1+40/52, 4+40/52, 10+40/52, 40+40/52); labs <- c("26 pcw","birth","1 y","4 y","10 y","40 y")
p1 <- ggplot(smap, aes(agep, region)) +
  annotate("rect", xmin=log2(40/52), xmax=log2(6+40/52), ymin=-Inf, ymax=Inf, fill=COL["early"], alpha=.12) +
  geom_vline(xintercept=log2(6+40/52), linetype=2, linewidth=.3, colour=COL["grey"]) +
  geom_point(aes(colour=window, shape=region=="STR"), size=1.3, alpha=.85) +
  scale_colour_manual(values=c(prenatal=COL[["prenatal"]], `0-6y`=COL[["early"]], `>6y`=COL[["late"]]), name="Age window") +
  scale_shape_manual(values=c(`FALSE`=16, `TRUE`=17), guide="none") +
  scale_x_continuous(breaks=log2(brks), labels=labs) + facet_wrap(~dataset, nrow=1) +
  labs(x="Age (log2 scale of time since conception)", y=NULL,
       title="Striatum (triangles) has 5 donors aged 0-6 y and none between 4 and 8 y") + theme_ga1() +
  theme(legend.position="bottom")
save_fig(p1, "Fig1_study_design", 180, 95)
cat("done 01\n")

