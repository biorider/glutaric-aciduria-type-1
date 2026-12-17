## 05_modules_pathways_glutarylome.R -- Steps 6-7: Tier 2 module scores vs expression-matched random sets (T2-mod),
## prespecified KEGG pathways by fgsea (T2-path), glutarylome overlap within MitoCarta background (T2-glut),
## and exploratory genome-wide KEGG/Reactome GSEA (Tier 3).  Uses moderated t from 02 (T1-A) and 03 (T1-B).
source(file.path("ga1/scripts","00_config.R")); suppressPackageStartupMessages({library(fgsea); library(msigdbr)})
R <- readRDS(file.path(CACHE,"rnaseq.rds")); rs <- R$rs; sym <- setNames(rs$gene_symbol, rs$ensembl_gene_id)
A <- readRDS(file.path(CACHE,"t1a_fit.rds"))$tt[feature_id!="RATIO"]; B <- readRDS(file.path(CACHE,"t1b_fit.rds"))$tt[feature_id!="RATIO"]
## Universe: genes expressed in postnatal STR (filter from 01) -- same for both contrasts
univ <- intersect(names(R$keep_str)[R$keep_str], B$feature_id)
stats <- list(`T1-A STR age` = setNames(A$t, A$feature_id)[univ], `T1-B region x age` = setNames(B$t, B$feature_id)[univ])
amean <- setNames(A$AveExpr, A$feature_id)[univ]

## ---- KEGG pathways (current KEGG REST; downloaded at run time, saved with date) ----
kp <- c(hsa00310="Lysine degradation", hsa00380="Tryptophan metabolism", hsa00020="Citrate cycle (TCA cycle)", hsa04724="Glutamatergic synapse")
kegg <- rbindlist(lapply(names(kp), function(p) { x <- KEGGREST::keggLink("hsa", paste0("path:",p))
  data.table(pathway=p, name=kp[[p]], entrez=sub("hsa:","",x)) }))
kegg[, downloaded := as.character(Sys.Date())]; fwrite(kegg, file.path(OUT,"data/processed/kegg_pathways_prespecified.csv"))
ent2ens <- rs[!is.na(entrez_id), .(entrez=as.character(entrez_id), ens=ensembl_gene_id)]
kset <- lapply(split(kegg$entrez, kegg$pathway), function(e) intersect(ent2ens[entrez %in% e]$ens, univ))

## ---- T2-path: fgsea on 4 prespecified pathways ----
path_res <- rbindlist(lapply(names(stats), function(cn) { set.seed(SEED)
  r <- fgseaMultilevel(kset, stats[[cn]], minSize=5, maxSize=1000, eps=0)
  r <- as.data.table(r)[, .(pathway, size, NES, pval, leadingEdge=sapply(leadingEdge, function(x) paste(sym[x], collapse=";")))]
  r[, `:=`(contrast=cn, padj_family=p.adjust(pval,"BH"))] }))
path_res[, name := kp[pathway]]
write_std(path_res[, .(feature_id=pathway, symbol=name, module="KEGG", tier="Tier 2", dataset="BrainSpan RNA-seq", contrast,
  effect_size=NES, p=pval, fdr=padj_family, fdr_family="T2-path (4 KEGG pathways per contrast)", n=size,
  direction_observed=ifelse(NES>0, ifelse(contrast=="T1-A STR age","higher early","STR more early-shifted"), ifelse(contrast=="T1-A STR age","lower early","STR less early-shifted")),
  leading_edge=leadingEdge)], "T2_kegg_prespecified_fgsea")

## ---- T2-mod: module mean moderated t vs 1000 expression-matched random sets ----
bins <- cut(amean, quantile(amean, seq(0,1,.1)), include.lowest=TRUE); names(bins) <- univ
null_mean <- function(ids, st, B=1000) { set.seed(SEED); b <- table(bins[ids])
  replicate(B, mean(st[unlist(lapply(names(b)[b>0], function(l) sample(univ[bins==l], b[[l]])))])) }
ens_of <- setNames(rs$ensembl_gene_id, rs$gene_symbol)
mods <- c(lapply(MODULES, function(g) intersect(ens_of[g], univ)), list(`Housekeeping (control)` = intersect(ens_of[HOUSEKEEPING], univ)))
mod_res <- rbindlist(lapply(names(stats), function(cn) rbindlist(lapply(names(mods), function(m) { ids <- mods[[m]]
  obs <- mean(stats[[cn]][ids]); nl <- null_mean(ids, stats[[cn]])
  data.table(module=m, contrast=cn, n_genes_expressed=length(ids), n_genes_total=if (m %in% names(MODULES)) length(MODULES[[m]]) else length(HOUSEKEEPING),
    genes_used=paste(sym[ids], collapse=";"), mean_mod_t=obs, null_mean=mean(nl), null_sd=sd(nl), z=(obs-mean(nl))/sd(nl),
    p_emp=(1+sum(abs(nl-mean(nl)) >= abs(obs-mean(nl))))/(1+length(nl))) }))))
mod_res[module!="Housekeeping (control)", fdr := p.adjust(p_emp,"BH"), by=contrast]
write_std(mod_res[, .(feature_id=module, symbol=genes_used, module, tier=ifelse(module=="Housekeeping (control)","control","Tier 2"),
  dataset="BrainSpan RNA-seq", contrast, effect_size=z, p=p_emp, fdr, fdr_family="T2-mod (7 modules per contrast)", n=n_genes_expressed,
  direction_observed=ifelse(z>0, ifelse(contrast=="T1-A STR age","higher early","STR more early-shifted"), ifelse(contrast=="T1-A STR age","lower early","STR less early-shifted")),
  mean_moderated_t=mean_mod_t, null_mean, null_sd, n_genes_total)], "T2_module_scores")

## ---- T2-glut: glutarylome (37 brain proteins) within MitoCarta3.0 background ----
mc <- fread(file.path(PROJ,"data/processed/mitocarta3_brainspan_map.csv")); gl <- fread(file.path(PROJ,"data/processed/glutarylome_brain37_human.csv"))
bg <- intersect(mc$brainspan_rnaseq_ensembl, univ)
glut <- list(`Glutarylome brain (37)` = intersect(gl$brainspan_rnaseq_ensembl, bg),
             `Glutarylome brain-only (5)` = intersect(gl[brain_only==TRUE]$brainspan_rnaseq_ensembl, bg),
             `Glutarylome excl. study genes` = intersect(gl[!human_symbol %in% STUDY]$brainspan_rnaseq_ensembl, bg))
glut_res <- rbindlist(lapply(names(stats), function(cn) { st <- stats[[cn]][bg]
  set.seed(SEED); f <- as.data.table(fgseaMultilevel(glut, st, minSize=3, maxSize=500, eps=0))
  ## secondary: Fisher on genes with limma FDR<0.10 within background (either direction)
  tt <- if (cn=="T1-A STR age") A else B; fd <- setNames(p.adjust(tt$P.Value,"BH"), tt$feature_id)[bg]; sig <- names(fd)[fd < 0.10]
  fish <- sapply(glut, function(s) { m <- matrix(c(length(intersect(s,sig)), length(setdiff(s,sig)), length(setdiff(sig,s)), length(bg)-length(union(s,sig))),2)
    c(k=m[1,1], p=fisher.test(m, alternative="greater")$p.value) })
  f[, .(set=pathway, contrast=cn, size, NES, p_fgsea=pval, leading_edge=sapply(leadingEdge, function(x) paste(sym[x], collapse=";")),
        n_sig_fdr10_in_set=fish["k",pathway], n_sig_fdr10_background=length(sig), p_fisher=fish["p",pathway], background_size=length(bg))] }))
write_std(glut_res[, .(feature_id=set, symbol=leading_edge, module="Glutarylome", tier="Tier 2", dataset="BrainSpan RNA-seq", contrast,
  effect_size=NES, p=p_fgsea, fdr=NA, fdr_family="T2-glut (primary = 37-protein set; others sensitivity)", n=size,
  p_fisher, n_sig_fdr10_in_set, n_sig_fdr10_background, background_size)], "T2_glutarylome_overlap")

## ---- Tier 3: exploratory GSEA (KEGG legacy + Reactome) ----
gsets <- rbind(msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:KEGG_LEGACY"),
               msigdbr(species="Homo sapiens", collection="C2", subcollection="CP:REACTOME"))
gl_list <- lapply(split(gsets$ensembl_gene, gsets$gs_name), function(x) intersect(unique(x), univ))
expl <- rbindlist(lapply(names(stats), function(cn) { set.seed(SEED)
  r <- as.data.table(fgseaMultilevel(gl_list, stats[[cn]], minSize=10, maxSize=500, eps=0))
  r[, .(pathway, size, NES, pval, padj, contrast=cn, leadingEdge=sapply(leadingEdge, function(x) paste(head(sym[x],15), collapse=";")))] }))
write_std(expl[, .(feature_id=pathway, symbol=leadingEdge, module="MSigDB KEGG_LEGACY+REACTOME", tier="Tier 3", dataset="BrainSpan RNA-seq",
  contrast, effect_size=NES, p=pval, fdr=padj, fdr_family="all gene sets per contrast", n=size)][order(contrast, p)], "T3_gsea_kegg_reactome")
cat("done 05\n")


## ---- Tier 3 POST HOC (decision D-016): split KEGG hsa00310 into catabolic core vs histone/protein lysine methyltransferases ----
CORE <- c("AASS","ALDH7A1","AADAT","DHTKD1","DLST","DLD","GCDH","ECHS1","HADH","HADHA","EHHADH","ACAT1","ACAT2","PIPOX")
k310 <- sym[kset$hsa00310]
KMT <- k310[grepl("^(MLL|SETD|SETDB|SETMAR|EHMT|EZH|SUV39|SUV420|SMYD|NSD|WHSC|ASH1L|DOT1L|PRDM|CAMKMT)", k310)]
split_sets <- list(`hsa00310 catabolic core` = intersect(ens_of[CORE], univ), `hsa00310 lysine methyltransferases` = names(KMT),
  `hsa00310 remainder` = setdiff(kset$hsa00310, c(ens_of[CORE], names(KMT))))
post <- rbindlist(lapply(names(stats), function(cn) { set.seed(SEED)
  r <- as.data.table(fgseaMultilevel(split_sets, stats[[cn]], minSize=3, maxSize=500, eps=0))
  r[, .(set=pathway, contrast=cn, size, NES, p=pval, leading_edge=sapply(leadingEdge, function(x) paste(sym[x], collapse=";")),
        members=sapply(pathway, function(p) paste(sort(sym[split_sets[[p]]]), collapse=";")))] }))
write_std(post[, .(feature_id=set, symbol=members, module="Lysine degradation split (post hoc)", tier="Tier 3 (post hoc)", dataset="BrainSpan RNA-seq",
  contrast, effect_size=NES, p, fdr=NA, fdr_family="post hoc, unadjusted", n=size, leading_edge)], "T3_lysine_pathway_split_posthoc")
