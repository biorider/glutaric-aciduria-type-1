## 00_config.R -- shared paths, gene lists, helpers. Sourced by every 0N_*.R script.
## Raw data are read from the project folder (read-only); outputs are written under OUT (workspace copy of
## the project tree) and then copied into the project folder.
Sys.setenv(R_LIBCURL_SSL_REVOKE_BEST_EFFORT = "TRUE")
suppressPackageStartupMessages({library(data.table); library(limma); library(edgeR); library(ggplot2)})
PROJ <- "C:/Users/u9urt/Desktop/Makale proje/GA1_Study"
RAW  <- file.path(PROJ, "data")
OUT  <- if (nzchar(Sys.getenv("GA1_OUT"))) Sys.getenv("GA1_OUT") else file.path(getwd(), "ga1")
CACHE <- file.path(OUT, "cache")          # large intermediate objects (not copied to the project folder)
for (d in c("data/processed","results/tables","results/figures","cache","docs","handoff"))
  dir.create(file.path(OUT, d), recursive = TRUE, showWarnings = FALSE)
SEED <- 20261122; set.seed(SEED)

MODULES <- list(
  "Lysine/Trp catabolism"      = c("AASS","AADAT","DHTKD1","GCDH","ALDH7A1","PIPOX","KMO","KYNU","ACMSD","ETFA","ETFB","ETFDH"),
  "Amino-acid transport"       = c("SLC7A1","SLC7A5","SLC25A21","SLC7A2","SLC25A29"),
  "Dicarboxylate/OAT transport"= c("SLC13A3","SLC22A6","SLC22A8","SLC22A11","SLC13A5"),
  "Glutamatergic"              = c("GRIN1","GRIN2A","GRIN2B","GRIN2C","GRIN2D","GRIA2","GRIK2","SLC1A2","SLC1A3"),
  "Mitochondrial/TCA"          = c("OGDH","DLST","DLD","GLUD1","CA5B","SDHA","CS","OGDHL"),
  "Glutarylation/carnitine"    = c("SIRT5","SLC22A5","CPT1A","CRAT"),
  "Glial response"             = c("GFAP","AQP4","AIF1","CD68"))
ADDED <- c("ETFA","ETFB","ETFDH","SLC7A2","SLC25A29","SLC13A5","OGDHL")
STUDY <- unlist(MODULES, use.names = FALSE)
module_of <- setNames(rep(names(MODULES), lengths(MODULES)), STUDY)
TIER1 <- data.table(hyp = paste0("H",1:7),
  feature = c("AASS","AADAT","DHTKD1","SLC13A3","GRIN2B/GRIN2A ratio","SLC1A2","SLC1A3"),
  direction_predicted = c("early>late","early>late","early>late","early<late","early>late","early<late","early<late"))
HOUSEKEEPING <- c("ACTB","GAPDH","B2M","PPIA","RPLP0","TBP","HPRT1","PGK1","GUSB","TFRC","YWHAZ","SDHA")  # SDHA is a study gene; dropped where used as control
HOUSEKEEPING <- setdiff(HOUSEKEEPING, STUDY)

age_years <- function(a) { v <- as.numeric(sub(" .*","",a)); u <- sub(".* ","",a)
  ifelse(u=="pcw",(v-40)/52, ifelse(u=="mos", v/12, v)) }
window_of <- function(y) ifelse(is.na(y),"unknown", ifelse(y<0,"prenatal", ifelse(y<=6,"0-6y",">6y")))

## Colour-blind-safe (Okabe-Ito)
COL <- c(early="#E69F00", late="#0072B2", prenatal="#999999", STR="#D55E00", other="#56B4E9", grey="#7F7F7F")
theme_ga1 <- function(base=8) theme_classic(base_size=base) %+replace%
  theme(axis.ticks.length=unit(-0, "pt") + unit(2,"pt"), legend.key.size=unit(8,"pt"),
        plot.title=element_text(size=base, hjust=0, margin=margin(b=4)), strip.background=element_blank(),
        strip.text=element_text(size=base, face="plain", hjust=0), legend.title=element_text(size=base-1),
        legend.text=element_text(size=base-1), axis.text=element_text(size=base-2))
save_fig <- function(p, name, w, h) {
  ggsave(file.path(OUT,"results/figures",paste0(name,".pdf")), p, width=w, height=h, units="mm", device=cairo_pdf)
  ggsave(file.path(OUT,"results/figures",paste0(name,".png")), p, width=w, height=h, units="mm", dpi=300) }

## Standard result-table writer (required columns first)
STD_COLS <- c("feature_id","symbol","module","tier","dataset","contrast","effect_size","ci_low","ci_high","p","fdr",
              "fdr_family","n","direction_predicted","direction_observed")
write_std <- function(dt, name) { dt <- as.data.table(dt); miss <- setdiff(STD_COLS, names(dt))
  for (m in miss) dt[[m]] <- NA
  setcolorder(dt, c(STD_COLS, setdiff(names(dt), STD_COLS)))
  fwrite(dt, file.path(OUT,"results/tables",paste0(name,".csv"))); invisible(dt) }

