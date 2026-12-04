suppressPackageStartupMessages({
    library(qs)
    library(GenomicRanges)
    library(edgeR)
    library(ggplot2)
    library(rGREAT)
})

datadir = getwd()
set.seed(3251)

sample_groups <- list(
    LNCaP_48h_enza_NFIC = c("LNCaP_48h_enza_NFIC_1","LNCaP_48h_enza_NFIC_2"),
    LNCaP_AR = c("LNCaP_AR_1", "LNCaP_AR_2"),
    LNCaP_NFIC = c("LNCaP_NFIC_1", "LNCaP_NFIC_2"),
    ResA_NFIC = c("ResA_NFIC_1", "ResA_NFIC_2"),
    ResB_NFIC = c("ResB_NFIC_1", "ResB_NFIC_2")
)

nfic_conds <- c("LNCaP_NFIC", "LNCaP_48h_enza_NFIC", "ResA_NFIC", "ResB_NFIC")

peak_counts_consensus <- qread(paste0(datadir, '/rds/ar_nfi_consensus_peak_counts_shared_peaks_filtered_by_summit_dist_max_100bp_rse.qs'))
all_peaks_filtered <- qread(paste0(datadir, '/rds/all_peaks_w_shared_peaks_filtered_by_summit_dist_max_100bp.qs'))

cols <- unlist(sample_groups[nfic_conds], use.names = FALSE)
rows <- all_peaks_filtered$peak_class %in% c("Shared", "NFIC_only")

se <- peak_counts_consensus[rows, cols]
y  <- asDGEList(se)

colnames(y) <- colnames(se)
rownames(y) <- rownames(se)

group <- factor(rep(nfic_conds, each = 2), levels = nfic_conds)   # LNCaP_NFIC is the reference
design <- model.matrix(~ group)


# Differential analysis with the quasi-likelihood method
y <- calcNormFactors(y)
group  <- factor(rep(nfic_conds, each = 2), levels = nfic_conds)
design <- model.matrix(~ group)
colnames(design) <- sub("group", "", colnames(design))
colnames(design)  
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design, robust = TRUE)

# resistant lines vs parental LNCaP
res_A <- glmQLFTest(fit, coef = "ResA_NFIC")
res_B <- glmQLFTest(fit, coef = "ResB_NFIC")

# both resistant lines vs parental
res_both <- glmQLFTest(fit, contrast = makeContrasts(
    (ResA_NFIC + ResB_NFIC)/2, levels = design))


# fetch the table of DA regions
tt <- topTags(res_both, n = Inf, sort.by = "none")$table
nrow(tt)    # should be 82,918

gained <- rownames(tt)[tt$FDR < 0.05 & tt$logFC > 0]
lost   <- rownames(tt)[tt$FDR < 0.05 & tt$logFC < 0]

# using all tested regions as the GREAT background
bg <- rownames(tt)     

ids_to_gr <- function(ids) {
    p <- do.call(rbind, strsplit(ids, "-"))
    GRanges(p[, 1], IRanges(as.integer(p[, 2]), as.integer(p[, 3])))
}


gained_gr <- ids_to_gr(gained)
lost_gr   <- ids_to_gr(lost)
bg_gr     <- ids_to_gr(bg)

collections <- c(GO_BP = "GO:BP", Hallmark = "msigdb:h", KEGG = "c2.cp.kegg") 

run_great <- function(gr) {
    lapply(collections, function(gs) {
        great(gr, gs, "TxDb.Hsapiens.UCSC.hg38.knownGene", background = bg_gr)
    })
}


great_gained <- run_great(gained_gr)

great_lost   <- run_great(lost_gr)

tabs_gained <- lapply(great_gained, getEnrichmentTable)
tabs_lost <- lapply(great_lost, getEnrichmentTable)


# to keep only results with pAdj < 0.05
filter_tabs <- function(tab) {
    subset(tab,
        p_adjust        < 0.05 &
        p_adjust_hyper  < 0.05 
    )
}

sig_gained <- lapply(tabs_gained, filter_tabs)
sig_lost   <- lapply(tabs_lost,   filter_tabs)

# -----------------------------
# Supplementary Tables 6 and 7 
# -----------------------------


# Saving the results
# KEGG has 0 significant pathways in both


save_tabs <- function(sig_list, direction) {
  for (nm in names(sig_list)) {
    tab <- sig_list[[nm]]
    if (nrow(tab) >= 2) {
      write.csv(tab,
                file = paste0(datadir, "/outputs/nfic_resistant_", direction, "_rgreat_", nm, ".csv"),
                row.names = FALSE)
    } else {
      cat(nm, "\n")
      print(tab)
    }
  }
}
save_tabs(sig_gained, "gained")
save_tabs(sig_lost,   "lost")


# themes and the regex used to match them in the term descriptions
# a term is counted under the first theme it matches
# morphogenesis and development are put last due to many matching terms

# ---------------------------------------------------
# Lollipop plot of BP themes of gained peaks (Fig 5C)
# ---------------------------------------------------


themes <- list(
  Prostate = "prostat",
  Epithelium = "epitheli",
  Proliferation = "proliferation",
  Motility = "migration|motility|locomotion",
  Growth = "growth",
  Morphogenesis= "morphogenesis|formation",
  Development = "development"
)

tab <- sig_gained[["GO_BP"]]
# one row per theme, counts start at 0 and are filled in by the loop
counts <- data.frame(theme = names(themes), n_terms = 0)


# term descriptions not yet assigned to any theme
# after the loop this holds the terms not matching any theme
left <- tab$description

for (i in seq_along(themes)) {
   # count how many of the remaining terms match the current theme 
  counts$n_terms[i] <- length(grep(themes[[i]], left, ignore.case = TRUE))
  # remove the matched terms so later themes can't count them again
  # invert = TRUE keeps the non-matching terms, value = TRUE returns the text instead of positions
  left <- grep(themes[[i]], left, ignore.case = TRUE, invert = TRUE, value = TRUE)
}

# order themes by count so the plot is sorted
counts$theme <- factor(counts$theme, levels = counts$theme[order(counts$n_terms)])

p <- ggplot(counts, aes(n_terms, theme)) +
  geom_segment(aes(x = 0, xend = n_terms, yend = theme), colour = "grey80") +
  geom_point(size = 4, colour = "#2C1440") +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Number of GO:BP terms", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

ggsave(paste0(datadir, "/figures/nfic_resistant_gained_theme_term_counts.pdf"),
       p, width = 4, height = 2.5)
