# Root rep1: summary plots of the ACRs (peaks) called by MACS via Socrates
suppressPackageStartupMessages({ library(GenomicRanges); library(ggplot2) })

# ---- inputs ----
peaks <- read.table("macs2_temp/Root_rep1_bulk_peaks_peaks.narrowPeak")
colnames(peaks)[c(1:3, 10)] <- c("chr", "start", "end", "summit")
acr <- GRanges(peaks$chr, IRanges(peaks$start + 1, peaks$end))
summit <- GRanges(peaks$chr, IRanges(peaks$start + peaks$summit + 1, width = 1))   # highest point of each ACR

# the Phytozome GFF3 has extra non-table lines (sequences) at the end, so keep only 9-column "gene" rows
lines <- readLines("Wm82a6_phytozome.Chr.gene.gff3")
lines <- lines[!startsWith(lines, "#")]
fields <- strsplit(lines, "\t", fixed = TRUE)
fields <- fields[lengths(fields) == 9]
gff <- as.data.frame(do.call(rbind, fields), stringsAsFactors = FALSE)
gff <- gff[gff$V3 == "gene", ]
gff$V4 <- as.integer(gff$V4); gff$V5 <- as.integer(gff$V5)
genes <- GRanges(gff$V1, IRanges(gff$V4, gff$V5), strand = gff$V7)
tss   <- resize(genes, width = 1, fix = "start")                                   # strand-aware gene start
prom  <- promoters(genes, upstream = 2000, downstream = 0)                         # 2 kb upstream of each TSS

cat("ACRs:", length(acr), " | genes:", length(genes), "\n")

# ---- 1. where are the ACRs: promoter (<=2 kb upstream) / gene body / distal ----
category <- ifelse(overlapsAny(acr, prom, ignore.strand = TRUE), "Promoter (<=2 kb upstream)",
            ifelse(overlapsAny(acr, genes, ignore.strand = TRUE), "Gene body", "Distal (intergenic)"))
tab <- as.data.frame(table(category)); tab$percent <- round(100 * tab$Freq / sum(tab$Freq), 1)
print(tab)
p1 <- ggplot(tab, aes(x = reorder(category, -Freq), y = Freq, fill = category)) +
      geom_col(show.legend = FALSE) +
      geom_text(aes(label = paste0(format(Freq, big.mark = ","), "\n(", percent, "%)")), vjust = -0.2) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
      labs(x = NULL, y = "number of ACRs", title = paste0("Root rep1: ", format(length(acr), big.mark = ","), " ACRs on Wm82.a6")) +
      theme_classic(base_size = 13)

# ---- 2. ACR summits around TSSs (strand-aware distance, +-5 kb) ----
d <- distanceToNearest(summit, tss, ignore.strand = TRUE)
near_tss <- tss[subjectHits(d)]
signed <- start(summit[queryHits(d)]) - start(near_tss)
signed[as.character(strand(near_tss)) == "-"] <- -signed[as.character(strand(near_tss)) == "-"]   # negative = upstream
close <- signed[abs(signed) <= 5000]
pct_shown <- round(100 * length(close) / length(acr), 1)
pct_1kb   <- round(100 * mean(abs(signed) <= 1000), 1)
cat("ACR summits within 1 kb of a TSS:", pct_1kb, "%\n")
cat("ACR summits within 5 kb of a TSS (shown in plot 2):", pct_shown, "%\n")
# y = % of ALL ACRs per 100-bp bin, so bar heights are not mistaken for "most ACRs"
p2 <- ggplot(data.frame(dist = close), aes(dist)) +
      geom_histogram(aes(y = after_stat(count) / length(acr) * 100), binwidth = 100, fill = "steelblue") +
      geom_vline(xintercept = 0, linetype = "dashed") +
      annotate("text", x = 0, y = Inf, label = "gene start (TSS)", vjust = 1.5, hjust = -0.05, size = 4) +
      annotate("text", x = -2500, y = Inf, label = "upstream\n(promoter side)", vjust = 3, size = 3.8, colour = "grey30") +
      annotate("text", x = 2500, y = Inf, label = "downstream\n(into the gene)", vjust = 3, size = 3.8, colour = "grey30") +
      scale_x_continuous(breaks = seq(-5000, 5000, 1000),
                         labels = function(x) ifelse(x == 0, "0", paste0(ifelse(x > 0, "+", ""), x / 1000, " kb"))) +
      labs(x = "distance of ACR summit from the nearest gene start (each gene's TSS aligned at 0)",
           y = "% of all ACRs (per 100-bp bin)",
           title = "ACRs are enriched at gene starts",
           subtitle = paste0("Shown: ACRs within 5 kb of a TSS (", pct_shown, "% of all ", format(length(acr), big.mark = ","),
                             " ACRs); ", pct_1kb, "% lie within 1 kb.\nThe other ", round(100 - pct_shown, 1),
                             "% are more than 5 kb from any gene start (not shown)")) +
      theme_classic(base_size = 13)

# ---- 3. ACR widths ----
w <- width(acr)
cat("median ACR width:", median(w), "bp\n")
p3 <- ggplot(data.frame(w = w), aes(w)) + geom_histogram(bins = 60, fill = "grey40") +
      scale_x_log10() + labs(x = "ACR width (bp, log scale)", y = "ACRs",
      title = paste0("ACR widths (median ", median(w), " bp)")) + theme_classic(base_size = 13)

# ---- 4. ACRs per Mb per chromosome ----
sizes <- read.table("/data2/bfernando/ATAC_Seq/reference/Gmax_Wm82a6.withOrganelles.chrom.sizes", col.names = c("chr", "len"))
per_chr <- as.data.frame(table(chr = as.character(seqnames(acr))))
per_chr <- merge(per_chr, sizes); per_chr$per_Mb <- per_chr$Freq / (per_chr$len / 1e6)
p4 <- ggplot(per_chr, aes(chr, per_Mb)) + geom_col(fill = "darkorange") +
      labs(x = NULL, y = "ACRs per Mb", title = "ACR density per chromosome") +
      theme_classic(base_size = 13) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

# ---- save ----
pdf("Root_rep1_ACR_plots.pdf", width = 8, height = 5.5); print(p1); print(p2); print(p3); print(p4); dev.off()
write.table(tab, "Root_rep1_ACR_categories.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("saved Root_rep1_ACR_plots.pdf (4 pages)\n")
