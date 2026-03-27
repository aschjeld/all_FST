#!/usr/bin/env Rscript
# Run this file as an R script from the command line

suppressPackageStartupMessages({
  library(data.table)   # fast table reading and manipulation
  library(ggplot2)      # plotting
})

FSTDIR <- "/private/groups/kaylab/popoolation2/populations/gi/popacross/sync_chunks/fst_10_kb"
# directory containing the .fst files to combine

FAI    <- "/private/groups/kaylab/popoolation2/populations/gi/refgenome.fai"
# reference genome index used to get scaffold lengths and build the shared cumulative axis

OUTDIR <- file.path(FSTDIR, "plots")
# output directory for plots and combined table

PREFIX <- "popacross_10kb_FST"
# prefix used for output filenames

YMAX <- NA
# optional y-axis maximum; if NA, the script uses the full observed FST range

dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
# create output directory if it does not already exist

message("Reading genome index (.fai)...")
fai <- fread(FAI, header = FALSE)
# read the .fai file with no header

setnames(fai, c("CHR", "LEN", paste0("V", seq_len(ncol(fai) - 2))))
# rename first two columns as scaffold name and scaffold length;
# any remaining columns get generic names V1, V2, etc.

fai <- fai[, .(CHR, LEN)]
# keep only scaffold name and length

fai[, CHR := as.character(CHR)]
fai[, LEN := as.numeric(LEN)]
# ensure correct data types

# ============================================================
# ORDER SCAFFOLDS FROM LARGEST TO SMALLEST
# ============================================================
setorder(fai, -LEN)
# sort scaffolds from longest to shortest
# this determines the order on the genome-wide x-axis

# Compute cumulative genome offsets AFTER ordering
fai[, offset := c(0, head(cumsum(LEN), -1))]
# offset = start coordinate of each scaffold on the cumulative axis

fai[, center := offset + LEN / 2]
# center = midpoint of scaffold, useful for axis labels

genome_end <- max(fai$offset + fai$LEN, na.rm = TRUE)
# total size of the cumulative genome axis

message("Loaded ", nrow(fai), " scaffolds")
message("Shared genome_end: ", genome_end)

fst_files <- list.files(FSTDIR, pattern = "\\.fst$", full.names = TRUE)
# find all .fst files in the input directory

if (length(fst_files) == 0) stop("No .fst files found")
# stop if nothing was found

message("Found ", length(fst_files), " .fst files")

read_one_fst <- function(f) {
  dt <- fread(f, header = FALSE, sep = "\t", fill = TRUE, showProgress = FALSE)
  # read one .fst file with no header

  if (nrow(dt) == 0 || ncol(dt) < 6) return(NULL)
  # skip empty or malformed files

  dt[, CHR := as.character(V1)]
  # V1 = scaffold name

  dt[, POS := as.numeric(V2)]
  # V2 = window position (usually left edge or representative position)

  dt[, FST := sub("^1:2=", "", as.character(V6))]
  # V6 contains the pairwise FST in the format "1:2=value"
  # remove the "1:2=" part and keep just the numeric value

  dt[FST == "na", FST := NA_character_]
  # convert "na" strings to missing values

  dt[, FST := as.numeric(FST)]
  # convert FST values to numeric

  dt[, NSITES := as.numeric(V3)]
  # V3 = number of informative sites in the window

  dt[, WINSTAT := as.numeric(V4)]
  # V4 = window statistic / covered fraction field from PoPoolation2 output

  dt[, AVGDEPTH := as.numeric(V5)]
  # V5 = average depth for the window

  dt[, .(CHR, POS, FST, NSITES, WINSTAT, AVGDEPTH)]
  # return only the columns you want to keep
}

message("Reading FST files...")
lst <- lapply(fst_files, read_one_fst)
# read all FST files into a list

fst <- rbindlist(lst, use.names = TRUE, fill = TRUE)
# combine them into one big table

fst <- fst[!is.na(CHR) & !is.na(POS) & !is.na(FST)]
# remove rows missing scaffold, position, or FST

fst <- fst[is.finite(POS) & is.finite(FST)]
# keep only valid numeric positions and FST values

# Optional: filter windows with too few informative sites
fst <- fst[NSITES >= 5]
# keep only windows with at least 5 informative sites
# this is a quality filter, NOT a significance threshold

message("Combined rows after filtering: ", nrow(fst))
message("FST range:")
print(range(fst$FST, na.rm = TRUE))
# print number of windows retained and min/max FST

# Merge cumulative genome offsets
fst <- merge(fst, fai[, .(CHR, offset, center)], by = "CHR", all.x = TRUE)
# attach scaffold offsets and centers to each FST row

fst <- fst[!is.na(offset)]
# drop rows whose scaffold was not found in the .fai

fst[, BPcum := offset + POS]
# cumulative genome coordinate = scaffold offset + within-scaffold position

setorder(fst, BPcum)
# sort rows by cumulative position for plotting/output

# Axis labels and alternating scaffold colors
axisdf <- fai[, .(CHR, center)]
# table of scaffold names and scaffold centers for x-axis labels

fai[, idx := .I]
# assign each scaffold an index based on the current size-sorted order

fst <- merge(fst, fai[, .(CHR, idx)], by = "CHR", all.x = TRUE)
# attach scaffold index to each row so neighboring scaffolds can alternate colors

p <- ggplot(fst, aes(x = BPcum, y = FST, color = factor(idx %% 2))) +
  geom_point(size = 0.4, alpha = 0.8) +
  # plot each window as a point, alternating scaffold colors

  scale_color_manual(values = c("grey30", "grey60")) +
  # two grey shades for alternating scaffolds

  scale_x_continuous(
    breaks = axisdf$center,
    labels = axisdf$CHR,
    expand = c(0.001, 0.001)
  ) +
  # place scaffold labels at scaffold midpoints

  labs(
    title = "Windowed FST across genome (10 kb)",
    x = "Scaffold position (cumulative genome axis; largest → smallest)",
    y = "FST"
  ) +
  # axis labels and title

  theme_bw() +
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  )
  # removes scaffold labels/ticks from the final plot
  # even though breaks/labels were defined above, they are hidden here

if (!is.na(YMAX)) {
  p <- p + coord_cartesian(ylim = c(0, YMAX))
}
# optionally cap the y-axis if YMAX is set

out_png <- file.path(OUTDIR, paste0(PREFIX, ".png"))
out_pdf <- file.path(OUTDIR, paste0(PREFIX, ".pdf"))
out_tsv <- file.path(OUTDIR, paste0(PREFIX, "_combined.tsv.gz"))
# output file paths

ggsave(out_png, p, width = 16, height = 5, dpi = 300)
# save PNG

ggsave(out_pdf, p, width = 16, height = 5)
# save PDF

fwrite(fst, out_tsv, sep = "\t")
# save combined FST table

message("Wrote: ", out_png)
message("Wrote: ", out_pdf)
message("Wrote: ", out_tsv)
message("Done.")
