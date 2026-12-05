#
# Copyright (C) 2017 Sascha Meiers
# Distributed under the MIT software license, see the accompanying
# file LICENSE.md or http://www.opensource.org/licenses/mit-license.php.
# options(error = function() traceback(3))
# while (!is.null(dev.list()))
#   dev.off()
suppressMessages(library(dplyr))
suppressMessages(library(data.table))
suppressMessages(library(ggplot2))
library(scales) %>% invisible()
library(assertthat) %>% invisible()
library(stringr) %>% invisible()
library(RColorBrewer) %>% invisible()
library(ggnewscale)

# setwd("/Users/tweber/workspace/plot-SV")




# plot.SV_calls <-
#   function(arg.segments,
#            arg.singlecellsegments,
#            arg.strand,
#            arg.complex,
#            arg.groups,
#            arg.calls,
#            arg.counts,
#            arg.chromosome,
#            arg.output,
#            arg.truth,
#            background_segment = FALSE) {
################################################################################
# Settings                                                                     #
################################################################################

# zcat_command <- "zcat"
# Default chromosome list (will be overridden by chromosomes= parameter if provided)
chroms <-
  c(
    "chr1",
    "chr2",
    "chr3",
    "chr4",
    "chr5",
    "chr6",
    "chr7",
    "chr8",
    "chr9",
    "chr10",
    "chr11",
    "chr12",
    "chr13",
    "chr14",
    "chr15",
    "chr16",
    "chr17",
    "chr18",
    "chr19",
    "chr20",
    "chr21",
    "chr22",
    "chrX",
    "chrY"
  )

format_Mb <- function(x) {
  paste(comma(x / 1e6), "Mb")
}

### Colors for background
manual_colors <- c(
  # duplications
  simul_hom_dup = "firebrick4",
  dup_hom = muted("firebrick4", 70, 50),
  simul_het_dup = "firebrick2",
  dup_h1 = muted("firebrick2", 90, 30),
  dup_h2 = muted("firebrick2", 80, 20),
  # deletions
  simul_hom_del = "dodgerblue4",
  del_hom = muted("dodgerblue4", 50, 60),
  simul_het_del = "dodgerblue2",
  del_h1 = muted("dodgerblue2", 80, 50),
  del_h2 = muted("deepskyblue2", 80, 50),
  # inversions
  simul_hom_inv = "chartreuse4",
  inv_hom = muted("chartreuse4", 80, 50),
  simul_het_inv = "chartreuse2",
  inv_h1 = muted("chartreuse2", 100, 60),
  inv_h2 = muted("darkolivegreen3", 100, 60),
  # other SVs
  simul_false_del = "darkgrey",
  simul_inv_dup = "darkgoldenrod2",
  idup_h1 = muted("darkgoldenrod2", 80, 70),
  idup_h2 = muted("gold", 80, 70),
  complex = "darkorchid1",
  # background
  bg1 = "#ffffff",
  bg2 = "#aaafaa",
  # Strand states
  `State: WW` = "sandybrown",
  `State: CC` = "paleturquoise4",
  `State: WC` = "khaki",
  `State: CW` = "yellow2"
)

manual_colors_sv <- c(
  # duplications
  # simul_hom_dup = "firebrick4",
  dup_hom = muted("firebrick4", 70, 50),
  # simul_het_dup = "firebrick2",
  dup_h1 = muted("firebrick2", 90, 30),
  dup_h2 = muted("firebrick2", 80, 20),
  # deletions
  # simul_hom_del = "dodgerblue4",
  del_hom = muted("dodgerblue4", 50, 60),
  # simul_het_del = "dodgerblue2",
  del_h1 = muted("dodgerblue2", 80, 50),
  del_h2 = muted("deepskyblue2", 80, 50),
  # inversions
  # simul_hom_inv = "chartreuse4",
  inv_hom = muted("chartreuse4", 80, 50),
  # simul_het_inv = "chartreuse2",
  inv_h1 = muted("chartreuse2", 100, 60),
  inv_h2 = muted("darkolivegreen3", 100, 60),
  # other SVs
  # simul_false_del = "darkgrey",
  # simul_inv_dup = "darkgoldenrod2",
  idup_h1 = muted("darkgoldenrod2", 80, 70),
  idup_h2 = muted("gold", 80, 70)
  # complex = "darkorchid1"
)

manual_colors_cx <- c(complex = "darkorchid1")
manual_colors_bg <- c( # background
  bg1 = "#ffffff",
  bg2 = "#aaafaa"
)

manual_colors_ss <- c(
  # Strand states
  `State: WW` = "sandybrown",
  `State: CC` = "paleturquoise4",
  `State: WC` = "khaki",
  `State: CW` = "yellow2"
)

################################################################################
# Usage                                                                        #
################################################################################

print_usage_and_stop <- function(msg = NULL) {
  if (!is.null(msg)) {
    message(msg)
  }
  message("Plot Strand-seq counts of all cells, one PDF per chromosome.                     ")
  message("                                                                                ")
  message("Usage:                                                                          ")
  message("    Rscript chrom.R [OPTIONS] <count-file> <chroms> <out.pdfs>                  ")
  message("                                                                                ")
  message("<chroms> and <out.pdfs> are comma-separated lists of the same length: the plot  ")
  message("of the i-th chromosome is written to the i-th PDF. Inputs are read only once.   ")
  message("                                                                                ")
  message("OPTIONS (no spaces around `=`):                                                 ")
  message("    per-page=<int>            Number of cells to be printed per page            ")
  message("    segments=<file>           Show the segmentation in the plots                ")
  message("    singlecellsegments=<file> Show per-cell  segmentation in the plots          ")
  message("    calls=<file>              Highlight SV calls provided in a table            ")
  message("    truth=<file>              Mark the `true`` SVs provided in a table          ")
  message("    strand=<file>             Mark the strand states which calls are based on   ")
  message("    complex=<file>            Mark complex regions given in file                ")
  message("    groups=<file>             Table with SV call grouping                       ")
  message("    no-none                   Do not hightlight black-listed (i.e. None) bins   ")
  message("                                                                                ")
  message("Generates one plot per chromosome listing all cells below another, separated    ")
  message("into pages. If an SV probability file is provided (2), segments are colored     ")
  message("according to the predicted SV classes. Note that only certain classes are       ")
  message("accepted and the script will yield an error if others are provided.             ")
  message("Similarly, a segmentation file can be specified, yet it must contain exactly    ")
  message("one segmentation (MosaiCatcher reports segmentations for various total numbers  ")
  message("of breakpoints).")
  options(show.error.messages = F)
  stop()
}



################################################################################
# Command Line Arguments                                                       #
################################################################################

args <- commandArgs(trailingOnly = T)

if (length(args) < 3) {
  print_usage_and_stop("[Error] Too few arguments!")
}
assembly <- "hg38"
f_counts <- args[length(args) - 2]
CHROMS <- unlist(strsplit(args[length(args) - 1], ","))
f_outs <- unlist(strsplit(args[length(args)], ","))
if (length(CHROMS) != length(f_outs)) {
  print_usage_and_stop("[Error] <chroms> and <out.pdfs> must have the same length!")
}

f_segments <- NULL
f_calls <- NULL
f_truth <- NULL
f_strand <- NULL
f_complex <- NULL
f_groups <- NULL
f_scsegments <- NULL

# f_segments <- arg.segments
# f_scsegments <- arg.singlecellsegments
# f_strand <- arg.strand
# f_complex <- arg.complex
# f_groups <- arg.groups
# f_calls <- arg.calls
# f_counts <- arg.counts
# CHROM <- arg.chromosome
# f_out <- arg.output




cells_per_page <- 8
show_none <- T

if (length(args) > 3) {
  if (!all(
    grepl(
      "^(strand|calls|segments|per-page|truth|no-none|complex|singlecellsegments|groups|chromosomes)=?",
      args[1:(length(args) - 3)]
    )
  )) {
    print_usage_and_stop("[Error]: Options must be one of `calls`, `segments`, `per-page`, `truth`, `chromosomes`, etc.")
  }
  for (op in args[1:(length(args) - 3)]) {
    if (grepl("^segments=", op)) {
      f_segments <- str_sub(op, 10)
    }
    if (grepl("^calls=", op)) {
      f_calls <- str_sub(op, 7)
    }
    if (grepl("^truth=", op)) {
      f_truth <- str_sub(op, 7)
    }
    if (grepl("^per-page=", op)) {
      pp <- as.integer(str_sub(op, 10))
      if (pp > 0 && pp < 50) {
        cells_per_page <- pp
      }
    }
    if (grepl("^strand=", op)) {
      f_strand <- str_sub(op, 8)
    }
    if (grepl("^complex=", op)) {
      f_complex <- str_sub(op, 9)
    }
    if (grepl("^groups=", op)) {
      f_groups <- str_sub(op, 8)
    }
    if (grepl("^singlecellsegments=", op)) {
      f_scsegments <- str_sub(op, 20)
    }
    if (grepl("^chromosomes=", op)) {
      chrom_string <- str_sub(op, 13)
      chroms <- unlist(strsplit(chrom_string, ","))
    }
    if (grepl("^no-none$", op)) {
      show_none <- F
    }
  }
}


################################################################################
# Read & check input data                                                      #
################################################################################

### Check counts table
message(" * Reading count data ", f_counts, "...")
if (grepl("\\.gz$", f_counts)) {
  # counts <- fread(paste(zcat_command, f_counts))
  counts <- data.table::fread(f_counts)
} else {
  counts <- fread(f_counts)
}

# FIXME : tmp
# print(counts)
counts <- counts[counts$chrom %in% chroms, ]
# print(counts)

assert_that(
  "chrom" %in% colnames(counts),
  "start" %in% colnames(counts),
  "end" %in% colnames(counts),
  "class" %in% colnames(counts),
  "sample" %in% colnames(counts),
  "cell" %in% colnames(counts),
  "w" %in% colnames(counts),
  "c" %in% colnames(counts)
) %>% invisible()
counts[, sample_cell := paste(sample, "-", cell)]
setkey(counts, chrom, sample_cell)
bins <- unique(counts[, .(chrom, start, end)])

### Check CHROMS:
assert_that(all(CHROMS %in% unique(counts$chrom))) %>% invisible()




### Check SV call file
if (!is.null(f_calls)) {
  message(" * Reading SV calls from ", f_calls, "...")
  svs <- fread(f_calls)
  assert_that(
    "chrom" %in% colnames(svs),
    "start" %in% colnames(svs),
    "end" %in% colnames(svs),
    "sample" %in% colnames(svs),
    "cell" %in% colnames(svs),
    (
      "SV_class" %in% colnames(svs) | "sv_call_name" %in% colnames(svs)
    )
  ) %>% invisible()
  if (!("SV_class" %in% colnames(svs))) {
    svs[, SV_class := sv_call_name]
  }
  assert_that(all(svs$SV_class %in% names(manual_colors))) %>% invisible()
  svs[, sample_cell := paste(sample, "-", cell)]

  set_diff <-
    setdiff(unique(svs$sample_cell), unique(counts$sample_cell))
  if (length(set_diff) > 0) {
    message("[Warning] SV calls and Counts differ in cells: ", set_diff)
  }
}

### Check segment table
if (!is.null(f_segments)) {
  message(" * Reading segmentation file from ", f_segments, "...")
  seg <- fread(f_segments)
  # seg_max <- seg[, max(bps), by = chrom]


  # FIXME : tmp
  seg <- seg[seg$chrom %in% chroms, ]
  seg <- seg[seg$bps > 0, ] # SOLVE T2T ISSUE

  # print(seg)

  assert_that(
    "chrom" %in% colnames(seg),
    "bps" %in% colnames(seg)
  ) %>% invisible()
  if ("k" %in% colnames(seg)) {
    seg[, assert_that(length(unique(k)) == 1), by = .(chrom)] %>% invisible()
  }

  print(seg)

  print(bins)
  # print(bins[, .N, by = chrom])
  # # print(bins %>% count(chrom))
  # print(bins[, .N, by = chrom][, .(chrom, N = c(0, cumsum(N)))])
  # print(bins[, .N, by = chrom][, .(chrom, N = c(0, cumsum(N))[1:(.N - 1)])])



  seg <-
    merge(seg, bins[, .N, by = chrom][, .(chrom, N = c(0, cumsum(N)[- .N]))], by = "chrom")

  # print(c(1, bps[1:(.N - 1)] + 1))
  # print(bps)
  print(seg)

  # stop()


  seg[, `:=`(from = c(1, bps[-length(bps)] + 1), to = bps), by = chrom]

  # print(seg)


  seg[, `:=`(
    start = bins[from + N]$start,
    end = bins[to + N]$end
  )]

  # print("TEST")


  seg[, SV_class := rep(c("bg1", "bg2"), .N)[1:.N], by = chrom]
}

### Check simulated variants
if (!is.null(f_truth)) {
  message(" * Reading simulated variants from ", f_truth, "...")
  simul <- fread(f_truth)
  assert_that(
    "chrom" %in% colnames(simul),
    "start" %in% colnames(simul),
    "end" %in% colnames(simul),
    "sample" %in% colnames(simul),
    "cell" %in% colnames(simul),
    "SV_type" %in% colnames(simul)
  ) %>% invisible()
  simul[, `:=`(
    SV_class = paste0("simul_", SV_type),
    SV_type = NULL,
    sample_cell = paste(sample, "-", cell)
  )]
  simul[, sample_cell := paste(sample, "-", cell)]

  set_diff <-
    setdiff(unique(simul$sample_cell), unique(counts$sample_cell))
  if (length(set_diff) > 0) {
    message("[Warning] True SVs and Counts differ in cells: ", set_diff)
  }
}

### Check strand states file
if (!is.null(f_strand)) {
  message(" * Reading strand state file from ", f_strand, "...")
  strand <- fread(f_strand)
  assert_that(
    "sample" %in% colnames(strand),
    "cell" %in% colnames(strand),
    "chrom" %in% colnames(strand),
    "start" %in% colnames(strand),
    "end" %in% colnames(strand),
    "class" %in% colnames(strand)
  ) %>% invisible()
  strand[, class := paste("State:", class)]
  strand[, sample_cell := paste(sample, "-", cell)]

  set_diff <-
    setdiff(unique(strand$sample_cell), unique(counts$sample_cell))
  if (length(set_diff) > 0) {
    message(
      "[Warning] Strand states and Counts differ in cells: ",
      set_diff
    )
  }
}

### Check complex regions file
if (!is.null(f_complex)) {
  message(" * Reading complex regions state file from ", f_complex, "...")
  complex <- fread(f_complex)
  assert_that(
    "chrom" %in% colnames(complex),
    "start" %in% colnames(complex),
    "end" %in% colnames(complex)
  ) %>% invisible()
}

### Check SV groups file
if (!is.null(f_groups)) {
  message(" * Reading SV group file from ", f_groups, "...")
  groups <- fread(f_groups)
  assert_that(
    "chrom" %in% colnames(groups),
    "start" %in% colnames(groups),
    "end" %in% colnames(groups),
    "group_id" %in% colnames(groups)
  ) %>% invisible()
  groups[, group_id := paste("SV group", group_id)]
}

### Check single cell segmentation file
if (!is.null(f_scsegments)) {
  message(
    " * Reading per-cell segmentation regions state file from ",
    f_scsegments,
    "..."
  )
  scsegments <- fread(f_scsegments)
  assert_that(
    "sample" %in% colnames(scsegments),
    "cell" %in% colnames(scsegments),
    "chrom" %in% colnames(scsegments),
    "position" %in% colnames(scsegments)
  ) %>% invisible()
  scsegments[, sample_cell := paste(sample, "-", cell)]
}


################################################################################
# Actual plot                                                                  #
################################################################################

# One PDF per chromosome. The tables above are read once; each call works on
# its own chromosome subset (local copies), so the output is the same as one
# script run per chromosome.
plot_chromosome <- function(CHROM, f_out) {
  counts <- counts[chrom == CHROM]
  if (!is.null(f_calls)) {
    svs <- svs[chrom == CHROM]
  }
  if (!is.null(f_segments)) {
    seg <- seg[chrom == CHROM]
  }
  if (!is.null(f_truth)) {
    simul <- simul[chrom == CHROM]
  }
  if (!is.null(f_strand)) {
    strand <- strand[chrom == CHROM]
  }
  if (!is.null(f_complex)) {
    complex <- complex[chrom == CHROM]
    message(
      "   --> Found ",
      nrow(complex),
      " complex region(s) in chromosome ",
      CHROM
    )
  }
  if (!is.null(f_groups)) {
    groups <- groups[chrom == CHROM]
    message("   --> Found ", nrow(groups), " SV groups in chromosome ", CHROM)
  }
  if (!is.null(f_scsegments)) {
    scsegments <- scsegments[chrom == CHROM]
  }

  # Plot always a few cells per page!
  y_lim <- 3 * counts[, median(w + c)]
  # x_lim <- seg_max[seg_max$chrom == "chr1", "V1"][[1]] * 100000
  n_cells <- length(unique(counts[, sample_cell]))
  i <- 1


  message(" * Plotting ", CHROM, " (", f_out, ")")
  cairo_pdf(f_out,
    width = 14,
    height = 10,
    onefile = T
  )
  while (i <= n_cells) {
    message(" * Processing cells from ", i, " to ", i + cells_per_page - 1)

    # Subset to this set of cells:
    CELLS <-
      unique(counts[, .(sample_cell)])[i:(min(i + cells_per_page - 1, n_cells))]
    setkey(CELLS, sample_cell)

    # Subset counts
    local_counts <-
      counts[CELLS, on = .(sample_cell), nomatch = 0]

    # Start major plot
    plt <- ggplot(local_counts)

    # Add background colors for segments, if available:
    # if (background_segment == TRUE) {
    if (!is.null(f_segments)) {
      message("   * Adding segment colors")
      # Segments need to be multiplied by "CELLS"
      local_seg <- CELLS[, as.data.table(seg), by = sample_cell]
      if (nrow(local_seg) > 0) {
        plt <- plt +
          geom_rect(
            data = local_seg,
            alpha = 0.4,
            aes(
              xmin = start,
              xmax = end,
              ymin = -Inf,
              ymax = Inf,
              fill = SV_class
            )
          ) + labs(fill = "Sample level\nsegmentation") + scale_fill_manual(values = manual_colors_bg) + new_scale_fill()
      }
      # }
    }

    # Add colors for SV calls, if available
    if (!is.null(f_calls)) {
      message("   * Adding SV calls")
      local_svs <- svs[CELLS, on = .(sample_cell), nomatch = 0]
      if (nrow(local_svs) > 0) {
        plt <- plt + new_scale("fill") +

          geom_rect(
            data = local_svs,
            alpha = 0.6,
            aes(
              xmin = start,
              xmax = end,
              ymin = -Inf,
              ymax = Inf,
              fill = SV_class
            )
          ) + labs(fill = "SV class") + scale_fill_manual(values = manual_colors_sv, drop = FALSE) + new_scale_fill()
      }
    }

    # Add bars for true SVs, if available
    if (!is.null(f_truth)) {
      message("   * Adding true SVs")
      local_sim <- simul[CELLS, on = .(sample_cell), nomatch = 0]
      if (nrow(local_sim) > 0) {
        plt <- plt +
          geom_rect(
            data = local_sim,
            aes(
              xmin = start,
              xmax = end,
              ymin = y_lim,
              ymax = Inf,
              fill = SV_class
            )
          )
      }
    }

    # Add lines for single cell segmentation, if available
    # if (background_segment == TRUE) {
    if (!is.null(f_scsegments)) {
      message("   * Adding single cell segments")
      local_scsegments <-
        scsegments[CELLS, on = .(sample_cell), nomatch = 0]
      if (nrow(local_scsegments) > 0) {
        local_scsegments$cat <- rep("dashed", nrow(local_scsegments))
        plt <- plt +
          geom_segment(
            data = local_scsegments,
            aes(
              x = position,
              xend = position,
              y = -Inf,
              yend = y_lim,
              linetype = "dashed"
            ),
            linetype = "dashed",
            color = "black"
          ) + scale_linetype_manual("Single-cell\nsegmentation", values = c("dashed" = 1))
      }
    }
    # }

    # Add bars for strand states, if available
    if (!is.null(f_strand)) {
      message("   * Adding strand states")
      local_strand <-
        strand[CELLS, on = .(sample_cell), nomatch = 0]
      if (nrow(local_strand) > 0) {
        plt <- plt +
          geom_rect(
            data = local_strand,
            aes(
              xmin = start,
              xmax = end,
              ymin = -Inf,
              ymax = -y_lim,
              fill = class
            )
          ) + labs(fill = "Strand State") + scale_fill_manual(values = manual_colors_ss, drop = FALSE) + new_scale_fill()
      }
    }

    # Add bars for SV group, if available
    if (!is.null(f_groups)) {
      message("   * Adding SV groups")
      if (nrow(groups) > 0) {
        plt <- plt +
          geom_rect(
            data = groups,
            aes(
              xmin = start,
              xmax = end,
              ymin = .85 * y_lim,
              ymax = Inf,
              fill = group_id
            )
          )
        # # Add colors for SV classes

        # print(manual_colors)
        manual_colors <-
          c(
            manual_colors,
            setNames(
              colorRampPalette(brewer.pal(12, "Set2"))(nrow(groups)),
              groups$group_id
            )
          ) # Add colors for SV classes
        # print(manual_colors)
      }
    }

    # Add bars for complex states, if available
    if (!is.null(f_complex)) {
      message("   * Adding complex intervals")
      if (nrow(complex) > 0) {
        complex$type <- "complex"
        print(complex)
        plt <- plt +
          geom_rect(
            data = complex,
            aes(
              xmin = start,
              xmax = end,
              ymin = y_lim,
              ymax = Inf,
              fill = type
            )
          ) + labs(fill = "Complex event") + scale_fill_manual(values = manual_colors_cx)
      }
    }

    message("   * Adding actual W/C counts")
    plt <- plt +
      geom_rect(aes(
        xmin = start,
        xmax = end,
        ymin = 0,
        ymax = -w
      ), fill = "sandybrown") +
      geom_rect(aes(
        xmin = start,
        xmax = end,
        ymin = 0,
        ymax = c
      ), fill = "paleturquoise4")


    # Highlight None bins, if requested
    none_bins <- local_counts[class == "None"]
    if (show_none == T && nrow(none_bins) > 0) {
      message("   * Highlighting None bins")
      plt <- plt +
        geom_segment(
          data = none_bins,
          aes(
            x = start,
            xend = end,
            y = 0,
            yend = 0
          ),
          col = "black",
          size = 2
        )
    }


    message("   * Adding labels, etc.")
    # print(manual_colors)
    plt <- plt +
      facet_wrap(~sample_cell, ncol = 1) +
      ylab("Watson | Crick") + xlab(NULL) +
      scale_x_continuous(breaks = pretty_breaks(12), labels = format_Mb) +
      scale_y_continuous(breaks = pretty_breaks(3)) +
      coord_cartesian(ylim = c(-y_lim, y_lim)) +

      theme_minimal() +
      theme(
        panel.spacing = unit(0, "lines"),
        axis.ticks.x = element_blank(),
        # strip.background = element_rect(color = "#eeeeee", fill = "#eeeeee"),
        strip.text = element_text(size = 8),
        # legend.position = "none"
        legend.position = "right",
        legend.key = element_rect(color = "black"),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 10)
      ) +
      ggtitle(paste(
        "Sample:",
        tools::file_path_sans_ext(basename(f_counts), compression = TRUE),
        ", chrom:",
        CHROM,
        ", Assembly:",
        assembly
      ))

    message("   * outputting")
    print(plt)
    i <- i + cells_per_page
  } # while
  dev.off()
} # plot_chromosome

for (k in seq_along(CHROMS)) {
  plot_chromosome(CHROMS[k], f_outs[k])
}


# plot.SV_calls(
#   arg.segments = "Selection_jointseg.txt",
#   arg.singlecellsegments = "Selection_singleseg.txt",
#   arg.strand = "StrandPhaseR_final_output.txt",
#   arg.complex = "simpleCalls_llr4_poppriorsTRUE_haplotagsFALSE_gtcutoff0.05_regfactor6_filterTRUE.complex.tsv",
#   arg.groups = "simpleCalls_llr4_poppriorsTRUE_haplotagsFALSE_gtcutoff0.05_regfactor6.tsv",
#   arg.calls = "simpleCalls_llr4_poppriorsTRUE_haplotagsFALSE_gtcutoff0.05_regfactor6_filterTRUE.tsv",
#   arg.counts = "RPE-BM510.txt.gz",
#   arg.chromosome = "chr1",
#   arg.output = "TEST_chr1.pdf",
#   background_segment = TRUE
# )
# dev.off()
