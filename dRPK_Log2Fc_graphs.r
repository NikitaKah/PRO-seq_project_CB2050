library(ggplot2)
library(ggrepel)

#Files are not available for public at the moment
inFile <- "/Users/nikita/Desktop/Project_PRO-seq/KSHV_mTx_aggregated__groupsInRows_against_NT.txt"
aggFile <- read.table(inFile, header = TRUE)
outDir <- dirname(inFile)

#NT is the reference (skipped)
conditions <- c("Herpes_NT", "Herpes_30min", "Herpes_8h",
                "Herpes_24h", "Herpes_36h", "Herpes_72h")


#Selecting how to label/colour the transcripts, top 10% on either and both. 
nLabD <- 10     
nLabL <- 10     
colQ  <- 0.90   


#Best transcript per gene on one axis
pickTop <- function(df, col, n) {
  o <- df[order(abs(df[[col]]), decreasing = TRUE), ]
  o <- o[!duplicated(o$geneName), ]
  o$id[seq_len(min(n, nrow(o)))]
}

#Add colour groups and labels for one condition
prepPanel <- function(df) {
  df <- df[!is.na(df$log2FC) & !is.na(df$dRPK), ]
  if (nrow(df) == 0) return(NULL)
  df$id <- seq_len(nrow(df))
  
  #Colour groups (top 10%)
  topD <- abs(df$dRPK)   >= quantile(abs(df$dRPK),   colQ)
  topL <- abs(df$log2FC) >= quantile(abs(df$log2FC), colQ)
  df$group <- "Other"
  df$group[topD & !topL] <- "Top 10% dRPK"
  df$group[topL & !topD] <- "Top 10% log2FC"
  df$group[topD &  topL] <- "Both"
  
  ids <- union(pickTop(df, "dRPK", nLabD), pickTop(df, "log2FC", nLabL))
  df$label <- NA_character_
  df$label[df$id %in% ids] <- as.character(df$geneName[df$id %in% ids])
  df
}

#Plotting functions
plotRegulation <- function(regulation, pdfName = NULL) {
  panels <- lapply(conditions[-1], function(cond) {
    d <- prepPanel(subset(aggFile, condition == cond & Regulation == regulation))
    if (!is.null(d)) d$condition <- cond
    d
  })
  plotDF <- do.call(rbind, panels)
  if (is.null(plotDF)) stop("No rows found for regulation = ", regulation)
  
  plotDF$condition <- factor(plotDF$condition, levels = conditions[-1])
  plotDF$group <- factor(plotDF$group,
                         levels = c("Both", "Top 10% dRPK", "Top 10% log2FC", "Other"))
  
  p <- ggplot(plotDF, aes(log2FC, dRPK, colour = group)) +
    geom_point(alpha = 0.3, size = 1.5) +
    geom_text_repel(aes(label = label), colour = "black", size = 2.6,
                    na.rm = TRUE, max.overlaps = Inf,
                    box.padding = 0.4, point.padding = 0.2,
                    segment.size = 0.2, segment.colour = "grey40",
                    min.segment.length = 0, seed = 1) +
    scale_colour_manual(values = c("Both" = "purple",
                                   "Top 10% dRPK" = "hotpink",
                                   "Top 10% log2FC" = "blue",
                                   "Other" = "grey70"),
                        name = NULL) +
    facet_wrap(~condition, nrow = 2, scales = "free") +
    theme_bw() +
    theme(legend.position = "bottom",
          legend.text = element_text(size = 14),
          legend.key.size = unit(1.2, "cm"))
  
  if (is.null(pdfName)) {
    print(p)
  } else {
    ggsave(file.path(outDir, pdfName), p, width = 14, height = 9)
  }
  invisible(p)
}

plotRegulation("DownHC")                                    
plotRegulation("DownHC", "KSHV_DownHC_log2FC_dRPK.pdf")     
plotRegulation("UpHC",   "KSHV_UpHC_log2FC_dRPK.pdf")       
