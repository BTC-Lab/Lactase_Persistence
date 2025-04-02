rm(list=ls())
library(karyoploteR)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)

# Define the dataframe directly within the script
df <- data.frame(
  chr = rep("chr2", 10),
  startA = seq(135780001, 135870001, by=10000),
  endA = seq(135790000, 135880000, by=10000),
  startB = rep(135780001, 10),
  endB = rep(135880000, 10),
  type = rep("AinB", 10),
  roh = c(0.1779949, 0.1810677, 0.1793937, 0.1793937, 0.1803797, 0.1809301, 0.1798982, 0.1777197, 0.1674234, 0.1651990)
)

# Define LCT region dynamically
lct_region <- toGRanges("chr2", 135780001, 135880000)

# Load genome annotation
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

# Generate genes data dynamically
genes.data <- makeGenesDataFromTxDb(txdb=txdb, karyoplot=NULL)
genes.data <- addGeneNames(genes.data)
genes.data <- mergeTranscripts(genes.data)

# Plot settings
pdf("ROh_plot.pdf", width = 10, height = 7)

for(type in 1:7){
  kp <- plotKaryotype(genome="hg38", zoom=lct_region, plot.type = type, labels.plotter = NULL,
                      main="Homozygosity levels around LCT gene in the UAE Cohort (n=43608)")
  
  # Plot genes
  tkpPlotGenes(kp, genes.data, gene.name.position = "top", r0 = 0.5, r1 = 0.8, mark.height = 0.5)
  
  # Plot ROH rectangles and labels
  for (i in 1:nrow(df)) {
    kpRect(kp, chr = "chr2", x0 = df[i, "startA"], x1 = df[i, "endA"], y0 = 0, y1 = df[i, "roh"], col="lightblue")
    kpText(kp, chr="chr2", x=(df[i, "startA"]+df[i, "endA"])/2, 
           y=df[i, "roh"]+0.05, col="red", labels=paste0(round(df[i, "roh"]*100,1),"%"), cex=0.8)
  }
  
  kpAxis(kp, side = 1)
  kpAddBaseNumbers(kp, tick.dist = 10000, units = "Mb", add.units = T, cex = 0.8, 
                   minor.ticks = T, minor.tick.dist = 5000)
  
  # Highlight LCT region
  kpRect(kp, chr = "chr2", x0 = start(lct_region), x1 = end(lct_region), y0 = 0, y1 = 1)
  
  # Annotate key positions
  key_positions <- data.frame(
    x = c(135851076, 135859184, 135840873),
    label = c("intron 13", "intron 9", "exon 17")
  )
  
  for (i in 1:nrow(key_positions)) {
    kpArrows(kp, chr = "chr2", x0 = key_positions$x[i], x1 = key_positions$x[i], 
             y1 = 0.48, y0 = 0.35, col="darkgreen", lwd=1, lty=1)
    kpText(kp, chr="chr2", x=key_positions$x[i], y=0.32, col="black", 
           labels=key_positions$label[i], cex=0.75)
  }
}

dev.off()
