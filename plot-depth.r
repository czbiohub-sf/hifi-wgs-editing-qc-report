#! /path/to/Rscript --vanilla --default-packages=utils

args <- commandArgs(TRUE)
file1 = args[1]
file2 = if (length(args) > 1) { args[2] } else { NULL }
scale = if (length(args) > 2) { int(args[3]) } else { 3 }
GENOME = if (length(args) > 3) { args[4] } else { "hg38" }

suppressPackageStartupMessages({
if(!require(karyoploteR)){
    install.packages("karyoploteR")
    library(somepackage)
}
if((length(args) > 3) and !require(BSgenome)){
    install.packages("BSgenome")
    library(BSgenome)
}
})

threshold=2
SCALE <- 3
POINTSIZE <- 0.35
POINTGLYPH <- 19
#GENOME <- 'BSgenome.Hsapiens.NCBI.T2T.CHM13v2.0'
GENOME <- 'hg38'
DATA_CHR_PREFIX <- 'chr'  # empty for hg002
DATA_CHR_SUFFIX <- ''  # "_PATERNAL"/"_MATERNAL" for hg002
REF_CHR_PREFIX <- 'chr'

# convert to pdf:
# magick *_chr{1..9}.png *_chr1{0..9}.png *_chr2{0..2}.png *_chr{X,Y}.png CZML1098_G5_depth_vs_WGSML0017.pdf

#jax_depth <- read.table(file="../jax_kolf.regions.bed.gz", header=FALSE, sep="\t")
#jax_depth <- setNames(jax_depth, c("chr", "start", "end", "depth"))
#jax_depth_low <- jax_depth[jax_depth$depth < threshold,]

#wt_depth <- read.table(file="../czML1098_WGSML0017.HG002.regions.bed.gz", header=FALSE, sep="\t")
wt_depth <- read.table(file="../czML1098_WGSML0017.GRCh38.regions.bed.gz", header=FALSE, sep="\t")
wt_depth <- setNames(wt_depth, c("chr", "start", "end", "depth"))
wt_depth_low <- wt_depth[wt_depth$depth < threshold,]
SEQ_NAME <- "WGSML0017        \nCZML1098         "
name <- "wgsml0017_czml1098_depth_"

#CZML1098_G5 <- read.table(file="../czML1098_G5.HG002.regions.bed.gz", header=FALSE, sep="\t")
CZML1098_G5 <- read.table(file="../czML1098_WGSML0017.GRCh38.regions.bed.gz", header=FALSE, sep="\t")
CZML1098_G5 <- setNames(CZML1098_G5, c("chr", "start", "end", "depth"))
CZML1098_G5_LOW <- CZML1098_G5[CZML1098_G5$depth < threshold,]

COMPARE <- CZML1098_G5
COMPARE_LOW <- CZML1098_G5_LOW
#COMPARE_NAME <- " G5         \nCZML1098         "
COMPARE_NAME <- "WGSML0017        \nCZML1098         "


plot_depth <- function(points, low, data_chr, ref_chr, name)
{
	png(paste(name, ref_chr, ".png", sep=""), width = 1500*SCALE, height = 900*SCALE)
	pp <- getDefaultPlotParams(plot.type=1)
	
	kp <- plotKaryotype(genome=GENOME, main=paste(data_chr, " read depth (500bp window)"), plot.type=1, chr=ref_chr, cex=POINTSIZE*SCALE)
	depthmax <- 50

	panel <- 1
	pts_chr <- points[points$chr==data_chr,]
	kpPoints(kp, x=pts_chr$start, y=0.5+(pmin(pts_chr$depth, depthmax) / depthmax)/2, chr=ref_chr, col='darkorange', data.panel=panel, pch=POINTGLYPH, cex=POINTSIZE*SCALE)
	pts_chr_low <- low[low$chr==data_chr,]
	kpPoints(kp, x=pts_chr_low$start, y=0.5+(pmin(pts_chr_low$depth, depthmax) / depthmax)/2, chr=ref_chr, col='red', data.panel=panel, pch=POINTGLYPH, cex=POINTSIZE*SCALE)

	pts_chr <- COMPARE[COMPARE$chr==data_chr,]
	kpPoints(kp, x=pts_chr$start, y=-0.05+(pmin(pts_chr$depth, depthmax) / depthmax)/2, chr=ref_chr, col='darkorchid', data.panel=panel, pch=POINTGLYPH, cex=POINTSIZE*SCALE)
	pts_chr_low <- COMPARE_LOW[COMPARE_LOW$chr==data_chr,]
	kpPoints(kp, x=pts_chr_low$start, y=-0.05+(pmin(pts_chr_low$depth, depthmax) / depthmax)/2, chr=ref_chr, col='red', data.panel=panel, pch=POINTGLYPH, cex=POINTSIZE*SCALE)

	kpAxis(kp, ymin=0, ymax=depthmax, r0=0.5,r1=1.0, numticks=11, data.panel=panel, cex=SCALE)
	kpAxis(kp, ymin=0, ymax=depthmax, r0=-0.05,r1=0.5-0.05, numticks=11, data.panel=panel, cex=SCALE)
	kpAddLabels(kp, labels=SEQ_NAME, r0=0.5, r1=1.0, data.panel=panel, cex=SCALE)
	kpAddLabels(kp, labels=COMPARE_NAME, r0=-0.05, r1=0.5, data.panel=panel, cex=SCALE)
	dev.off()
}

#for (chrom in 1:22) { 
for (chrom in 9:9) { 
	data_chr_str <- paste(DATA_CHR_PREFIX, chrom, DATA_CHR_SUFFIX, sep="")
	ref_chr_str <- paste(REF_CHR_PREFIX, chrom, sep="")
	plot_depth(wt_depth, wt_depth_low, data_chr_str, ref_chr_str, name)
}

chrom <- 'X'
data_chr_str <- paste(DATA_CHR_PREFIX, chrom, DATA_CHR_SUFFIX, sep="")
ref_chr_str <- paste(REF_CHR_PREFIX, chrom, sep="")
plot_depth(wt_depth, wt_depth_low, data_chr_str, ref_chr_str, name)

chrom <- 'Y'
data_chr_str <- paste(DATA_CHR_PREFIX, chrom, DATA_CHR_SUFFIX, sep="")
ref_chr_str <- paste(REF_CHR_PREFIX, chrom, sep="")
plot_depth(wt_depth, wt_depth_low, data_chr_str, ref_chr_str, name)