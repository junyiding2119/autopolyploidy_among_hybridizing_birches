#!/bin/bash

vcf="/data_analysis/costataeEvolution/Result/00structure_pca/03.allInd.allChr.bisnp.QC.vcf.gz"
export vcf

header_line=$(zcat $vcf | head -61 | tail -1)
NF=$(echo "$header_line" | awk '{print NF}')
indices=$(seq 10 $NF)
ids=$(echo "$header_line" | cut -f 10-$NF)

process_sample() {
    local col_index=$1
    local sample_id=$2
    
    zgrep -v "##" $vcf | cut -f $col_index | grep -v "^\.\/\.\/\.\/\.:" | cut -f 2 -d ":" > ./heterozygous_sites_ratios/allele_frequency.${sample_id}.txt
}

export -f process_sample

paste <(echo "$indices") <(echo "$ids" | tr '\t' '\n') | parallel --colsep '\t' --progress -j 32 process_sample {1} {2}

vcf="/data_analysis/costataeEvolution/Result/00structure_pca/03.allInd.allChr.bisnp.QC.vcf.gz"
export vcf

header_line=$(zcat $vcf | head -61 | tail -1)
NF=$(echo "$header_line" | awk '{print NF}')
indices=$(seq 10 $NF)
ids=$(echo "$header_line" | cut -f 10-$NF)

process_sample() {
    local col_index=$1
    local sample_id=$2
    
    zgrep -v "##" $vcf | cut -f $col_index | grep -v "^\.\/\.\/\.\/\.:" | cut -f 2 -d ":" > ./heterozygous_sites_ratios/allele_frequency.${sample_id}.txt
}

export -f process_sample

paste <(echo "$indices") <(echo "$ids" | tr '\t' '\n') | parallel --colsep '\t' --progress -j 32 process_sample {1} {2}

paste allele_frequency*txt > all.allele_frequency.txt

library(data.table)
reads_all <- read.delim("./all.allele_frequency.txt", header = T)
pop_id <- read.delim("clipboard",header = F) 

process_column <- function(reads) {
  dt <- as.data.table(tstrsplit(reads, ",", fixed = TRUE, type.convert = TRUE))
  mat <- as.matrix(dt)
  rs <- rowSums(mat)
  mat <- mat[rs >= 30, , drop = FALSE]
  if(nrow(mat) == 0) return(numeric(0))
  props <- as.vector(t(mat / rowSums(mat)))
  props[props > 0.1 & props < 0.9]
}

n_ind <- ncol(reads_all)

all_data <- vector("list", n_ind)
for(i in seq_len(n_ind)){
  all_data[[i]] <- process_column(reads_all[, i])
  if(i %% 10 == 0) print(paste(i, "/", n_ind, "finish"))
}

pdf("heterozygous_sites_ratios_double_check.pdf", width = 9, height = 22)
par(mfrow=c(7,6))
par(pin = c(1.2, 1.5), family = "serif")
for(i in seq_len(n_ind)){
  hist(all_data[[i]], xlab = "", ylab = "", 
       main = bquote(italic(.(pop_id[i, 2])) ~ "(" * .(pop_id[i, 1]) * ")"),
       yaxt = "n", cex.main = 0.8)
}
dev.off()
