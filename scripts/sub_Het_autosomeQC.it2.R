# [genotype-array-qc] Called by 03_pass2_merged.sh (heterozygosity outliers, pass 2; takes the QC dir as argument).
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>=1) setwd(args[1])  # QC directory containing 4_Het/
library(dplyr)

het.file <- file.path("4_Het/autosomal.het")
roh.file<-file.path("4_Het/autosomal.hom.indiv")

hetdata<-read.table(het.file, header = T)
hetdata$OHET<-(hetdata$N.NM.- hetdata$O.HOM.)

rohdata<-read.table(roh.file, header=T)

hetdata$IID<-as.character(hetdata$IID)
hetdata$FID<-as.character(hetdata$FID)
rohdata$IID<-as.character(rohdata$IID)
rohdata$FID<-as.character(rohdata$FID)
hetdata<-right_join(hetdata,rohdata,by=c("IID","FID"))

M<-lm(OHET~KB,data=hetdata)
hetdata$outlier <- ifelse(hetdata$OHET - (coef(M)[1] + coef(M)[2]*hetdata$KB) 
                           < -4*sd(abs(M$residuals))|
                             hetdata$OHET-mean(hetdata$OHET)>4*sd(hetdata$OHET),
                           "Excluded" ,"Included")

Excluded<-hetdata[hetdata$outlier=="Excluded",c(1,2)]
Included<-hetdata[hetdata$outlier=="Included",c(1,2)]

excl.file <- file.path("4_Het/Excluded.het")
incl.file <- file.path("4_Het/Included.het")
write.table(Excluded,excl.file, quote=F,row.names = F)
write.table(Included,incl.file, quote=F,row.names = F)

