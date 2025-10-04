library(ACER)
library(poolfstat)
library(lawstat)
library(qvalue)
library(data.tree)
library(readr)
library(ggrepel)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(gplots)
library(ggfortify)


Ne_function_mod<-function(derived_pop_counts,ancestral_pop_counts,derived_pop_poolsize,ancestral_pop_poolsize,ngen)
{
  require(poolfstat) #to be  sure that the package is loaded
  root.coverage=rowSums(ancestral_pop_counts)
  root.refcount=ancestral_pop_counts[,1]
  strains.refcount=derived_pop_counts[,1]
  strains.coverage=rowSums(derived_pop_counts)
  pooldata=new("pooldata") 
  pooldata@refallele.readcount=as.matrix(cbind(root.refcount,strains.refcount))
  pooldata@readcoverage=as.matrix(cbind(root.coverage,strains.coverage))
  pooldata@poolsizes=c(ancestral_pop_poolsize,derived_pop_poolsize)
  
  pooldata@poolnames=c("Anc","Der")
  pooldata@npools=length(pooldata@poolnames)
  pooldata@nsnp=nrow(pooldata@refallele.readcount)
  pooldata@snp.info=matrix(0,pooldata@nsnp,2)
  
  fst=computeFST(pooldata)$FST
  strains.Ne=ngen/(2*fst)#rough estimator: Fst=t/2N
  
  return(strains.Ne)
}

cmh.test<-function(strains.count,root.counts,strain.poolsize,root.poolsize,ne,ngen)
{ 
  require(ACER)
  nreplicate=ncol(strains.count)/2
  if(nreplicate!=length(strain.poolsize)){stop("ERROR: The number of strains is not equal to the length of the vector strain.poolsize\n")}  
  if(nreplicate!=length(ne)){stop("ERROR: The number of strains is not equal to the length of the vector ne\n")}  
  root.coverage=rowSums(root.counts)
  root.refcount=root.counts[,1]
  strains.refcount=strains.count[,2*(1:nreplicate)-1]
  strains.coverage=strains.count[,2*(1:nreplicate)] + strains.refcount
  nsnps=nrow(strains.count)
  
  freqMat=covMat=matrix(0,nsnps,nreplicate*2)
  freqMat[,(2*(1:nreplicate)-1)]=root.refcount/root.coverage 
  covMat[,(2*(1:nreplicate)-1)]=root.coverage    
  freqMat[,2*(1:nreplicate)]=as.matrix(strains.refcount/strains.coverage)
  covMat[,2*(1:nreplicate)]=as.matrix(strains.coverage)
  
  poolsize.vect=gen.vect=ne.vect=rep(0,nreplicate*2)
  poolsize.vect[2*(1:nreplicate)-1]=root.poolsize
  poolsize.vect[2*(1:nreplicate)]=strain.poolsize
  res.cmh=adapted.cmh.test(freq=freqMat, coverage=covMat, Ne=ne, gen=c(0,ngen), repl=1:nreplicate, poolSize=poolsize.vect)
  
  dum.maf=0.5-abs(0.5-rowMeans(freqMat))
  res.cmh[dum.maf==0]=NA
  return(res.cmh)
}

add_row_numbers <- function(df, name = "row_number", zero_based = FALSE) {
  
  # Drop variable if exists
  if (name %in% names(df)) df[, name] <- NULL
  
  # Create sequence of integers
  sequence <- seq.int(1, to = nrow(df))
  
  if (zero_based) sequence <- sequence - 1L
  
  # Add sequence to data frame
  df[, name] <- sequence
  
  # Move variable to the first column position
  df <- select(df, !!name, everything())
  
  return(df)
  
}


#Plot the 10 largest contigs

plot10_largest_contigs<-function(gwas,title_of_plot,subtitle_of_plot)
 {
  list_of_contigs=c("Andromeda","Cepheus","Draco","Contig_5","Contig_6","Contig_9","Contig_8","Contig_10","Contig_13","Contig_16") ##Creating a list of 10 largest contigs
  gwas=gwas %>% filter(CTG %in% list_of_contigs & -log10(P)>5)
  gwas=add_row_numbers(gwas, name = "RN", zero_based = FALSE)
  colnames(gwas)=c("BPcum","CHR","BP","P")
  nCHR <- length(unique(maping_cherries$CHR))
  axis.set <- gwas %>% 
  group_by(CHR) %>% 
  summarize(center = (max(BPcum) + min(BPcum)) / 2)
ylim <- abs(floor(log10(min(gwas$P)))) + 2 
sig <- 5e-8
manhplot <- ggplot(gwas, aes(x = BPcum, y = -log10(P), 
                             color = as.factor(CHR), size = -log10(P))) +
  geom_point(alpha = 0.50) + ggtitle(title_of_plot,subtitle = subtitle_of_plot)+
  geom_hline(yintercept = -log10(sig), color = "grey40", linetype = "dashed") + 
  scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center) +
  scale_y_continuous(expand = c(0,0), limits = c(5, ylim)) +
  scale_color_manual(values = rep(c("#276FBF", "#183059"), nCHR)) +
  scale_size_continuous(range = c(0.2,1)) +
  labs(x = NULL, 
       y = "-log10(p)") + 
  theme_minimal() +
  theme( 
    legend.position = "none",
    panel.border = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 90, size = 10, vjust = 0.5),
    plot.title = element_text(hjust = 0.5,face = "bold"),
    plot.subtitle = element_text(hjust=0.5),
  )
return(manhplot)
}


#Function to remove values where G12 frequencies are 0 and 1
#with this function I plan to do the following three things
#1. add a column to the data frame containing the G12 frequency
#2.Remove the rows where the g12 frequencies are either 0 or 1
#3. Remove the rows additional columns namely the two columns with G12 frequencies and one containg the freq12
## but this function doesn't seem to remove any rows
filterG12_function<-function(CTG,BP,P,g12_data)
{
df=cbind(CTG,BP,P,g12_data)
colnames(df)=c("CTG","BP","P","G12_al","G12_ref")
df[,"freq12"]=df$G12_al/(df$G12_al+df$G12_ref)
df=filter(df,df$freq12 !=0 | df$freq12 !=1)##Removing the values where G12 frequency is 0 or 1
tmp.ord=order(df$CTG,as.numeric(df$BP)) #ordering
df=df[tmp.ord,]
df=subset(df,select= -c(4,5,6))
return(df)
}



###########################################################
#####################Plotting the manhattan for sol########
manhplot <- ggplot(gwas, aes(x = BPcum, y = -log10(qvalue), 
                             color = as.factor(CHR), size = -log10(qvalue))) +
  geom_point(alpha = 0.50) + ggtitle(title_of_plot,subtitle = subtitle_of_plot)+
  geom_hline(yintercept = 10, color = "grey40", linetype = "dashed", size=1) + 
  scale_x_continuous(label = axis.set$CHR, breaks = axis.set$center) +
  scale_y_continuous(expand = c(0,0), limits = c(5, ylim)) +
  scale_color_manual(values = rep(c("#276FBF", "#183059"), nCHR)) +
  scale_size_continuous(range = c(0.2,1)) +
  labs(x = NULL, 
       y = "-log10(qvalue)") + 
  theme_minimal() +
  theme( 
    legend.position = "none",
    panel.border = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.text.x = element_text(angle = 90, size = 10, vjust = 0.5),
    plot.title = element_text(hjust = 0.5,face = "bold"),
    plot.subtitle = element_text(hjust=0.5),
  )
return(manhplot)
}

  
