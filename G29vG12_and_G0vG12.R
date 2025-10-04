source("compute_cmh_ne.R")
dir.data="/Users/aakankshasingh/Desktop/tmp_data/"
nsubdatasets=50 #number of sub-data files
setwd("/Users/aakankshasingh/Desktop/final_data")

######################################## Calculating p values using the CMH test#############################
#############################################################################################################

###Analysis of G29 vs G12 populations###

G12.npops=3
G12.root.pop=c("Cherry","Cranb","Strawb")
G12.hap.poolsizes=c(210,210,200)

G29.npops=11
G29.rootpop.name=c(rep("Cherry",3),rep("Cranb",5),rep("Strawb",3))
G29.hap.poolsizes=rep(210,11)

res.ne_29v12=matrix(0,nsubdatasets,G29.npops) #to obtain estimates of Ne for each sub-data set
for(ii in 1:nsubdatasets){
  tmp.geno=read.table(bzfile(paste0(dir.data,"/G29/geno.",ii,".bz2")))
  tmp.ref_pop=read.table(bzfile(paste0(dir.data,"/G12/geno.",ii,".bz2")))
  #compute estimate of ne for this data set and each population in turn
  for(j in 1:G29.npops){
    tmp.index.rootpop=which(G12.root.pop==G29.rootpop.name[j])
    res.ne_29v12[ii,j]=Ne_function_mod(tmp.geno[,(2*j-c(1,0))],tmp.ref_pop[,(2*tmp.index.rootpop-c(1,0))],G29.hap.poolsizes[j],G12.hap.poolsizes[tmp.index.rootpop],ngen=17)
  }
  if(ii==1){
    g29.geno=tmp.geno
    g12.geno=tmp.ref_pop
  }else{
    g29.geno=rbind(g29.geno,tmp.geno)
    g12.geno=rbind(g12.geno,tmp.ref_pop)
  }
  cat(ii," out of ",nsubdatasets," done\n")
}

summary(res.ne_29v12)
estimated.ne_29v12=round(colMeans(res.ne_29v12))
res.cmh_29v12=matrix(0,nrow(g29.geno),3) #store adjusted cmh value for the three comparisions

##cmh.test
for(i in 1:3){
  tmp.index.derived.pop=which(G29.rootpop.name==G12.root.pop[i])
  range.index.derived.pop=2*range(tmp.index.derived.pop)
  range.index.derived.pop=seq(range.index.derived.pop[1]-1,range.index.derived.pop[2])
  res.cmh_29v12[,i]=cmh.test(strains.count = g29.geno[,range.index.derived.pop],root.counts = g12.geno[,2*i-c(1,0)],strain.poolsize = G29.hap.poolsizes[tmp.index.derived.pop],root.poolsize = G12.hap.poolsizes[i],ne = estimated.ne_29v12[tmp.index.derived.pop],ngen = 17)
}

###Analysis of G12 vs G0 populations###

G0.npops=1
G0.root.pop=c("G0 population")
G0.hap.poolsizes=210

G12.npops=3
G12.rootpop.name=c("Cherry","Cranb","Strawb")
G12.hap.poolsizes=c(210,210,200)

res.ne_G12vG0=matrix(0,nsubdatasets,G12.npops) #to obtain estimates of Ne for each sub-data set
for(ii in 1:nsubdatasets){
  tmp.geno=read.table(bzfile(paste0(dir.data,"/G12/geno.",ii,".bz2")))
  tmp.ref_pop=read.table(paste0(dir.data,"/G12/rootgeno.",ii))
  #compute estimate of ne for this data set and each population in turn
  for(j in 1:G12.npops){
    tmp.index.rootpop=which(G0.root.pop==G12.rootpop.name[j])
    res.ne_G12vG0[ii,j]=Ne_function_mod(tmp.geno[,(2*j-c(1,0))],tmp.ref_pop,G12.hap.poolsizes[j],210,ngen=12)
    
  }
  if(ii==1){
    g12.geno=tmp.geno
    g0.geno=tmp.ref_pop
  }else{
    g12.geno=rbind(g12.geno,tmp.geno)
    g0.geno=rbind(g0.geno,tmp.ref_pop)
  }
  cat(ii," out of ",nsubdatasets," done\n")
}

summary(res.ne_G12vG0)
estimated.ne_G12vG0=round(colMeans(res.ne_G12vG0))
res.cmh_G12vG0=matrix(0,nrow(g12.geno),1) #store adjusted cmh value for the three comparisions

##cmh.test
res.cmh_G12vG0=cmh.test(strains.count = g12.geno,root.counts = g0.geno,strain.poolsize =G12.hap.poolsizes,root.poolsize = 210,ne = estimated.ne_G12vG0,ngen = 12)

################################################Total_info_table creation##################################
###########################################################################################################

##Importing snp data##
for(ii in 1:50){
  if(ii==1)
    snpdet=read.table(bzfile(paste0("/Users/aakankshasingh/Desktop/tmp_data/snp data/snpdet.",ii,".bz2")))
  else
    snpdet=rbind(snpdet,(read.table(bzfile(paste0("/Users/aakankshasingh/Desktop/tmp_data/snp data/snpdet.",ii,".bz2")))))
}

###Big data Frame creation######
total_info_table=cbind(snpdet,res.cmh_29v12,res.cmh_G12vG0)
total_info_table<-subset(total_info_table, select = -c(3,4) )# Droping info about the base pairs
colnames(total_info_table)=c("CTG","Position","CMH_G29vG12_Cherry","CMH_G29vG12_Cranb","CMH_G29vG12_Straw","CMH_G12vG0")
tmp.ord=order(total_info_table$CTG,as.numeric(total_info_table$Position)) #It seems quite important to specify the as.numeric!
total_info_table=total_info_table[tmp.ord,]
write.csv(total_info_table,"total_info_table.csv")

###histogram of the distribution of the p values##
par(mfrow=c(2,2))
hist(total_info_table$CMH_G29vG12_Cherry,main="Distribution of p-values for cherries G29vG12")
hist(total_info_table$CMH_G29vG12_Cranb,main="Distribution of p-values for cranberries G29vG12")
hist(total_info_table$CMH_G29vG12_Straw,main="Distribution of p-values for strawberries G29vG12")
hist(total_info_table$CMH_G12vG0,main="Distribution of p-values G0vG12")

#########################Calculating Fst for all populations G12 and G29#####################################
#############################################################################################################
root.refcount=g12.geno[,2*(1:3)-1]
root.coverage=g12.geno[,2*(1:3)]+root.refcount
strains.refcount=g29.geno[,2*(1:11)-1]
strains.coverage=g29.geno[,2*(1:11)]+strains.refcount
rootpoolsize=G12.hap.poolsizes
strain.poolsize=G29.hap.poolsizes

pooldata=new("pooldata")
pooldata@refallele.readcount=as.matrix(cbind(root.refcount,strains.refcount))
pooldata@readcoverage=as.matrix(cbind(root.coverage,strains.coverage))
pooldata@poolsizes=c(rootpoolsize,strain.poolsize)
pooldata@poolnames=c("G12_ce","G12_cr","G12_fr","G29_ceA", "G29_ceB","G29_ceC","G29_crA","G29_crB","G29_crC","G29_crD","G29_crE","G29_frA","G29_frB","G29_frC")
pooldata@npools=length(pooldata@poolnames)
pooldata@nsnp=nrow(pooldata@refallele.readcount)
pooldata@snp.info=matrix(0,pooldata@nsnp,4)


fst.pairwise.matrix=computePairwiseFSTmatrix(pooldata)

####Creating the heat and dendrogram for the fst values####
#Creating heatmap with just G29 and G12 values
#heatmap(fst.pairwise.matrix$PairwiseFSTmatrix[1:14,1:14],col = heat.colors(256))
heatmap.2(fst.pairwise.matrix$PairwiseFSTmatrix, scale = "none", col =heat.colors(256),dendrogram="row",
          trace = "none", density.info = "none")
##Heatmap with just G29 values
mp_G29=fst.pairwise.matrix$PairwiseFSTmatrix[-c(1,2,3),-c(1,2,3)]
heatmap.2(mp_G29, scale = "none", col =heat.colors(256),dendrogram="row",
          trace = "none", density.info = "none")

##Creating Pca
par(mfrow=c(1,1))
tmp.svd=svd(fst.pairwise.matrix$PairwiseFSTmatrix)
tmp.perc=round(100*tmp.svd$d**2/(sum(tmp.svd$d**2)),2)
plot(tmp.svd$u,xlab=paste0("PC1 (",tmp.perc[1],"%)"),ylab=paste0("PC2 (",tmp.perc[2],"%)"))
text(tmp.svd$u,pooldata@poolnames)

#####################################Plotting the manhattans##################################
##############################################################################################
#Creating a list of 10 largest contigs
contigs=as.data.frame(table(total_info_table$CTG))##Finding the frequency of the contigs
contigs=contigs[with(contigs,order(-Freq)), ]

##Matrix with q values
q_ce=qvalue(res.cmh_29v12[,1])$qvalues
q_cr=qvalue(res.cmh_29v12[,2])$qvalues
q_fr=qvalue(res.cmh_29v12[,3])$qvalues
qval=cbind(q_ce,q_cr,q_fr)
qval[,1:3] <- -log10(qval[,1:3])
tt=qval>2
tt[is.na(tt)]=F
dum = tt[,1]*1+
     tt[,2]*2 +
     tt[,3]*4
table(dum)

head(qval)
####Cherries
cherries=filterG12_function(snpdet$V1,snpdet$V2,res.cmh_29v12[,1],q_ce,g12.geno[,1:2]) ##function removes all rows where g12 was 0 or 1 and orders it according to position
plot_ce<-plot10_largest_contigs(cherries,"Cherry","10 Largest contigs with -log10(P) >5 ")
plot_q_val=plotq_val(cherries,"Cherry","10 Largest contigs ")
plot_q_val
head(cherries)
##Cranberries
cranb=filterG12_function(snpdet$V1,snpdet$V2,res.cmh_29v12[,2],q_cr,g12.geno[,3:4])
plot_cr<-plot10_largest_contigs(cranb,"Cranberries","10 Largest contigs with -log10(P) >5")
plot_qval_cr=plotq_val(cranb,"Cranberries","10 Largest contigs ")
plot_qval_cr
##Strawberries
straw=filterG12_function(snpdet$V1,snpdet$V2,res.cmh_29v12[,3],q_fr,g12.geno[,5:6])
plot_st<-plot10_largest_contigs(straw,"Strawberries","10 Largest contigs with -log10(P) >5")
plot_qval_fr=plotq_val(straw,"Strawberries","10 Largest contigs ")
plot_qval_fr

plot10_largest_contigs(cherries,"Cherry","10 Largest contigs with -log10(P) >5 ")
plot10_largest_contigs(cranb,"Cranberries","10 Largest contigs with -log10(P) >5")
plot10_largest_contigs(straw,"Strawberries","10 Largest contigs with -log10(P) >5")

##Checking the distribution of p values######
#cerries
cerries=subset(g29.geno, select = c(1:6) ) 
refcount_ce=cerries[,2*(1:3)-1]
coverage_ce=cerries[,2*(1:3)]+refcount_ce ##calculating total allelic frequencies in the theree populations
checking_pval_distribution_ce=refcount_ce/coverage_ce
p_ce=res.cmh_29v12[,1]
checking_pval_distribution_ce=cbind(checking_pval_distribution_ce,p_ce)
freq12=g12.geno[,1]/(g12.geno[,1]+g12.geno[,2])
checking_pval_distribution_ce=cbind(freq12,checking_pval_distribution_ce)
#checking_pval_distribution_ce=checking_pval_distribution_ce %>% mutate(max29=max(V1,V3,V5)) %>% mutate(min29=min(V1,V3,V5)) %>% mutate(av29=sum(V1,V3,V5)/3)
max29=apply(checking_pval_distribution_ce[,2:4],1,max)
min29=apply(checking_pval_distribution_ce[,2:4],1,min)
av29=apply(checking_pval_distribution_ce[,2:4],1,mean)
checking_pval_distribution_ce=cbind(checking_pval_distribution_ce,max29,min29,av29)
ce_common12=checking_pval_distribution_ce %>% filter(freq12 >= 0.1 & freq12 <=0.9)
ce_common=checking_pval_distribution_ce %>% filter(freq12 >= 0.1 & freq12 <=0.9 & min29 > 0 & max29 <1 )
par(mfrow=c(1,3))

hist(checking_pval_distribution_ce[,5])
hist(ce_common12[,5])
hist(ce_common[,5])

tab=checking_pval_distribution_ce %>% mutate(logp=-log10(p_ce)) %>% sample_n(500000)
p=ggplot(tab, aes(x = freq12, y = logp)) + geom_point(alpha = 0.75)
p=ggplot(tab, aes(x = min29, y = logp)) + geom_point(alpha = 0.75)
p=ggplot(tab, aes(x = max29, y = logp)) + geom_point(alpha = 0.75)

hist(freq12,breaks = 100)

x=colMeans(res.ne_29v12)
colMeans(res.ne_G12vG0)
print(res.ne_29v12)
summary(res.ne_29v12)

library(matrixStats)
colSds(res.ne_29v12)
colSds(res.ne_G12vG0)
citation()



