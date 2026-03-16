
# Networks ----------------------------------------------------------------


# Tutorial Gene Expression and Networks -----------------------------------

readcounts=read.table("Tutorial_macaques_readcounts_GeneSymbols.txt", header=TRUE, row.names=1, sep="\t", stringsAsFactors=FALSE)
dim(readcounts)
head(readcounts)

coldata=read.table("Macaques_ID.txt", header=TRUE, row.names=1, sep="\t", stringsAsFactors=FALSE)
dim(coldata)

head(coldata)

#read in the TF genes
TFs = read.table("TFs.txt", header=TRUE, sep="\t", stringsAsFactors=FALSE)
dim(TFs)

## [1] 1834    1

TFs = TFs[,1]
length(TFs)

#install.packages("devtools")
#require(devtools)
#install_version("wTO", version = "2.0.2", repos = "http://cran.us.r-project.org")

#install.packages(c("som", "Rfast", "HiClimR"))
library(wTO)
require(wTO) ## requires is exactly the same as library, I was struggling here

require(magrittr)
1
## [1] 1834

#First, collecting all NC samples:
  
NC = readcounts[,coldata$condition == 'NC']
dim(NC)

## [1] 15115    25

#Removing genes that have less than 10 counts:
  
  NC = NC[rowSums(NC)> 10,]
dim(NC)

## [1] 11432    25

#Then, collecting all LPS samples
  
  LPS = readcounts[,coldata$condition == 'LPS']
dim(LPS)

## [1] 15115    25

LPS = LPS[rowSums(LPS)> 10,] # and removing genes that have less than 10 counts:
dim(LPS)

## [1] 11444    25

library("DESeq2")

#The conditions treatment vs. control (LPS vs. NC) need to be defined 
#as factors for the comparison. The reference (control) in this example is 
##“NC”.coldata$condition = factor(coldata$condition)
#Make a DESeqDataSet object and look at it. It will hold the count 
#information for each gene for each sample.

dds=DESeqDataSetFromMatrix(countData = readcounts, colData = coldata, design = ~ condition)
dds

#Filter genes with very low expression to reduce noise. 
#Here we will remove all genes with lower than 10 reads in total across all samples.

keep = rowSums(counts(dds)) >= 10
dds = dds[keep,]
dds

#To specify the factors for the comparison use the function factor(). 
#In this first example, we will compare NC vs. LPS.

dds$condition = factor(dds$condition, levels = c("NC","LPS")) 
# DESeq wants special file using factor to compare two things

dds = DESeq(dds) #do DESeq2 on the file
result = results(dds) # define result as resuklt function of dds file
result # show result

#To display what the column names mean use:
  mcols(result)$description

#Summary of the results:
summary(result)  

#Ordering of the results by adjusted p-value and picking the most 
#significant genes. Here we will count how many genes have an adjusted 
#p-value of smaller than 0.1 or 0.05, respectively.

resultOrdered = result[order(result$pvalue),]
sum(result$padj < 0.1, na.rm=TRUE)

sum(result$padj < 0.05, na.rm=TRUE)

#We can now select only the significant genes from the 
#tables with LPS and NC samples:
  
DE_genes = subset(row.names(result), result$padj<0.01)
NC = subset(NC, row.names(NC) %in% DE_genes)
LPS = subset(LPS, row.names(LPS) %in% DE_genes)


# Constructing the network ------------------------------------------------

network_NC_obj = wTO.Complete(n = 10, k = 5,  Data = NC,        
                              method_resampling = 'Bootstrap', 
                              Overlap = TFs, method = 's', plot = T) 
# Bootsrapping: n = 10 only for in class as dont want to take too 
# mcuh computing time, normally one does 1000
# k = cores/nodes of serves => most modern laptops have up to 4
# method = s for spearman rank correlations
# plot = True because we want to see a plot afterwards
# overlap = TF, = the file we want to keep on resampling

# interpretation of wto graph:
# left and right of the red dashed line are thos with the strongest negative
# and positive responses. These are the ones that we wil want to keep to study, 
# otherwise we will have networks of thousands/millions of nodes

network_NC_obj #shows wtO table
# mainly interested in first table
# we extract only first table (wTO) from whole object
network_NC = network_NC_obj$wTO
head(network_NC)
# link is defined by Node 1 and Node 2 => first two 
# WtO signs = positive or negative
# wtO_abs = absolute values, slightly different to sign => why? because overlap?
# p val = p value
# If the weight of the link is insignificant (i.e.p value over 0,05 ), set wTO to zero to remove
# p values willbe different for everyone and each time because the bootstrapping 
# picks randomly, so the result will always be slightly different

network_NC$wTO = ifelse(network_NC$Padj_sig<0.05, network_NC$wTO_sign, 0 )
# if it is significant (network_NC$Padj_sig<0.05) we keep the weight(network_NC$wTO_sign) 
# if insignificant we set the weight to 0
# weight= wtO (from -1 to +1) = weighted topological overlap

# now we want to subset the table remove irrelevant info
# we only want to keep: node1, node 2, and wTO_sign => column 1, 2 and 9

network_NC = network_NC[,c(1:2,9)] %>% as.data.frame()
head(network_NC)



# # now we do exactly the same with the LPS network: ----------------------

network_LPS_obj = wTO.Complete(n = 10,  Data = LPS, 
                               method_resampling = 'Bootstrap', 
                               Overlap = TFs, method = 's', plot = T)
# often have mor positive links than negative links
# negative: only repressive effect
# positive could also be some other kind of interaction like protein-protein
network_LPS =network_LPS_obj$wTO
network_LPS$wTO = ifelse(network_LPS$Padj_sig <0.05, network_LPS$wTO_sign, 0 )

network_LPS = network_LPS[,c(1,2,9)] %>% as.data.frame()

head(network_LPS) # new wTO from second network

head(NC) # # new wTO from first network


# Visualize Networks ------------------------------------------------------


#Look at the distribution of wTO values in the LPS and NC network using a histogram.
hist(network_LPS$wTO) # histogram LPS samples

hist(network_NC$wTO) # histogram control samples

NetVis(Node.1 = network_NC_obj$wTO$Node.1, Node.2 = network_NC_obj$wTO$Node.2, 
       wTO = network_NC_obj$wTO$wTO_sign, 
       cutoff = list(kind = "Threshold", value = 0.50)) # network control

NetVis(Node.1 = network_LPS_obj$wTO$Node.1, Node.2 = network_LPS_obj$wTO$Node.2, 
       wTO = network_LPS_obj$wTO$wTO_sign, 
       cutoff = list(kind = "Threshold", value = 0.50)) # network LPS

#We can also mark certain nodes with different shapes, 
#e.g. GATA6 and MYOD1 by a triangle. Or, allow manipulations of the 
#network by adding or deleting nodes and links.

NetVis(Node.1 = network_LPS_obj$wTO$Node.1, Node.2 = network_LPS_obj$wTO$Node.2,
       wTO = network_LPS_obj$wTO$wTO_sign, 
       pval = network_LPS_obj$wTO$pval_sign,
       padj = network_LPS_obj$wTO$pval_sign, 
       cutoff= list(kind = "Threshold", value = 0.5),legend = FALSE,
       manipulation = TRUE,
       shape = list(shape = "triangle", names = c("GATA6", "MYOD1")))


# compare networks with Codina --------------------------------------------

#We will now compare the TF wTO networks for NC and LPS.
# input to fucntion is a list of network names, could be 100

# first export networks:
wTO.export(network_NC_obj, "network_NC.txt", sign = TRUE, pvalue = 0.05, padj = 0.05, prop.NA = 0.5)
wTO.export(network_LPS_obj, "network_LPS.txt", sign = TRUE, pvalue = 0.05, padj = 0.05, prop.NA = 0.5)

require(CoDiNA)

network_NC$Node.1 = as.character(network_NC$Node.1)
network_NC$Node.2 = as.character(network_NC$Node.2)

Diff_LPS_NC = MakeDiffNet(Data = list(network_NC, network_LPS),
                          Code = c('NC', 'LPS'))

# NC value = wTO
# LPS Value = wTO
# if both both positive, then Phi get a (alpha) => is a conserved link
# Phi a,b,gamma 


# Link categorisations: a,b,g
# strong positive link for all 3 networks (alpha) will be back right corner
# high y,x and z achs value
# opposite for low ß links => striongly negative on all 3 achses
# gamma links are network specific = high in one of x,y,z but low in both of others
#Phi_tilde is strength score = the longer the arrow from the center the stronger the link
# internal score: we measure the distance from link to alpha, beta, gamma area and the smaller 
# it is the better it is classified as one of those cubes
# we want to select a high strength score and low internal score (close to min/max or specific)
# Phi_tilde tells you about where the positive is? g.LPS or g.NC
# Phi_tilde and Internal_score most important for us

#object Diff_LPS_NC contains the information on the number of nodes 
#and links in the differential network. It also contains the category of each link, 
#it’s subcategory and the scores. need the you View() to view

Diff_LPS_NC

# first we categorised the links
# now we categorise the nodes
# if they have lots of a links = a node, if lots of b = b node etc
# if a varied mix then u node = unclassified

View(Diff_LPS_NC)


# classify the nodes ------------------------------------------------------

#The function ClusterNodes() needs three parameters:
#The cleaned network (i.e. the network after the filtering below),
#The external cutoff (i.e. the minimum value for the Score_Phi_tilde; the 
#closer you set this cutoff to one, the less nodes you will get),
#and the internal cutoff (i.e. the minimum value for the Score_internal; 
#the closer you set this cutoff to zero, the less nodes you will get).
#Because our network is already filtered, we can use the external value as 0, 
#and the internal as 1. This will make all nodes of the clean network to be clustered.

DiffNodes = ClusterNodes(Diff_LPS_NC_clean, 
                         cutoff.external = 0, # cutoffs determine network sizes
                         cutoff.internal = 1) # cutoffs determine network sizes
DiffNodes

Diff_LPS_NC_clean = subset(Diff_LPS_NC, 
                           Diff_LPS_NC$Score_Phi_tilde/Diff_LPS_NC$Score_internal > 1)
Diff_LPS_NC_clean

#Representing results as barplot:
barplot(table(DiffNodes$Phi_tilde))


# plot the codina network
plot(Diff_LPS_NC_clean, layout = 'layout_with_drl')

#If you see just a hairball, filter network before plotting. 
#You can play around with the numbers for the external and internal cutoffs until
#you are satisfied with the number of nodes and links plotted. You should also see 
#from the numbers on your screen that your network has fewer nodes and links.

plot(Diff_LPS_NC_clean, 
     cutoff.external = 0.8, # change these cutoffs to filter if network too large
     cutoff.internal = 0.3, 
     layout = 'layout_with_drl')

# Extracting information about nodes (genes) category ---------------------

# => subset only a,ß,g nodes

#g.NC means gamma link specific to control samples
# gene enrichment can be checked to see if is more present in one 
#group over the other?
# if link is found in all groups it will be a.NC.LPS (a.networkname.networmname2)
